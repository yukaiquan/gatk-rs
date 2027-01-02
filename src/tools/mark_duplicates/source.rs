//! Reading the input: the header and then each record as the bytes of a BAM
//! record (without its length). A CRAM is decoded and each record encoded as
//! BAM, since HTSJDK writes the output as BAM in either case.
use super::header::{Header, latin1};
use super::merge::Renamed;
use crate::Failure;
use gatk_rust::calling::cram_mates::each_record;
use noodles::{bam, cram, fasta, sam};
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::{Path, PathBuf};

/// BGZF blocks, inflated one after another; checks each CRC and size.
pub(super) struct Bgzf<R> {
    input: R,
    compressed: Vec<u8>,
    data: Vec<u8>,
    at: usize,
    inflater: flate2::Decompress,
}

fn invalid(why: &str) -> Failure {
    Failure::malformed(format!("invalid BGZF data: {why}"))
}

impl<R: Read> Bgzf<R> {
    pub(super) fn new(input: R) -> Self {
        Self {
            input,
            compressed: Vec::with_capacity(65536),
            data: Vec::with_capacity(65536),
            at: 0,
            inflater: flate2::Decompress::new(false),
        }
    }

    /// The next block with data; false at the end of the file.
    fn fill(&mut self) -> Result<bool, Failure> {
        loop {
            let mut header = [0u8; 18];
            let mut got = 0;
            while got < 18 {
                let n = self
                    .input
                    .read(&mut header[got..])
                    .map_err(|e| Failure::from(format!("cannot read input: {e}")))?;
                if n == 0 {
                    break;
                }
                got += n;
            }
            if got == 0 {
                return Ok(false);
            }
            if got < 18 || header[..4] != [31, 139, 8, 4] || header[10..16] != [6, 0, 66, 67, 2, 0]
            {
                return Err(invalid("not standard BGZF framing"));
            }
            let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
            if size < 26 {
                return Err(invalid("block too short"));
            }
            self.compressed.resize(size - 18, 0);
            self.input
                .read_exact(&mut self.compressed)
                .map_err(|_| invalid("truncated block"))?;
            let tail = self.compressed.len() - 8;
            let crc = u32::from_le_bytes(self.compressed[tail..tail + 4].try_into().expect("4"));
            let length =
                u32::from_le_bytes(self.compressed[tail + 4..].try_into().expect("4")) as usize;
            if length > 65536 {
                return Err(invalid("block larger than 64 KiB"));
            }
            self.data.clear();
            self.data.reserve(length);
            self.inflater.reset(false);
            let status = self
                .inflater
                .decompress_vec(
                    &self.compressed[..tail],
                    &mut self.data,
                    flate2::FlushDecompress::Finish,
                )
                .map_err(|_| invalid("corrupt DEFLATE data"))?;
            if status != flate2::Status::StreamEnd || self.data.len() != length {
                return Err(invalid("block size disagrees with its data"));
            }
            let mut check = flate2::Crc::new();
            check.update(&self.data);
            if check.sum() != crc {
                return Err(invalid("CRC mismatch"));
            }
            self.at = 0;
            if !self.data.is_empty() {
                return Ok(true);
            }
        }
    }

    /// Exactly `n` bytes appended to `out`; false only at a clean end of file
    /// before the first byte.
    pub(super) fn read_into(&mut self, n: usize, out: &mut Vec<u8>) -> Result<bool, Failure> {
        let mut need = n;
        let mut first = true;
        while need > 0 {
            if self.at == self.data.len() && !self.fill()? {
                if first {
                    return Ok(false);
                }
                return Err(invalid("file ends inside a record"));
            }
            first = false;
            let take = need.min(self.data.len() - self.at);
            out.extend_from_slice(&self.data[self.at..self.at + take]);
            self.at += take;
            need -= take;
        }
        Ok(true)
    }

    /// The next `n` bytes: borrowed from the current block when they lie in
    /// it, otherwise gathered in `spill`. None only at a clean end of file.
    pub(super) fn next_bytes<'s>(
        &'s mut self,
        n: usize,
        spill: &'s mut Vec<u8>,
    ) -> Result<Option<&'s [u8]>, Failure> {
        if self.at == self.data.len() && !self.fill()? {
            return Ok(None);
        }
        if self.data.len() - self.at >= n {
            let start = self.at;
            self.at += n;
            return Ok(Some(&self.data[start..start + n]));
        }
        spill.clear();
        self.read_into(n, spill)?;
        Ok(Some(spill))
    }

    fn read_vec(&mut self, n: usize) -> Result<Vec<u8>, Failure> {
        let mut out = Vec::with_capacity(n);
        if !self.read_into(n, &mut out)? && n > 0 {
            return Err(invalid("file ends inside the header"));
        }
        Ok(out)
    }

    fn read_i32(&mut self) -> Result<i32, Failure> {
        let b = self.read_vec(4)?;
        Ok(i32::from_le_bytes(b.try_into().expect("4")))
    }
}

/// The header and reference dictionary of a BAM file.
fn bam_header<R: Read>(bgzf: &mut Bgzf<R>) -> Result<Header, Failure> {
    if bgzf.read_vec(4)? != b"BAM\x01" {
        return Err(Failure::malformed("not a BAM file"));
    }
    let length = bgzf.read_i32()?;
    if length < 0 {
        return Err(Failure::malformed("negative BAM header length"));
    }
    let text = latin1(&bgzf.read_vec(length as usize)?);
    let count = bgzf.read_i32()?;
    if count < 0 {
        return Err(Failure::malformed("negative BAM reference count"));
    }
    let mut binary = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let n = bgzf.read_i32()?;
        if n <= 1 {
            return Err(Failure::malformed("BAM reference without a name"));
        }
        let name = bgzf.read_vec(n as usize)?;
        let length = bgzf.read_i32()?;
        binary.push((latin1(&name[..name.len() - 1]), length));
    }
    Header::parse(&text, binary)
}

/// What a pass does with the header and with each record; `record` returns
/// false to stop reading.
pub(super) trait Visitor {
    fn header(&mut self, header: Header) -> Result<(), Failure>;
    /// `renamed` is there when several files are merged.
    fn record(&mut self, data: &[u8], renamed: Option<&Renamed>) -> Result<bool, Failure>;
}

/// An input file, read once for each pass.
pub(super) struct Input {
    path: PathBuf,
    reference: Option<PathBuf>,
    cram: bool,
}

impl Input {
    pub(super) fn new(path: &str, reference: Option<&str>) -> Result<Self, Failure> {
        let mut magic = [0u8; 4];
        File::open(path)
            .and_then(|mut f| f.read_exact(&mut magic))
            .map_err(|e| Failure::from(format!("cannot read {path}: {e}")))?;
        let cram = &magic == b"CRAM";
        if !cram && magic[..2] != [31, 139] {
            return Err(Failure::from(format!(
                "{path}: only BAM and CRAM input is supported"
            )));
        }
        if cram && reference.is_none() {
            return Err(Failure::cli("a CRAM input needs the reference: -R ref.fa"));
        }
        Ok(Self {
            path: PathBuf::from(path),
            reference: reference.map(PathBuf::from),
            cram,
        })
    }

    /// Read the header, then hand each record to `visit` until it returns
    /// false or the file ends.
    pub(super) fn read(&self, visitor: &mut impl Visitor) -> Result<(), Failure> {
        if self.cram {
            return self.read_cram(visitor);
        }
        let file = File::open(&self.path)
            .map_err(|e| Failure::from(format!("cannot open {}: {e}", self.path.display())))?;
        let mut bgzf = Bgzf::new(BufReader::with_capacity(1 << 20, file));
        visitor.header(bam_header(&mut bgzf)?)?;
        let mut spill = Vec::new();
        loop {
            let mut size = [0; 4];
            match bgzf.next_bytes(4, &mut spill)? {
                None => return Ok(()),
                Some(b) => size.copy_from_slice(b),
            }
            let size = i32::from_le_bytes(size);
            if size < 32 {
                return Err(Failure::malformed("BAM record shorter than 32 bytes"));
            }
            let Some(record) = bgzf.next_bytes(size as usize, &mut spill)? else {
                return Err(invalid("file ends inside a record"));
            };
            if !visitor.record(record, None)? {
                return Ok(());
            }
        }
    }

    fn read_cram(&self, visitor: &mut impl Visitor) -> Result<(), Failure> {
        let path = &self.path;
        let fail = |e: io::Error| Failure::from(format!("{}: {e}", path.display()));
        let text = raw_cram_header(path).map_err(fail)?;
        let reference = self.reference.as_deref().expect("checked when opened");
        let fasta = fasta::io::indexed_reader::Builder::default()
            .build_from_path(reference)
            .map_err(|e| Failure::from(format!("{}: {e}", reference.display())))?;
        let repository =
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fasta));
        let mut reader = cram::io::reader::Builder::default()
            .set_reference_sequence_repository(repository.clone())
            .build_from_path(path)
            .map_err(fail)?;
        let sam_header = reader.read_header().map_err(fail)?;
        let binary = sam_header
            .reference_sequences()
            .iter()
            .map(|(name, map)| (latin1(name), usize::from(map.length()) as i32))
            .collect();
        visitor.header(Header::parse(&latin1(&text), binary)?)?;
        let mut encoder = bam::io::Writer::from(Vec::new());
        let mut contigs = Contigs::open(reference)?;
        let undecoded = |e: io::Error| {
            Failure::from(format!(
                "{}: CRAM decoding failed ({e}); check that -R is the reference it was written with",
                path.display()
            ))
        };
        let mut container = cram::io::reader::Container::default();
        let mut going = true;
        while going && reader.read_container(&mut container).map_err(undecoded)? != 0 {
            let mut failure = None;
            let decoded = each_record(&container, &repository, &sam_header, |record| {
                encoder.get_mut().clear();
                sam::alignment::io::Write::write_alignment_record(
                    &mut encoder,
                    &sam_header,
                    record,
                )?;
                let bytes = encoder.get_mut();
                // HTSJDK gives unmapped reads of a CRAM mapping quality 0, not 255.
                if u16::from_le_bytes([bytes[18], bytes[19]]) & super::record::FLAG_UNMAPPED != 0 {
                    bytes[13] = 0;
                }
                let seen = add_md_nm(bytes, &sam_header, &mut contigs)
                    .and_then(|()| visitor.record(&bytes[4..], None));
                Ok::<_, io::Error>(seen.unwrap_or_else(|e| {
                    failure = Some(e);
                    false
                }))
            });
            going = decoded.map_err(undecoded)?;
            if let Some(failure) = failure {
                return Err(failure);
            }
        }
        Ok(())
    }
}

/// The SAM header text as stored in the CRAM file.
fn raw_cram_header(path: &Path) -> io::Result<Vec<u8>> {
    let mut reader = File::open(path).map(cram::io::Reader::new)?;
    let mut header_reader = reader.header_reader();
    header_reader.read_magic_number()?;
    let version = header_reader.read_format_version()?;
    if version.major() != 3 {
        return Err(io::Error::other(format!(
            "CRAM version {}.{} is not supported; convert it to CRAM 3.0/3.1 or BAM",
            version.major(),
            version.minor()
        )));
    }
    header_reader.read_file_id()?;
    let mut container = header_reader.container_reader()?;
    let mut text = Vec::new();
    container.raw_sam_header_reader()?.read_to_end(&mut text)?;
    container.discard_to_end()?;
    while text.last() == Some(&0) {
        text.pop();
    }
    Ok(text)
}

/// The reference sequences, upper-cased as HTSJDK's CRAM reader has them; the
/// last one read is kept.
struct Contigs {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    name: Vec<u8>,
    bases: Vec<u8>,
}

impl Contigs {
    fn open(path: &Path) -> Result<Self, Failure> {
        let reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| Failure::from(format!("{}: {e}", path.display())))?;
        Ok(Self {
            reader,
            name: Vec::new(),
            bases: Vec::new(),
        })
    }

    fn get(&mut self, name: &[u8]) -> Result<&[u8], Failure> {
        if self.name != name {
            let region = noodles::core::Region::new(String::from_utf8_lossy(name).into_owned(), ..);
            let record = self.reader.query(&region).map_err(|e| {
                Failure::from(format!(
                    "reference sequence {}: {e}",
                    String::from_utf8_lossy(name)
                ))
            })?;
            self.bases = record.sequence().as_ref().to_ascii_uppercase();
            self.name = name.to_vec();
        }
        Ok(&self.bases)
    }
}

/// HTSJDK's CRAM reader adds `MD` and `NM` to every mapped read with bases
/// that does not store them (`CRAMRecordReadFeatures.restoreBasesAndTags`).
fn add_md_nm(
    bytes: &mut Vec<u8>,
    header: &sam::Header,
    contigs: &mut Contigs,
) -> Result<(), Failure> {
    let record = super::record::Record::parse(&bytes[4..])?;
    let length = record.sequence_length();
    if record.flags() & super::record::FLAG_UNMAPPED != 0 || length == 0 || record.position() < 0 {
        return Ok(());
    }
    let (mut has_md, mut has_nm) = (false, false);
    for field in super::record::Fields::new(record.aux()) {
        let field = field?;
        has_md |= field.tag == super::record::tag(b"MD");
        has_nm |= field.tag == super::record::tag(b"NM");
    }
    if has_md && has_nm {
        return Ok(());
    }
    let Some((name, _)) = usize::try_from(record.reference())
        .ok()
        .and_then(|r| header.reference_sequences().get_index(r))
    else {
        return Ok(());
    };
    let reference = contigs.get(name)?;
    let bases = record.bases();
    let equal = |a: u8, b: u8| a.eq_ignore_ascii_case(&b);
    let mut md = String::new();
    let mut nm = 0i64;
    let mut run = 0u64;
    let mut ref_at = record.position() as usize;
    let mut read_at = 0usize;
    'ops: for c in record.cigar() {
        let n = (c >> 4) as usize;
        match c & 15 {
            0 | 7 | 8 => {
                for k in 0..n {
                    let Some(&r) = reference.get(ref_at + k) else {
                        break 'ops;
                    };
                    if equal(bases[read_at + k], r) {
                        run += 1;
                    } else {
                        md.push_str(&run.to_string());
                        md.push(char::from(r));
                        run = 0;
                        nm += 1;
                    }
                }
                ref_at += n;
                read_at += n;
            }
            1 => {
                read_at += n;
                nm += n as i64;
            }
            2 => {
                md.push_str(&run.to_string());
                run = 0;
                md.push('^');
                for k in 0..n {
                    md.push(char::from(
                        reference.get(ref_at + k).copied().unwrap_or(b'N'),
                    ));
                }
                nm += n as i64;
                ref_at += n;
            }
            3 => ref_at += n,
            4 => read_at += n,
            _ => {}
        }
    }
    md.push_str(&run.to_string());
    if !has_md {
        bytes.extend_from_slice(b"MDZ");
        bytes.extend_from_slice(md.as_bytes());
        bytes.push(0);
    }
    if !has_nm {
        bytes.extend_from_slice(b"NMi");
        bytes.extend_from_slice(&(nm as i32).to_le_bytes());
    }
    let size = (bytes.len() - 4) as u32;
    bytes[..4].copy_from_slice(&size.to_le_bytes());
    Ok(())
}
