//! Reference and alignment input for the calling pipeline (noodles-based).

use super::read::{DEFAULT_INDEL_QUAL, IndelQual, Op, Read};
use noodles::core::{Position, Region};
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Value;
use noodles::sam::header::record::value::map::reference_sequence::tag;
use noodles::{bam, cram, fasta, sam};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};

pub type Error = Box<dyn std::error::Error + Send + Sync>;

#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub len: i64,
    /// Its `##contig` line, where the input has one or says more than this.
    pub line: Option<String>,
}

impl Contig {
    pub fn new(name: impl Into<String>, len: i64) -> Self {
        let (name, line) = (name.into(), None);
        Self { name, len, line }
    }
}

/// `[start, end)` on a contig, 0-based.
pub type Interval = (usize, i64, i64);

/// Indexed FASTA reference (requires .fai).
pub struct Reference {
    path: PathBuf,
    pub contigs: Vec<Contig>,
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
}

impl Reference {
    pub fn open(path: &Path) -> Result<Self, Error> {
        let reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| {
                format!(
                    "{}: cannot open indexed FASTA (needs .fai): {e}",
                    path.display()
                )
            })?;
        let contigs = reader
            .index()
            .as_ref()
            .iter()
            .map(|r| Contig::new(r.name().to_string(), r.length() as i64))
            .collect();
        Ok(Self {
            path: path.to_path_buf(),
            contigs,
            reader,
        })
    }
    pub fn reopen(&self) -> Result<Self, Error> {
        let mut again = Self::open(&self.path)?;
        again.contigs.clone_from(&self.contigs);
        Ok(again)
    }

    /// Number the contigs as `input` lists them, which is the order GATK works
    /// and writes in. Returns `intervals` in the new numbering, `None` where
    /// the input does not have the contig.
    pub fn follow(
        &mut self,
        contigs: Vec<Contig>,
        input: &Path,
        intervals: &[Interval],
    ) -> Result<Vec<Option<Interval>>, Error> {
        let numbers: HashMap<&str, usize> = (contigs.iter().enumerate())
            .map(|(i, c)| (c.name.as_str(), i))
            .collect();
        let mut shared = 0;
        for own in &self.contigs {
            let Some(&i) = numbers.get(own.name.as_str()) else {
                continue;
            };
            shared += 1;
            if contigs[i].len != own.len {
                return Err(format!(
                    "{}: contig {} has {} bases there and {} in the reference",
                    input.display(),
                    own.name,
                    contigs[i].len,
                    own.len
                )
                .into());
            }
        }
        if shared == 0 && !contigs.is_empty() {
            let input = input.display();
            return Err(format!("{input}: no contig in common with the reference").into());
        }
        let renumber = |&(tid, a, b): &Interval| {
            let name = self.contigs[tid].name.as_str();
            numbers.get(name).map(|&i| (i, a, b))
        };
        let intervals = intervals.iter().map(renumber).collect();
        self.contigs = contigs;
        Ok(intervals)
    }

    /// The names of the contigs that the reference has a sequence of.
    pub fn own(&self) -> HashSet<&[u8]> {
        let index = self.reader.index().as_ref();
        index.iter().map(|r| r.name().as_ref()).collect()
    }

    /// The first contig that the reference has no sequence of.
    pub fn absent(&self) -> Option<&Contig> {
        let own = self.own();
        self.contigs
            .iter()
            .find(|c| !own.contains(c.name.as_bytes()))
    }
    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn tid(&self, name: &str) -> Option<usize> {
        self.contigs.iter().position(|c| c.name == name)
    }
    /// Uppercase bases of [start, end) (0-based, clipped to the contig).
    pub fn fetch(&mut self, tid: usize, start: i64, end: i64) -> Result<Vec<u8>, Error> {
        let c = &self.contigs[tid];
        let s = start.max(0);
        let e = end.min(c.len);
        if e <= s {
            return Ok(Vec::new());
        }
        let region = Region::new(
            c.name.as_str(),
            Position::try_from((s + 1) as usize)?..=Position::try_from(e as usize)?,
        );
        let rec = (self.reader.query(&region))
            .map_err(|e| format!("reference, contig {}: {e}", c.name))?;
        let mut v: Vec<u8> = rec.sequence().as_ref().to_vec();
        for b in v.iter_mut() {
            *b = match b.to_ascii_uppercase() {
                x @ (b'A' | b'C' | b'G' | b'T') => x,
                _ => b'N',
            };
        }
        Ok(v)
    }
}

/// Coordinate-sorted, indexed alignment file (BAM with BAI/CSI, or CRAM with CRAI).
pub struct Alignments {
    pub header: sam::Header,
    inner: Inner,
    pub sample: String,
}

enum Inner {
    Bam(Box<bam::io::IndexedReader<noodles::bgzf::io::Reader<File>>>),
    Cram(Box<cram::io::IndexedReader<File>>),
}

impl Alignments {
    pub fn open(path: &Path, reference: &Reference) -> Result<Self, Error> {
        let name = path.to_string_lossy().to_ascii_lowercase();
        let (header, inner) = if name.ends_with(".cram") {
            check_cram_version(path)?;
            // CRAM decoding needs the reference sequences; reuse the indexed FASTA given with -R.
            let fasta = fasta::io::indexed_reader::Builder::default()
                .build_from_path(reference.path())
                .map_err(|e| format!("{}: {e}", reference.path().display()))?;
            let repo =
                fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fasta));
            let mut reader = cram::io::indexed_reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_path(path)
                .map_err(|e| {
                    format!(
                        "{}: cannot open indexed CRAM (needs .crai): {e}",
                        path.display()
                    )
                })?;
            let header = reader.read_header()?;
            (header, Inner::Cram(Box::new(reader)))
        } else {
            let mut reader = bam::io::indexed_reader::Builder::default()
                .build_from_path(path)
                .map_err(|e| {
                    format!(
                        "{}: cannot open indexed BAM (needs .bai or .csi): {e}",
                        path.display()
                    )
                })?;
            let header = reader.read_header()?;
            (header, Inner::Bam(Box::new(reader)))
        };
        let sample = sample_name(&header, path)?;
        Ok(Self {
            header,
            inner,
            sample,
        })
    }

    /// The contigs of the header.
    pub fn contigs(&self) -> Vec<Contig> {
        let sequences = self.header.reference_sequences().iter();
        let contigs = sequences.map(|(name, map)| {
            let mut contig = Contig::new(name.to_string(), usize::from(map.length()) as i64);
            if let Some(assembly) = map.other_fields().get(&tag::ASSEMBLY_ID) {
                let mut text = assembly.to_string();
                if text.contains([' ', ',']) {
                    text = format!("\"{}\"", text.replace('"', "\\\""));
                }
                contig.line = Some(format!(
                    "##contig=<ID={},length={},assembly={text}>",
                    contig.name, contig.len
                ));
            }
            contig
        });
        contigs.collect()
    }

    /// Reads overlapping [start, end) on contig `tid` of the header, sorted by start.
    pub fn fetch(&mut self, tid: usize, start: i64, end: i64) -> Result<Vec<Read>, Error> {
        let Some((name, map)) = self.header.reference_sequences().get_index(tid) else {
            return Ok(Vec::new());
        };
        let s = start.max(0) + 1;
        let e = end.min(usize::from(map.length()) as i64).max(s);
        let region = Region::new(
            name.clone(),
            Position::try_from(s as usize)?..=Position::try_from(e as usize)?,
        );
        let mut out = Vec::new();
        match &mut self.inner {
            Inner::Bam(r) => {
                let mut q = r.query(&self.header, &region)?;
                let mut rec = bam::Record::default();
                while q.read_record(&mut rec)? != 0 {
                    if let Some(read) = convert(&rec, &self.header)?
                        && read.end() > start
                        && read.start < end
                    {
                        out.push(read);
                    }
                }
            }
            Inner::Cram(r) => {
                let hint = |e: io::Error| -> Error {
                    format!("CRAM decoding failed ({e}); check that -R is the reference the CRAM was written against").into()
                };
                let mut q = r.query(&self.header, &region).map_err(hint)?;
                let mut rec = sam::alignment::RecordBuf::default();
                while q.read_record_buf(&mut rec).map_err(hint)? != 0 {
                    if let Some(read) = convert(&rec, &self.header)?
                        && read.end() > start
                        && read.start < end
                    {
                        out.push(read);
                    }
                }
            }
        }
        out.sort_by_key(|r| r.start);
        Ok(out)
    }
}

/// noodles reads CRAM 3.0 and 3.1; older files fail later with an unclear checksum error.
fn check_cram_version(path: &Path) -> Result<(), Error> {
    use std::io::Read as _;
    let mut magic = [0u8; 6];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    if &magic[..4] != b"CRAM" {
        return Err(format!("{}: not a CRAM file", path.display()).into());
    }
    if magic[4] != 3 {
        return Err(format!(
            "{}: CRAM version {}.{} is not supported; convert it to CRAM 3.0/3.1 or BAM",
            path.display(),
            magic[4],
            magic[5]
        )
        .into());
    }
    Ok(())
}

fn sample_name(header: &sam::Header, path: &Path) -> Result<String, Error> {
    let mut names: Vec<String> = Vec::new();
    for (_, rg) in header.read_groups() {
        if let Some(sm) = rg.other_fields().get(b"SM") {
            let s = sm.to_string();
            if !names.contains(&s) {
                names.push(s);
            }
        }
    }
    match names.len() {
        1 => Ok(names.pop().unwrap()),
        0 => Err(format!("{}: no read group with SM (sample) tag", path.display()).into()),
        _ => Err(format!(
            "{}: multiple samples in read groups ({}); one sample per GVCF",
            path.display(),
            names.join(",")
        )
        .into()),
    }
}

fn convert<R: sam::alignment::Record>(rec: &R, header: &sam::Header) -> io::Result<Option<Read>> {
    let flags = u16::from(rec.flags()?);
    let Some(tid) = rec.reference_sequence_id(header).transpose()? else {
        return Ok(None);
    };
    let Some(pos) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let Some(tags) = Tags::read(rec)? else {
        return Ok(None);
    };
    let mut cigar = Vec::new();
    for op in rec.cigar().iter() {
        let op = op?;
        let o = match op.kind() {
            Kind::Match => Op::M,
            Kind::Insertion => Op::I,
            Kind::Deletion => Op::D,
            Kind::Skip => Op::N,
            Kind::SoftClip => Op::S,
            Kind::HardClip => Op::H,
            Kind::Pad => Op::P,
            Kind::SequenceMatch => Op::Eq,
            Kind::SequenceMismatch => Op::X,
        };
        cigar.push((o, op.len() as u32));
    }
    // Original hard clips are tracked as counts, not CIGAR operators.
    let hard_left = cigar
        .iter()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    let hard_right = cigar
        .iter()
        .rev()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    cigar.retain(|(o, _)| *o != Op::H);
    let bases = rec.sequence();
    let mut seq: Vec<u8> = Vec::with_capacity(bases.len());
    seq.extend(bases.iter().map(|b| match b.to_ascii_uppercase() {
        x @ (b'A' | b'C' | b'G' | b'T') => x,
        _ => b'N',
    }));
    // A read without base qualities ("*") fails GATK's WellformedReadFilter.
    let quals = rec.quality_scores();
    let mut qual: Vec<u8> = Vec::with_capacity(quals.len());
    for q in quals.iter() {
        qual.push(q?);
    }
    if qual.first() == Some(&0xff) {
        qual.clear();
    }
    let mapq = rec
        .mapping_quality()
        .transpose()?
        .map(u8::from)
        .unwrap_or(255);
    let mate_tid = rec.mate_reference_sequence_id(header).transpose()?;
    let mate_start = rec
        .mate_alignment_start()
        .transpose()?
        .filter(|_| mate_tid.is_some())
        .map(|p| usize::from(p) as i64 - 1)
        .unwrap_or(-1);
    Ok(Some(Read {
        name: rec.name().map(|n| n.to_vec()).unwrap_or_default(),
        flags,
        tid,
        start: usize::from(pos) as i64 - 1,
        mapq,
        cigar,
        seq,
        qual,
        mate_tid,
        mate_start,
        tlen: rec.template_length()? as i64,
        hard_left,
        hard_right,
        indel_qual: tags.indel_qual(rec.sequence().len())?,
    }))
}

/// The tags of a record that calling looks at.
#[derive(Default)]
struct Tags {
    insertion: Option<Vec<u8>>,
    deletion: Option<Vec<u8>>,
}

impl Tags {
    /// `None` for a read without a read group, which GATK leaves out
    /// (`WellformedReadFilter`).
    fn read<R: sam::alignment::Record>(rec: &R) -> io::Result<Option<Self>> {
        let mut tags = Self::default();
        let mut grouped = false;
        let quals = |v: Value<'_>| match v {
            Value::String(s) => Some(s.iter().map(|b| b.wrapping_sub(33)).collect()),
            _ => None,
        };
        for field in rec.data().iter() {
            let (tag, value) = field?;
            match tag.as_ref() {
                b"RG" => grouped = true,
                b"BI" => tags.insertion = quals(value),
                b"BD" => tags.deletion = quals(value),
                _ => {}
            }
        }
        Ok(grouped.then_some(tags))
    }

    fn indel_qual(self, len: usize) -> io::Result<Option<Box<IndelQual>>> {
        if self.insertion.is_none() && self.deletion.is_none() {
            return Ok(None);
        }
        let fill = |q: Option<Vec<u8>>| q.unwrap_or_else(|| vec![DEFAULT_INDEL_QUAL; len]);
        let (insertion, deletion) = (fill(self.insertion), fill(self.deletion));
        if insertion.len() != len || deletion.len() != len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "a read's BI or BD tag has another length than its sequence",
            ));
        }
        Ok(Some(Box::new(IndelQual {
            insertion,
            deletion,
        })))
    }
}

#[cfg(test)]
mod tests {
    use super::check_cram_version;

    fn with_magic(name: &str, magic: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("gatkrs-{}-{name}", std::process::id()));
        std::fs::write(&p, magic).unwrap();
        p
    }

    #[test]
    fn cram_version_gate() {
        for (name, magic, ok) in [
            ("v30.cram", &b"CRAM\x03\x00"[..], true),
            ("v31.cram", &b"CRAM\x03\x01"[..], true),
            ("v21.cram", &b"CRAM\x02\x01"[..], false),
            ("bam.cram", &b"BAM\x01\x00\x00"[..], false),
        ] {
            let p = with_magic(name, magic);
            assert_eq!(check_cram_version(&p).is_ok(), ok, "{name}");
            std::fs::remove_file(p).unwrap();
        }
    }
}
