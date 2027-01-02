//! BGZF VCF writing with TBI (or CSI for long contigs) index generation.
use super::caller::VarRecord;
use super::compress::Bgzf;
use super::files::Output;
use super::gvcf::known::KnownSites;
use super::header::with_db;
use super::io::{Contig, Error, Interval};
use super::progress::Progress;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn reg2bin(beg: i64, end: i64, min_shift: u32, depth: u32) -> u32 {
    let end = end - 1;
    let mut s = min_shift;
    let mut t = ((1u64 << (depth * 3)) - 1) / 7;
    let mut l = depth;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s) as u64) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1u64 << (l * 3);
    }
    0
}

#[derive(Default)]
struct RefIndex {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    first: Option<u64>,
    last: u64,
    n: u64,
}

/// Collects index entries while records are written, with the offsets of [`Bgzf::offset`].
pub struct Indexer {
    min_shift: u32,
    depth: u32,
    csi: bool,
    names: Vec<String>,
    refs: Vec<RefIndex>,
}
impl Indexer {
    pub fn new(names: Vec<String>, max_len: i64) -> Self {
        let csi = max_len >= 1 << 29;
        let min_shift = 14;
        let mut depth = 5;
        if csi {
            while (1i64 << (min_shift + 3 * depth)) < max_len {
                depth += 1;
            }
        }
        let n = names.len();
        Self {
            min_shift,
            depth,
            csi,
            names,
            refs: (0..n).map(|_| RefIndex::default()).collect(),
        }
    }
    pub fn is_csi(&self) -> bool {
        self.csi
    }
    pub fn add(&mut self, tid: usize, beg: i64, end: i64, vstart: u64, vend: u64) {
        let bin = reg2bin(beg, end.max(beg + 1), self.min_shift, self.depth);
        let r = &mut self.refs[tid];
        let chunks = r.bins.entry(bin).or_default();
        match chunks.last_mut() {
            Some(c) if c.1 >> 16 == vstart >> 16 || c.1 == vstart => c.1 = vend,
            _ => chunks.push((vstart, vend)),
        }
        if !self.csi {
            let (w0, w1) = (
                (beg >> 14) as usize,
                ((end.max(beg + 1) - 1) >> 14) as usize,
            );
            if r.linear.len() <= w1 {
                r.linear.resize(w1 + 1, 0);
            }
            for w in w0..=w1 {
                if r.linear[w] == 0 {
                    r.linear[w] = vstart;
                }
            }
        }
        if r.first.is_none() {
            r.first = Some(vstart);
        }
        r.last = vend;
        r.n += 1;
    }
    /// `starts` is where each block of the file starts.
    pub fn write(&self, path: &Path, starts: &[u64]) -> Result<(), Error> {
        let bytes = self.bytes(starts)?;
        std::fs::write(path, bytes)
            .map_err(|e| format!("cannot write {}: {e}", path.display()).into())
    }
    /// The index file.
    fn bytes(&self, starts: &[u64]) -> std::io::Result<Vec<u8>> {
        let at = |offset: u64| (starts[(offset >> 16) as usize] << 16) | (offset & 0xffff);
        let mut b: Vec<u8> = Vec::new();
        let names: Vec<u8> = self
            .names
            .iter()
            .flat_map(|n| n.bytes().chain(std::iter::once(0)))
            .collect();
        let tbi_meta = |b: &mut Vec<u8>| {
            for v in [2i32, 1, 2, 0, b'#' as i32, 0] {
                b.extend_from_slice(&v.to_le_bytes());
            }
            b.extend_from_slice(&(names.len() as i32).to_le_bytes());
            b.extend_from_slice(&names);
        };
        let pseudo = (((1u64 << (self.depth * 3 + 3)) - 1) / 7 + 1) as u32;
        if self.csi {
            b.extend_from_slice(b"CSI\x01");
            b.extend_from_slice(&(self.min_shift as i32).to_le_bytes());
            b.extend_from_slice(&(self.depth as i32).to_le_bytes());
            let mut aux = Vec::new();
            tbi_meta(&mut aux);
            b.extend_from_slice(&(aux.len() as i32).to_le_bytes());
            b.extend_from_slice(&aux);
            b.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
        } else {
            b.extend_from_slice(b"TBI\x01");
            b.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
            tbi_meta(&mut b);
        }
        for r in &self.refs {
            let nb = r.bins.len() + usize::from(r.first.is_some());
            b.extend_from_slice(&(nb as i32).to_le_bytes());
            for (bin, chunks) in &r.bins {
                b.extend_from_slice(&bin.to_le_bytes());
                if self.csi {
                    b.extend_from_slice(&at(chunks[0].0).to_le_bytes());
                }
                b.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
                for (s, e) in chunks {
                    b.extend_from_slice(&at(*s).to_le_bytes());
                    b.extend_from_slice(&at(*e).to_le_bytes());
                }
            }
            if let Some(first) = r.first {
                b.extend_from_slice(&pseudo.to_le_bytes());
                if self.csi {
                    b.extend_from_slice(&0u64.to_le_bytes());
                }
                b.extend_from_slice(&2i32.to_le_bytes());
                b.extend_from_slice(&at(first).to_le_bytes());
                b.extend_from_slice(&at(r.last).to_le_bytes());
                b.extend_from_slice(&r.n.to_le_bytes());
                b.extend_from_slice(&0u64.to_le_bytes());
            }
            if !self.csi {
                let mut lin = r.linear.clone();
                for i in 1..lin.len() {
                    if lin[i] == 0 {
                        lin[i] = lin[i - 1];
                    }
                }
                b.extend_from_slice(&(lin.len() as i32).to_le_bytes());
                for v in lin {
                    b.extend_from_slice(&at(v).to_le_bytes());
                }
            }
        }
        b.extend_from_slice(&0u64.to_le_bytes());
        let mut w = Bgzf::new(Vec::new());
        w.write_all(&b)?;
        Ok(w.finish()?.0)
    }
}

pub fn index_path(vcf: &Path, csi: bool) -> PathBuf {
    let mut s = vcf.as_os_str().to_owned();
    s.push(if csi { ".csi" } else { ".tbi" });
    PathBuf::from(s)
}

/// Which records go into an output by where they lie (GATK `--variant-output-filtering`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Within {
    StartsIn,
    EndsIn,
    Overlaps,
    Contained,
}

/// What is left out of an output while it is written. By default that is nothing.
#[derive(Clone, Default)]
pub struct Shape {
    /// No FORMAT and no samples (GATK `--sites-only-vcf-output`).
    pub sites_only: bool,
    /// Only records that lie so to one of these intervals, which are in order.
    pub within: Option<(Within, Arc<[Interval]>)>,
    /// Variants in this file get its IDs (GATK `--dbsnp`).
    pub known: Option<PathBuf>,
}

impl Shape {
    /// Whether a record [beg, end) is written.
    fn takes(&self, tid: usize, beg: i64, end: i64) -> bool {
        let Some((within, intervals)) = &self.within else {
            return true;
        };
        let (from, to) = match within {
            Within::StartsIn => (beg, beg + 1),
            Within::EndsIn => (end - 1, end),
            Within::Overlaps | Within::Contained => (beg, end),
        };
        let mut near = intervals[intervals.partition_point(|x| (x.0, x.2) <= (tid, from))..]
            .iter()
            .take_while(|x| x.0 == tid && x.1 < to);
        near.any(|x| *within != Within::Contained || (x.1 <= from && to <= x.2))
    }

    /// The columns of a line that are written, without its end.
    fn sites<'a>(&self, line: &'a [u8]) -> Option<&'a [u8]> {
        let end = memchr::memchr_iter(b'\t', line).nth(7);
        end.filter(|_| self.sites_only).map(|end| &line[..end])
    }

    /// The header with the columns that are written.
    fn header(&self, text: &str) -> String {
        let marked = self.known.as_ref().map(|_| with_db(text));
        let text = marked.as_deref().unwrap_or(text);
        let columns = text.find("\n#CHROM").map_or(0, |i| i + 1);
        match self.sites(text[columns..].trim_end().as_bytes()) {
            Some(kept) => format!("{}\n", &text[..columns + kept.len()]),
            None => text.to_owned(),
        }
    }
}

/// Consecutive records, compressed apart from the file they will go to.
pub struct Segment {
    shape: Shape,
    text: Text,
    /// Per record: contig, start, end, and offsets from the start of the segment.
    entries: Vec<(usize, i64, i64, u64, u64)>,
    /// The contig and end of the last record.
    end: Option<(usize, i64)>,
}

enum Text {
    Plain(Vec<u8>),
    /// Without an end-of-file block.
    Bgzf(Bgzf<Vec<u8>>),
}

impl Segment {
    /// `level` is the compression level, or `None` for plain text.
    pub fn new(level: Option<u32>, shape: &Shape) -> Self {
        Self {
            shape: shape.clone(),
            text: match level {
                Some(level) => Text::Bgzf(Bgzf::with_level(Vec::new(), level)),
                None => Text::Plain(Vec::new()),
            },
            entries: Vec::new(),
            end: None,
        }
    }
    /// As [`VcfWriter::record`], with the line in `parts`.
    pub fn record(&mut self, tid: usize, beg: i64, end: i64, parts: &[&[u8]]) -> Result<(), Error> {
        self.end = Some((tid, end));
        if !self.shape.takes(tid, beg, end) {
            return Ok(());
        }
        let sites = self.shape.sites(parts[0]).map(|x| [x, b"\n"]);
        let parts = sites.as_ref().map_or(parts, |x| &x[..]);
        match &mut self.text {
            Text::Plain(bytes) => parts.iter().for_each(|x| bytes.extend_from_slice(x)),
            Text::Bgzf(bytes) => {
                let from = bytes.offset();
                for part in parts {
                    bytes.write_all(part)?;
                }
                self.entries.push((tid, beg, end, from, bytes.offset()));
            }
        }
        Ok(())
    }
    /// Compress what is still pending. Call it on the thread that filled the segment.
    pub fn close(&mut self) -> Result<(), Error> {
        if let Text::Bgzf(bytes) = &mut self.text {
            bytes.flush_block()?;
        }
        Ok(())
    }
}

/// Indexed, BGZF-compressed VCF output (plain text when the path does not end in .gz).
/// It has its name only once it is complete; see [`Output`].
pub struct VcfWriter {
    path: PathBuf,
    output: Output,
    bgzf: Option<Bgzf<BufWriter<File>>>,
    plain: Option<BufWriter<File>>,
    indexer: Option<Indexer>,
    shape: Shape,
    progress: Option<Arc<Progress>>,
    known: Option<KnownSites>,
}
impl VcfWriter {
    /// `index` asks for an index beside a compressed file.
    pub fn create(
        path: &Path,
        header: &str,
        contigs: &[Contig],
        index: bool,
        shape: &Shape,
    ) -> Result<Self, Error> {
        let known = (shape.known.as_ref()).map(|known| KnownSites::open(known, contigs));
        let (output, file) = Output::create(path)?;
        let file = BufWriter::new(file);
        let gz = path.extension().is_some_and(|e| e == "gz");
        let indexer = (gz && index).then(|| {
            let max = contigs.iter().map(|c| c.len).max().unwrap_or(0);
            let indexer = Indexer::new(contigs.iter().map(|c| c.name.clone()).collect(), max);
            // That of the file before is none of this one.
            let _ = std::fs::remove_file(index_path(path, indexer.is_csi()));
            indexer
        });
        let (bgzf, plain) = match gz {
            true => (Some(Bgzf::new(file)), None),
            false => (None, Some(file)),
        };
        let mut w = Self {
            path: path.to_path_buf(),
            output,
            bgzf,
            plain,
            indexer,
            shape: shape.clone(),
            progress: None,
            known: known.transpose()?,
        };
        let head = w.raw(shape.header(header).as_bytes());
        let head = head.and_then(|()| w.bgzf.as_mut().map_or(Ok(()), Bgzf::flush_block));
        w.output.named(head)?;
        Ok(w)
    }
    /// With `threads` threads at work, compress on others than the one that writes.
    pub fn helped(mut self, threads: usize) -> Self {
        self.bgzf = self.bgzf.map(|b| b.helped(threads));
        self
    }
    /// Tell `progress` how far the output is.
    pub fn tracked(mut self, progress: Option<Arc<Progress>>) -> Self {
        self.progress = progress;
        self
    }
    fn raw(&mut self, data: &[u8]) -> std::io::Result<()> {
        match (&mut self.bgzf, &mut self.plain) {
            (Some(b), _) => b.write_all(data),
            (_, Some(p)) => p.write_all(data),
            _ => Ok(()),
        }
    }
    /// Write one record line (with trailing newline). `beg`/`end` are 0-based half-open.
    pub fn record(&mut self, tid: usize, beg: i64, end: i64, line: &[u8]) -> Result<(), Error> {
        if !self.shape.takes(tid, beg, end) {
            return Ok(());
        }
        let mut marked = Vec::new();
        let mut line = line;
        if let Some(known) = &mut self.known {
            marked.extend_from_slice(line);
            if known.mark(tid, &mut marked)? {
                line = &marked;
            }
        }
        let vs = self.bgzf.as_ref().map_or(0, Bgzf::offset);
        let written = match self.shape.sites(line) {
            Some(sites) => self.raw(sites).and_then(|()| self.raw(b"\n")),
            None => self.raw(line),
        };
        self.output.named(written)?;
        if let (Some(b), Some(ix)) = (&self.bgzf, &mut self.indexer) {
            let ve = b.offset();
            ix.add(tid, beg, end, vs, ve);
        }
        if let Some(progress) = &self.progress {
            progress.reached(tid, end);
        }
        Ok(())
    }
    /// Whether the output is compressed (and indexed).
    pub fn compressed(&self) -> bool {
        self.bgzf.is_some()
    }
    /// Write the records of a closed segment.
    pub fn append(&mut self, segment: &Segment) -> Result<(), Error> {
        match (&segment.text, &mut self.bgzf, &mut self.plain) {
            (Text::Bgzf(bytes), Some(b), _) => {
                let base = self.output.named(b.append(bytes))?;
                if let Some(ix) = &mut self.indexer {
                    for &(tid, beg, end, from, to) in &segment.entries {
                        ix.add(tid, beg, end, base + from, base + to);
                    }
                }
            }
            (Text::Plain(bytes), _, Some(p)) => self.output.named(p.write_all(bytes))?,
            _ => return Err("a segment is compressed and the output is not, or not so".into()),
        }
        if let (Some(progress), Some((tid, end))) = (&self.progress, segment.end) {
            progress.reached(tid, end);
        }
        Ok(())
    }
    /// Complete the file and its index, and give them their names.
    pub fn finish(self) -> Result<(), Error> {
        let mut starts = Vec::new();
        if let Some(b) = self.bgzf {
            starts = self.output.named(b.finish())?.1;
        }
        if let Some(mut p) = self.plain {
            self.output.named(p.flush())?;
        }
        // The index comes first, so that whoever waits for the file finds both.
        if let Some(ix) = self.indexer {
            let (output, mut file) = Output::create(&index_path(&self.path, ix.is_csi()))?;
            let written = ix.bytes(&starts).and_then(|b| file.write_all(&b));
            output.named(written)?;
            output.publish()?;
        }
        self.output.publish()?;
        if let Some(progress) = &self.progress {
            progress.finish();
        }
        Ok(())
    }
}

/// Append `x` in decimal.
pub fn push_number(out: &mut Vec<u8>, x: i64) {
    let mut digits = [0u8; 20];
    let (mut at, mut rest) = (digits.len(), x.unsigned_abs());
    loop {
        at -= 1;
        digits[at] = b'0' + (rest % 10) as u8;
        rest /= 10;
        if rest == 0 {
            break;
        }
    }
    if x < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&digits[at..]);
}

pub fn join<T: ToString>(v: &[T], sep: &str) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

pub fn format_qual(q: f64) -> String {
    if q == f64::INFINITY {
        return "Infinity".to_owned();
    }
    let s = super::number::java_fixed(q, 2);
    s.strip_suffix(".00").map(str::to_string).unwrap_or(s)
}

/// The line of a variant on the contig `name`. In a GVCF it has `<NON_REF>` and SB too.
pub fn variant_line(name: &str, r: &VarRecord, ploidy: usize, gvcf: bool) -> String {
    let alts: Vec<String> = r
        .alts
        .iter()
        .map(|a| String::from_utf8_lossy(a).into_owned())
        .chain(gvcf.then(|| "<NON_REF>".to_string()))
        .collect();
    let sep = if r.phase.is_some() { "|" } else { "/" };
    let gt = if r.gt.is_empty() {
        vec!["."; ploidy].join(sep)
    } else {
        join(&r.gt, sep)
    };
    let info: Vec<String> = r.info.iter().map(|(k, v)| format!("{k}={v}")).collect();
    let (keys, sample) = sample_columns(r, gt, gvcf);
    format!(
        "{name}\t{}\t.\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        r.pos + 1,
        String::from_utf8_lossy(&r.ref_allele),
        if alts.is_empty() {
            ".".to_owned()
        } else {
            alts.join(",")
        },
        format_qual(r.qual),
        if r.low { "LowQual" } else { "." },
        info.join(";"),
        keys,
        sample
    )
}

/// The FORMAT column of a record and its sample's.
fn sample_columns(r: &VarRecord, gt: String, gvcf: bool) -> (String, String) {
    let mut v = vec![("GT", gt)];
    // GATK's genotype annotations (AD, DP, SB) skip uncalled samples, phased or not.
    let called = !r.gt.is_empty();
    if called {
        v.extend([("AD", join(&r.ad, ",")), ("DP", r.dp.to_string())]);
    }
    let quiet = r.alts.is_empty() && !gvcf;
    if quiet {
        let (keys, values): (Vec<_>, Vec<_>) = v.into_iter().unzip();
        return (keys.join(":"), values.join(":"));
    }
    v.push(("GQ", r.gq.to_string()));
    if let Some(p) = &r.phase {
        v.extend([("PGT", p.pgt.to_string()), ("PID", p.pid.clone())]);
    }
    v.push(("PL", join(&r.pl, ",")));
    if let Some(p) = &r.phase {
        v.push(("PS", p.ps.to_string()));
    }
    if called && gvcf {
        v.push(("SB", join(&r.sb, ",")));
    }
    let (keys, values): (Vec<_>, Vec<_>) = v.into_iter().unzip();
    (keys.join(":"), values.join(":"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::caller::Phase;

    #[test]
    fn uncalled_samples_have_no_depths() {
        let mut r = VarRecord {
            pos: 9,
            ref_allele: b"C".to_vec(),
            alts: vec![b"T".to_vec()],
            qual: 0.01,
            info: Vec::new(),
            gt: Vec::new(),
            ad: vec![0, 0, 0],
            dp: 0,
            gq: 0,
            pl: vec![0; 3],
            sb: [0; 4],
            phase: None,
            draws_qd: false,
            low: false,
        };
        let columns = |r: &VarRecord, gt: &str| {
            let (keys, values) = sample_columns(r, gt.into(), true);
            format!("{keys} {values}")
        };
        assert_eq!(columns(&r, "./."), "GT:GQ:PL ./.:0:0,0,0");
        r.phase = Some(Phase {
            pgt: "0|1",
            pid: "10_C_T".into(),
            ps: 10,
        });
        assert_eq!(
            columns(&r, ".|."),
            "GT:GQ:PGT:PID:PL:PS .|.:0:0|1:10_C_T:0,0,0:10"
        );
        r.gt = vec![0, 1];
        assert_eq!(
            columns(&r, "0|1"),
            "GT:AD:DP:GQ:PGT:PID:PL:PS:SB 0|1:0,0,0:0:0:0|1:10_C_T:0,0,0:10:0,0,0,0"
        );
    }

    #[test]
    fn what_an_output_leaves_out() {
        let shape = |within| Shape {
            sites_only: true,
            within: Some((within, [(0, 10, 20), (0, 20, 30), (1, 5, 9)].into())),
            known: None,
        };
        let taken = |within, records: &[(usize, i64, i64)]| -> Vec<bool> {
            let shape = shape(within);
            let takes = |&(tid, beg, end): &_| shape.takes(tid, beg, end);
            records.iter().map(takes).collect()
        };
        let records = [(0, 9, 11), (0, 15, 25), (0, 29, 31), (1, 5, 9), (1, 9, 10)];
        assert_eq!(
            taken(Within::StartsIn, &records),
            [false, true, true, true, false]
        );
        assert_eq!(
            taken(Within::EndsIn, &records),
            [true, true, false, true, false]
        );
        assert_eq!(
            taken(Within::Overlaps, &records),
            [true, true, true, true, false]
        );
        // The two that touch are not one.
        assert_eq!(
            taken(Within::Contained, &records),
            [false, false, false, true, false]
        );
        let shape = shape(Within::Overlaps);
        let line = b"c\t1\t.\tA\tC\t.\t.\tDP=3\tGT\t0/1\n";
        assert_eq!(shape.sites(line).unwrap(), b"c\t1\t.\tA\tC\t.\t.\tDP=3");
        let head = "##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
        let cut = "##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert_eq!(shape.header(head), cut);
        assert_eq!(Shape::default().header(head), head);
    }

    /// A compressed file without an index gets the records of every
    /// segment. In 0.1.5 it got only the header.
    #[test]
    fn segments_go_into_a_compressed_file_without_an_index() {
        use std::io::Read;
        let dir = std::env::temp_dir().join(format!("gatkrs-noindex-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for index in [true, false] {
            for (name, level) in [("x.vcf.gz", Some(3)), ("x.vcf", None)] {
                let path = dir.join(format!("{index}-{name}"));
                let contigs = [Contig::new("c", 100)];
                let mut out =
                    VcfWriter::create(&path, "#h\n", &contigs, index, &Shape::default()).unwrap();
                for pos in [10, 20] {
                    let mut seg = Segment::new(level, &Shape::default());
                    let line = format!("c\t{pos}\n");
                    seg.record(0, pos - 1, pos, &[line.as_bytes()]).unwrap();
                    seg.close().unwrap();
                    out.append(&seg).unwrap();
                }
                out.finish().unwrap();
                let bytes = std::fs::read(&path).unwrap();
                let mut text = String::new();
                if level.is_some() {
                    flate2::read::MultiGzDecoder::new(bytes.as_slice())
                        .read_to_string(&mut text)
                        .unwrap();
                } else {
                    text = String::from_utf8(bytes).unwrap();
                }
                assert_eq!(text, "#h\nc\t10\nc\t20\n", "{index} {name}");
                let tbi = index_path(&path, false).exists();
                assert_eq!(tbi, index && level.is_some(), "{index} {name}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
