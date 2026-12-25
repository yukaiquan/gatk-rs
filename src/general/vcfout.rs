//! BGZF VCF writing with TBI (or CSI for long contigs) index generation, and
//! the GVCF reference-block combiner.
use super::caller::VarRecord;
use super::io::Error;
use super::pileup::RefSite;
use flate2::{Compression, Crc, write::DeflateEncoder};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const BLOCK: usize = 0xff00;
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

fn compress_block(data: &[u8], level: u32) -> std::io::Result<Vec<u8>> {
    let mut enc = DeflateEncoder::new(
        Vec::with_capacity(data.len() / 2 + 64),
        Compression::new(level),
    );
    enc.write_all(data)?;
    let mut c = enc.finish()?;
    if c.len() + 26 > 65536 {
        // Store uncompressed (deflate stored block) when compression fails.
        let mut enc = DeflateEncoder::new(Vec::new(), Compression::new(0));
        enc.write_all(data)?;
        c = enc.finish()?;
    }
    let mut crc = Crc::new();
    crc.update(data);
    let bsize = (c.len() + 25) as u16;
    let mut out = Vec::with_capacity(c.len() + 26);
    out.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&c);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    Ok(out)
}

pub struct Bgzf<W: Write> {
    inner: W,
    buf: Vec<u8>,
    coffset: u64,
    level: u32,
}
impl<W: Write> Bgzf<W> {
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            buf: Vec::with_capacity(BLOCK),
            coffset: 0,
            level: 6,
        }
    }
    pub fn with_level(inner: W, level: u32) -> Self {
        Self {
            level,
            ..Self::new(inner)
        }
    }
    pub fn virtual_offset(&self) -> u64 {
        (self.coffset << 16) | self.buf.len() as u64
    }
    fn flush_block(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let b = compress_block(&self.buf, self.level)?;
        self.inner.write_all(&b)?;
        self.coffset += b.len() as u64;
        self.buf.clear();
        Ok(())
    }
    pub fn write_all(&mut self, mut data: &[u8]) -> std::io::Result<()> {
        while !data.is_empty() {
            let room = BLOCK - self.buf.len();
            let n = room.min(data.len());
            self.buf.extend_from_slice(&data[..n]);
            data = &data[n..];
            if self.buf.len() == BLOCK {
                self.flush_block()?;
            }
        }
        Ok(())
    }
    pub fn finish(mut self) -> std::io::Result<W> {
        self.flush_block()?;
        self.inner.write_all(&EOF)?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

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

/// Collects index entries while records are written.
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
    pub fn write(&self, path: &Path) -> Result<(), Error> {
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
                    b.extend_from_slice(&chunks[0].0.to_le_bytes());
                }
                b.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
                for (s, e) in chunks {
                    b.extend_from_slice(&s.to_le_bytes());
                    b.extend_from_slice(&e.to_le_bytes());
                }
            }
            if let Some(first) = r.first {
                b.extend_from_slice(&pseudo.to_le_bytes());
                if self.csi {
                    b.extend_from_slice(&0u64.to_le_bytes());
                }
                b.extend_from_slice(&2i32.to_le_bytes());
                b.extend_from_slice(&first.to_le_bytes());
                b.extend_from_slice(&r.last.to_le_bytes());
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
                    b.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
        b.extend_from_slice(&0u64.to_le_bytes());
        let mut w = Bgzf::new(BufWriter::new(File::create(path)?));
        w.write_all(&b)?;
        w.finish()?;
        Ok(())
    }
}

pub fn index_path(vcf: &Path, csi: bool) -> PathBuf {
    let mut s = vcf.as_os_str().to_owned();
    s.push(if csi { ".csi" } else { ".tbi" });
    PathBuf::from(s)
}

/// Consecutive records, compressed apart from the file they will go to.
pub struct Segment {
    /// Compressed text without an end-of-file block, or plain text.
    bytes: Bgzf<Vec<u8>>,
    plain: bool,
    /// Per record: contig, start, end, and virtual offsets from the start of the segment.
    entries: Vec<(usize, i64, i64, u64, u64)>,
}

impl Segment {
    /// `level` is the compression level, or `None` for plain text.
    pub fn new(level: Option<u32>) -> Self {
        Self {
            bytes: Bgzf::with_level(Vec::new(), level.unwrap_or(0)),
            plain: level.is_none(),
            entries: Vec::new(),
        }
    }
    /// As [`VcfWriter::record`].
    pub fn record(&mut self, tid: usize, beg: i64, end: i64, line: &[u8]) -> Result<(), Error> {
        if self.plain {
            self.bytes.inner.extend_from_slice(line);
            return Ok(());
        }
        let from = self.bytes.virtual_offset();
        self.bytes.write_all(line)?;
        self.entries
            .push((tid, beg, end, from, self.bytes.virtual_offset()));
        Ok(())
    }
    /// Compress what is still pending. Call it on the thread that filled the segment.
    pub fn close(&mut self) -> Result<(), Error> {
        Ok(self.bytes.flush_block()?)
    }
}

/// Indexed, BGZF-compressed VCF output (plain text when the path does not end in .gz).
pub struct VcfWriter {
    path: PathBuf,
    bgzf: Option<Bgzf<BufWriter<File>>>,
    plain: Option<BufWriter<File>>,
    indexer: Option<Indexer>,
}
impl VcfWriter {
    pub fn create(path: &Path, header: &str, contigs: &[(String, i64)]) -> Result<Self, Error> {
        let f = BufWriter::new(File::create(path)?);
        let gz = path.extension().is_some_and(|e| e == "gz");
        let mut w = if gz {
            let max = contigs.iter().map(|c| c.1).max().unwrap_or(0);
            Self {
                path: path.to_path_buf(),
                bgzf: Some(Bgzf::new(f)),
                plain: None,
                indexer: Some(Indexer::new(
                    contigs.iter().map(|c| c.0.clone()).collect(),
                    max,
                )),
            }
        } else {
            Self {
                path: path.to_path_buf(),
                bgzf: None,
                plain: Some(f),
                indexer: None,
            }
        };
        w.raw(header.as_bytes())?;
        if let Some(b) = w.bgzf.as_mut() {
            b.flush_block()?;
        }
        Ok(w)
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
        let vs = self.bgzf.as_ref().map(|b| b.virtual_offset()).unwrap_or(0);
        self.raw(line)?;
        if let (Some(b), Some(ix)) = (&self.bgzf, &mut self.indexer) {
            let ve = b.virtual_offset();
            ix.add(tid, beg, end, vs, ve);
        }
        Ok(())
    }
    /// Whether the output is compressed (and indexed).
    pub fn compressed(&self) -> bool {
        self.bgzf.is_some()
    }
    /// Write the records of a closed segment.
    pub fn append(&mut self, segment: &Segment) -> Result<(), Error> {
        let bytes = segment.bytes.inner.as_slice();
        if let (Some(b), Some(ix)) = (&mut self.bgzf, &mut self.indexer) {
            b.flush_block()?;
            let base = b.coffset << 16;
            for &(tid, beg, end, from, to) in &segment.entries {
                ix.add(tid, beg, end, base + from, base + to);
            }
            b.inner.write_all(bytes)?;
            b.coffset += bytes.len() as u64;
        } else if let Some(p) = &mut self.plain {
            p.write_all(bytes)?;
        }
        Ok(())
    }
    pub fn finish(self) -> Result<(), Error> {
        if let Some(b) = self.bgzf {
            b.finish()?;
        }
        if let Some(mut p) = self.plain {
            p.flush()?;
        }
        if let Some(ix) = self.indexer {
            ix.write(&index_path(&self.path, ix.is_csi()))?;
        }
        Ok(())
    }
}

fn band(gq: i32) -> i32 {
    let g = gq.clamp(0, 99);
    match g {
        0..=59 => g,
        60..=69 => 60,
        70..=79 => 70,
        80..=89 => 80,
        90..=98 => 90,
        _ => 99,
    }
}

struct Block {
    tid: usize,
    start: i64,
    end: i64,
    ref_base: u8,
    band: i32,
    dps: Depths,
    pl: Vec<i32>,
}

/// The depths of a block's sites, for its median and minimum. A long block
/// keeps counts per depth instead of every depth, so a block over a long
/// uncovered stretch does not grow with its length.
enum Depths {
    List(Vec<u32>),
    Counts { counts: Vec<u64>, n: u64 },
}

impl Depths {
    const LIST_MAX: usize = 4096;

    fn push(&mut self, dp: u32) {
        match self {
            Depths::List(v) if v.len() < Self::LIST_MAX => v.push(dp),
            Depths::List(v) => {
                let mut counts = Vec::new();
                for &d in v.iter().chain(std::iter::once(&dp)) {
                    let d = d as usize;
                    if d >= counts.len() {
                        counts.resize(d + 1, 0);
                    }
                    counts[d] += 1;
                }
                let n = v.len() as u64 + 1;
                *self = Depths::Counts { counts, n };
            }
            Depths::Counts { counts, n } => {
                let d = dp as usize;
                if d >= counts.len() {
                    counts.resize(d + 1, 0);
                }
                counts[d] += 1;
                *n += 1;
            }
        }
    }

    /// The median depth, as GATK rounds it, and the smallest depth.
    fn median_min(&self) -> (u32, u32) {
        let n = self.len();
        match self {
            Depths::List(v) => {
                let mut d = v.clone();
                d.sort_unstable();
                ((d[(n - 1) / 2] + d[n / 2]).div_ceil(2), d[0])
            }
            Depths::Counts { .. } => (
                (self.kth((n - 1) / 2) + self.kth(n / 2)).div_ceil(2),
                self.kth(0),
            ),
        }
    }

    /// The `k`-th smallest depth (from 0), from the counts.
    fn kth(&self, k: usize) -> u32 {
        match self {
            Depths::List(v) => {
                let mut d = v.clone();
                d.sort_unstable();
                d[k]
            }
            Depths::Counts { counts, .. } => {
                let mut seen = 0u64;
                for (d, &c) in counts.iter().enumerate() {
                    seen += c;
                    if seen > k as u64 {
                        return d as u32;
                    }
                }
                unreachable!("k is below the number of depths")
            }
        }
    }

    fn len(&self) -> usize {
        match self {
            Depths::List(v) => v.len(),
            Depths::Counts { n, .. } => *n as usize,
        }
    }
}

/// Merges reference sites into GQ-banded blocks and writes GVCF lines.
pub struct GvcfWriter {
    pub out: VcfWriter,
    names: Vec<String>,
    ploidy: usize,
    block: Option<Block>,
    pub bp_resolution: bool,
    /// End (exclusive) of the last variant record, by contig.
    var_end: Option<(usize, i64)>,
}

pub fn join<T: ToString>(v: &[T], sep: &str) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

pub fn format_qual(q: f64) -> String {
    let s = crate::general::caller::java_fixed(q, 2);
    s.strip_suffix(".00").map(str::to_string).unwrap_or(s)
}

impl GvcfWriter {
    pub fn new(out: VcfWriter, names: Vec<String>, ploidy: usize) -> Self {
        Self {
            out,
            names,
            ploidy,
            block: None,
            bp_resolution: false,
            var_end: None,
        }
    }
    fn flush(&mut self) -> Result<(), Error> {
        let Some(b) = self.block.take() else {
            return Ok(());
        };
        let (dp, min_dp) = b.dps.median_min();
        let gq = b.pl[1..].iter().copied().min().unwrap_or(0).min(99);
        let gt = vec!["0"; self.ploidy].join("/");
        let line = format!(
            "{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t{}:{}:{}:{}:{}\n",
            self.names[b.tid],
            b.start + 1,
            b.ref_base as char,
            b.end + 1,
            gt,
            dp,
            gq,
            min_dp,
            join(&b.pl, ",")
        );
        self.out.record(b.tid, b.start, b.end + 1, line.as_bytes())
    }
    pub fn add_ref(&mut self, tid: usize, site: &RefSite, ref_base: u8) -> Result<(), Error> {
        if self.bp_resolution {
            let line = format!(
                "{}\t{}\t.\t{}\t<NON_REF>\t.\t.\t.\tGT:AD:DP:GQ:PL\t{}:{},{}:{}:{}:{}\n",
                self.names[tid],
                site.pos + 1,
                ref_base as char,
                vec!["0"; self.ploidy].join("/"),
                site.ad.0,
                site.ad.1,
                site.dp,
                site.gq.min(99),
                join(&site.pl, ",")
            );
            return self
                .out
                .record(tid, site.pos, site.pos + 1, line.as_bytes());
        }
        // GATK leaves out reference blocks under a variant record (a deletion).
        if self.var_end.is_some_and(|(t, e)| t == tid && site.pos < e) {
            return Ok(());
        }
        let bd = band(site.gq);
        if let Some(b) = self.block.as_mut()
            && b.tid == tid
            && b.end + 1 == site.pos
            && b.band == bd
        {
            b.end = site.pos;
            b.dps.push(site.dp);
            for (x, &y) in b.pl.iter_mut().zip(&site.pl) {
                *x = (*x).min(y);
            }
            return Ok(());
        }
        self.flush()?;
        self.block = Some(Block {
            tid,
            start: site.pos,
            end: site.pos,
            ref_base,
            band: bd,
            dps: Depths::List(vec![site.dp]),
            pl: site.pl.clone(),
        });
        Ok(())
    }
    pub fn add_var(&mut self, tid: usize, r: &VarRecord) -> Result<(), Error> {
        self.flush()?;
        let end = r.pos + r.ref_allele.len() as i64;
        // GATK remembers only the last record's end, even when an earlier
        // deletion reaches further (`GVCFBlockCombiner.nextAvailableStart`).
        self.var_end = Some((tid, end));
        let alts: Vec<String> = r
            .alts
            .iter()
            .map(|a| String::from_utf8_lossy(a).into_owned())
            .chain(std::iter::once("<NON_REF>".to_string()))
            .collect();
        let sep = if r.phase.is_some() { "|" } else { "/" };
        let gt = if r.gt.is_empty() {
            vec!["."; self.ploidy].join(sep)
        } else {
            join(&r.gt, sep)
        };
        let info: Vec<String> = r.info.iter().map(|(k, v)| format!("{k}={v}")).collect();
        let (keys, sample) = sample_columns(r, gt);
        let line = format!(
            "{}\t{}\t.\t{}\t{}\t{}\t.\t{}\t{}\t{}\n",
            self.names[tid],
            r.pos + 1,
            String::from_utf8_lossy(&r.ref_allele),
            alts.join(","),
            format_qual(r.qual),
            info.join(";"),
            keys,
            sample
        );
        self.out.record(
            tid,
            r.pos,
            r.pos + r.ref_allele.len() as i64,
            line.as_bytes(),
        )
    }
    pub fn finish(mut self) -> Result<(), Error> {
        self.flush()?;
        self.out.finish()
    }
}

/// GVCF header in the layout GATK HaplotypeCaller writes.
pub fn gvcf_header(
    contigs: &[(String, i64)],
    sample: &str,
    command: &str,
    phasing: bool,
) -> String {
    let mut h = String::new();
    h.push_str("##fileformat=VCFv4.2\n");
    h.push_str("##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">\n");
    h.push_str("##FILTER=<ID=LowQual,Description=\"Low quality\">\n");
    h.push_str("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n");
    h.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">\n");
    h.push_str("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n");
    h.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    h.push_str("##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n");
    if phasing {
        h.push_str("##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">\n");
        h.push_str("##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">\n");
    }
    h.push_str("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">\n");
    if phasing {
        h.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">\n");
    }
    h.push_str("##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">\n");
    let mut bands: Vec<(i32, i32)> = (0..60).map(|i| (i, i + 1)).collect();
    bands.extend([(60, 70), (70, 80), (80, 90), (90, 99), (99, 100)]);
    let mut lines: Vec<String> = bands
        .iter()
        .map(|(a, b)| format!("##GVCFBlock{a}-{b}=minGQ={a}(inclusive),maxGQ={b}(exclusive)\n"))
        .collect();
    lines.sort();
    for l in lines {
        h.push_str(&l);
    }
    h.push_str("##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">\n");
    h.push_str("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">\n");
    h.push_str(
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n",
    );
    h.push_str("##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">\n");
    h.push_str("##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">\n");
    h.push_str("##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">\n");
    h.push_str("##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">\n");
    h.push_str("##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">\n");
    h.push_str("##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">\n");
    h.push_str("##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">\n");
    for (n, l) in contigs {
        h.push_str(&format!("##contig=<ID={n},length={l}>\n"));
    }
    h.push_str(&format!(
        "##gatkrsCommandLine=<ID=HaplotypeCaller,CommandLine=\"{}\">\n",
        command.replace('"', "'")
    ));
    h.push_str("##source=HaplotypeCaller\n");
    h.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    ));
    h
}

/// The FORMAT column of a record and its sample's.
fn sample_columns(r: &VarRecord, gt: String) -> (String, String) {
    let mut v = vec![("GT", gt)];
    // GATK's genotype annotations (AD, DP, SB) skip uncalled samples, phased or not.
    let called = !r.gt.is_empty();
    if called {
        v.extend([("AD", join(&r.ad, ",")), ("DP", r.dp.to_string())]);
    }
    v.push(("GQ", r.gq.to_string()));
    if let Some(p) = &r.phase {
        v.extend([("PGT", p.pgt.to_string()), ("PID", p.pid.clone())]);
    }
    v.push(("PL", join(&r.pl, ",")));
    if let Some(p) = &r.phase {
        v.push(("PS", p.ps.to_string()));
    }
    if called {
        v.push(("SB", join(&r.sb, ",")));
    }
    let (keys, values): (Vec<_>, Vec<_>) = v.into_iter().unzip();
    (keys.join(":"), values.join(":"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::general::caller::Phase;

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
        };
        let columns = |r: &VarRecord, gt: &str| {
            let (keys, values) = sample_columns(r, gt.into());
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

    /// GATK writes reference blocks again right after the last record, also
    /// where an earlier, longer deletion still reaches.
    #[test]
    fn reference_blocks_resume_after_a_record_inside_a_deletion() {
        let path = std::env::temp_dir().join(format!("gatkrs-blocks-{}.g.vcf", std::process::id()));
        let out = VcfWriter::create(&path, "", &[("c".into(), 100)]).unwrap();
        let mut w = GvcfWriter::new(out, vec!["c".into()], 2);
        let record = |pos: i64, r: &[u8], a: &[u8]| VarRecord {
            pos,
            ref_allele: r.to_vec(),
            alts: vec![a.to_vec()],
            qual: 50.0,
            info: Vec::new(),
            gt: vec![0, 1],
            ad: vec![5, 5, 0],
            dp: 10,
            gq: 99,
            pl: vec![100, 0, 100, 110, 110, 200],
            sb: [3, 2, 3, 2],
            phase: None,
        };
        let site = |pos: i64| RefSite {
            pos,
            dp: 10,
            pl: vec![0, 30, 300],
            gq: 30,
            ad: (10, 0),
        };
        w.add_var(0, &record(10, b"ACGTACGTAC", b"A")).unwrap();
        for pos in 11..13 {
            w.add_ref(0, &site(pos), b'A').unwrap();
        }
        w.add_var(0, &record(13, b"T", b"G")).unwrap();
        for pos in 14..25 {
            w.add_ref(0, &site(pos), b'A').unwrap();
        }
        w.finish().unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        let starts: Vec<&str> = text
            .lines()
            .map(|l| l.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(starts, ["11", "14", "15"]);
        assert!(text.contains("END=25\t"));
    }
}
