//! BGZF VCF writing with TBI (or CSI for long contigs) index generation, and
//! the GVCF reference-block combiner.
use super::caller::VarRecord;
use super::io::{Contig, Error};
use super::pileup::{RefSite, bare_site};
use flate2::{Compression, Crc, write::DeflateEncoder};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const BLOCK: usize = 0xff00;
/// Compression level: a GVCF is a few thousandths larger than at level 6 and
/// takes a quarter less time to compress.
const LEVEL: u32 = 5;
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
            level: LEVEL,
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
    /// As [`VcfWriter::record`], with the line in `parts`.
    pub fn record(&mut self, tid: usize, beg: i64, end: i64, parts: &[&[u8]]) -> Result<(), Error> {
        if self.plain {
            for part in parts {
                self.bytes.inner.extend_from_slice(part);
            }
            return Ok(());
        }
        let from = self.bytes.virtual_offset();
        for part in parts {
            self.bytes.write_all(part)?;
        }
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
    /// `index` asks for an index beside a compressed file.
    pub fn create(
        path: &Path,
        header: &str,
        contigs: &[Contig],
        index: bool,
    ) -> Result<Self, Error> {
        let f = BufWriter::new(File::create(path)?);
        let gz = path.extension().is_some_and(|e| e == "gz");
        let mut w = if gz {
            let max = contigs.iter().map(|c| c.len).max().unwrap_or(0);
            Self {
                path: path.to_path_buf(),
                bgzf: Some(Bgzf::new(f)),
                plain: None,
                indexer: index
                    .then(|| Indexer::new(contigs.iter().map(|c| c.name.clone()).collect(), max)),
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
        if let Some(b) = &mut self.bgzf {
            b.flush_block()?;
            if let Some(ix) = &mut self.indexer {
                let base = b.coffset << 16;
                for &(tid, beg, end, from, to) in &segment.entries {
                    ix.add(tid, beg, end, base + from, base + to);
                }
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

/// GATK `GVCFBlockCombiner.parsePartitions`: the GQ bands [lower, upper)
/// that `--gvcf-gq-bands` (increasing upper bounds, at most 100) makes,
/// the last one up to 100.
pub fn gq_bands(upper: &[i32]) -> Vec<(i32, i32)> {
    let mut bands = Vec::new();
    let mut last = 0;
    for &u in upper {
        bands.push((last, u));
        last = u;
    }
    if last <= 99 {
        bands.push((last, 100));
    }
    bands
}

/// The lower bound of the band of each GQ from 0 to 99.
fn band_table(upper: &[i32]) -> [i32; 100] {
    let mut table = [0; 100];
    for (lo, hi) in gq_bands(upper) {
        for x in &mut table[lo.max(0) as usize..hi.min(100) as usize] {
            *x = lo;
        }
    }
    table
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

    /// Add `sites` sites of depth `dp`.
    fn push(&mut self, dp: u32, sites: usize) {
        match self {
            Depths::List(v) if v.len() + sites <= Self::LIST_MAX => {
                v.resize(v.len() + sites, dp);
            }
            Depths::List(v) => {
                let v = std::mem::take(v);
                let (counts, n) = (Vec::new(), 0);
                *self = Depths::Counts { counts, n };
                for d in v {
                    self.push(d, 1);
                }
                self.push(dp, sites);
            }
            Depths::Counts { counts, n } => {
                let d = dp as usize;
                if d >= counts.len() {
                    counts.resize(d + 1, 0);
                }
                counts[d] += sites as u64;
                *n += sites as u64;
            }
        }
    }

    /// The median depth, as GATK rounds it, and the smallest depth. Puts the
    /// depths in order.
    fn median_min(&mut self) -> (u32, u32) {
        let n = self.len();
        match self {
            Depths::List(d) => {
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
    /// The last block written, for its room.
    spare: Option<Block>,
    /// The line being written.
    line: Vec<u8>,
    pub bp_resolution: bool,
    /// The band of each GQ (`--gvcf-gq-bands`).
    bands: [i32; 100],
    /// `--floor-blocks`: a block gets the lower bound of its band as GQ, and
    /// neither PL nor MIN_DP.
    pub floor_blocks: bool,
    /// End (exclusive) of the last variant record, by contig.
    var_end: Option<(usize, i64)>,
    /// What a position without reads gets.
    bare: (RefSite, Vec<i32>),
}

/// Append `x` in decimal.
fn push_number(out: &mut Vec<u8>, x: i64) {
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
    let s = super::number::java_fixed(q, 2);
    s.strip_suffix(".00").map(str::to_string).unwrap_or(s)
}

impl GvcfWriter {
    pub fn new(out: VcfWriter, names: Vec<String>, ploidy: usize) -> Self {
        Self {
            out,
            names,
            ploidy,
            block: None,
            spare: None,
            line: Vec::new(),
            bp_resolution: false,
            bands: band_table(&crate::calling::hc::default_gq_bands()),
            floor_blocks: false,
            var_end: None,
            bare: bare_site(ploidy),
        }
    }
    /// Use the bands of `--gvcf-gq-bands` (their upper bounds).
    pub fn set_bands(&mut self, upper: &[i32]) {
        self.bands = band_table(upper);
    }
    fn flush(&mut self) -> Result<(), Error> {
        let Some(mut b) = self.block.take() else {
            return Ok(());
        };
        let (dp, min_dp) = b.dps.median_min();
        let gq = b.pl[1..].iter().copied().min().unwrap_or(0).min(99);
        let line = &mut self.line;
        line.clear();
        line.extend_from_slice(self.names[b.tid].as_bytes());
        line.push(b'\t');
        push_number(line, b.start + 1);
        line.extend_from_slice(b"\t.\t");
        line.push(b.ref_base);
        line.extend_from_slice(b"\t<NON_REF>\t.\t.\tEND=");
        push_number(line, b.end + 1);
        let floor = self.floor_blocks;
        line.extend_from_slice(if floor {
            b"\tGT:DP:GQ\t"
        } else {
            b"\tGT:DP:GQ:MIN_DP:PL\t"
        });
        for i in 0..self.ploidy {
            line.extend_from_slice(if i == 0 { b"0" } else { b"/0" });
        }
        line.push(b':');
        push_number(line, dp.into());
        line.push(b':');
        push_number(line, if floor { b.band } else { gq }.into());
        if !floor {
            line.push(b':');
            push_number(line, min_dp.into());
            for (i, &pl) in b.pl.iter().enumerate() {
                line.push(if i == 0 { b':' } else { b',' });
                push_number(line, pl.into());
            }
        }
        line.push(b'\n');
        self.out.record(b.tid, b.start, b.end + 1, line)?;
        // The next block takes its place.
        self.spare = Some(b);
        Ok(())
    }
    /// Add a reference site with the PLs `pl`.
    pub fn add_ref(
        &mut self,
        tid: usize,
        site: &RefSite,
        pl: &[i32],
        ref_base: u8,
    ) -> Result<(), Error> {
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
                join(pl, ",")
            );
            return self
                .out
                .record(tid, site.pos, site.pos + 1, line.as_bytes());
        }
        // GATK leaves out reference blocks under a variant record (a deletion).
        if self.var_end.is_some_and(|(t, e)| t == tid && site.pos < e) {
            return Ok(());
        }
        self.add_sites(tid, site.pos, 1, (site, pl), ref_base)
    }

    /// Add positions without reads from `pos` on, one for each of `bases`.
    pub fn add_bare(&mut self, tid: usize, mut pos: i64, bases: &[u8]) -> Result<(), Error> {
        let (mut site, pl) = self.bare.clone();
        if self.bp_resolution {
            for &base in bases {
                site.pos = pos;
                self.add_ref(tid, &site, &pl, base)?;
                pos += 1;
            }
            return Ok(());
        }
        // As in `add_ref`, nothing under a variant record.
        let under = match self.var_end {
            Some((t, e)) if t == tid => (e - pos).max(0) as usize,
            _ => 0,
        };
        match bases.get(under..) {
            Some(bases @ &[first, ..]) => {
                self.add_sites(tid, pos + under as i64, bases.len(), (&site, &pl), first)
            }
            _ => Ok(()),
        }
    }

    /// Add `n` positions from `pos` on that are all like `site`; the first has
    /// the base `ref_base`.
    fn add_sites(
        &mut self,
        tid: usize,
        pos: i64,
        n: usize,
        (site, pl): (&RefSite, &[i32]),
        ref_base: u8,
    ) -> Result<(), Error> {
        let end = pos + n as i64 - 1;
        let bd = self.bands[site.gq.clamp(0, 99) as usize];
        if let Some(b) = self.block.as_mut()
            && b.tid == tid
            && b.end + 1 == pos
            && b.band == bd
        {
            b.end = end;
            b.dps.push(site.dp, n);
            for (x, &y) in b.pl.iter_mut().zip(pl) {
                *x = (*x).min(y);
            }
            return Ok(());
        }
        self.flush()?;
        let (mut depths, mut pls) = (Vec::new(), Vec::new());
        if let Some(Block { dps, pl, .. }) = self.spare.take() {
            pls = pl;
            if let Depths::List(list) = dps {
                depths = list;
            }
        }
        depths.clear();
        pls.clear();
        pls.extend_from_slice(pl);
        let mut dps = Depths::List(depths);
        dps.push(site.dp, n);
        self.block = Some(Block {
            tid,
            start: pos,
            end,
            ref_base,
            band: bd,
            dps,
            pl: pls,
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

    fn record(pos: i64, r: &[u8], a: &[u8]) -> VarRecord {
        VarRecord {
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
        }
    }

    /// GATK writes reference blocks again right after the last record, also
    /// where an earlier, longer deletion still reaches.
    #[test]
    fn reference_blocks_resume_after_a_record_inside_a_deletion() {
        let path = std::env::temp_dir().join(format!("gatkrs-blocks-{}.g.vcf", std::process::id()));
        let out = VcfWriter::create(&path, "", &[Contig::new("c", 100)], true).unwrap();
        let mut w = GvcfWriter::new(out, vec!["c".into()], 2);
        let site = |pos: i64| RefSite {
            pos,
            dp: 10,
            gq: 30,
            ad: (10, 0),
        };
        w.add_var(0, &record(10, b"ACGTACGTAC", b"A")).unwrap();
        for pos in 11..13 {
            w.add_ref(0, &site(pos), &[0, 30, 300], b'A').unwrap();
        }
        w.add_var(0, &record(13, b"T", b"G")).unwrap();
        for pos in 14..25 {
            w.add_ref(0, &site(pos), &[0, 30, 300], b'A').unwrap();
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

    /// A stretch without reads added at once is written as position by position.
    #[test]
    fn a_bare_stretch_is_its_positions() {
        let bases = b"ACGTACGTACGTACGTACGT".repeat(300);
        let write = |name: &str, bp: bool, at_once: bool| {
            let path =
                std::env::temp_dir().join(format!("gatkrs-bare-{name}-{}.vcf", std::process::id()));
            let contigs = [Contig::new("c", 10_000)];
            let out = VcfWriter::create(&path, "", &contigs, false).unwrap();
            let mut w = GvcfWriter::new(out, vec!["c".into()], 2);
            w.bp_resolution = bp;
            // The deletion hides the first positions of the stretch.
            w.add_var(0, &record(10, b"ACGTACGTAC", b"A")).unwrap();
            if at_once {
                w.add_bare(0, 11, &bases[..4]).unwrap();
                w.add_bare(0, 15, &bases[4..]).unwrap();
            } else {
                for (pos, &base) in (11..).zip(&bases) {
                    let (bare, pl) = bare_site(2);
                    let site = RefSite { pos, ..bare };
                    w.add_ref(0, &site, &pl, base).unwrap();
                }
            }
            w.finish().unwrap();
            let text = std::fs::read_to_string(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            text
        };
        for bp in [false, true] {
            assert_eq!(write("once", bp, true), write("each", bp, false));
        }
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
                let mut out = VcfWriter::create(&path, "#h\n", &contigs, index).unwrap();
                for pos in [10, 20] {
                    let mut seg = Segment::new(level);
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
