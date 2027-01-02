//! Streaming reader for (multi-sample) GVCF/VCF text, plain or bgzipped.
//!
//! A record keeps its line as read and the offsets of its columns; callers
//! look up only the INFO and FORMAT values they need. With intervals, an
//! indexed file is read only around them.

pub mod known;
pub mod scan;

use super::combine::record::{Names, Record, SHORT};
use super::files::{check_whole, named};
use super::inflate::Blocks;
use super::io::{Contig, Error, Interval, Reference};
use noodles::bgzf;
use noodles::bgzf::io::Seek as _;
use noodles::csi::BinningIndex;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

pub const NON_REF: &[u8] = b"<NON_REF>";
/// What GATK wrote for `*` before version 3.5.
pub const OLD_SPAN_DEL: &[u8] = b"<*:DEL>";

/// A column or value of a record: byte offsets into its line.
type Span = (u32, u32);

#[derive(Clone, Debug)]
pub struct Rec {
    /// Reference (FASTA) contig index.
    pub tid: usize,
    /// 0-based start.
    pub pos: i64,
    /// 0-based inclusive end (END for blocks, else pos + len(REF) - 1).
    pub end: i64,
    /// Order in which a multi-input merge handed this record out (0 when unused).
    pub seq: u64,
    line: Vec<u8>,
    id: Span,
    ref_allele: Span,
    alt: Span,
    info: Span,
    format: Span,
    /// Start of every sample column; empty when there is only one.
    samples: Vec<u32>,
    block: bool,
}

impl Rec {
    pub fn line(&self) -> &[u8] {
        &self.line
    }
    /// The buffer that held the line, for reuse.
    pub fn into_line(self) -> Vec<u8> {
        self.line
    }
    fn get(&self, s: Span) -> &[u8] {
        &self.line[s.0 as usize..s.1 as usize]
    }
    /// Reference block: only `<NON_REF>` as ALT.
    pub fn is_block(&self) -> bool {
        self.block
    }
    pub fn id(&self) -> &[u8] {
        self.get(self.id)
    }
    pub fn ref_allele(&self) -> &[u8] {
        self.get(self.ref_allele)
    }
    /// ALT alleles in file order (may include `<NON_REF>` and `*`).
    pub fn alts(&self) -> impl Iterator<Item = &[u8]> {
        let alt = self.get(self.alt);
        alt.split(|&b| b == b',').filter(move |_| alt != b".")
    }
    /// INFO entries in file order; flags have `None`.
    pub fn info_entries(&self) -> impl Iterator<Item = (&[u8], Option<&[u8]>)> {
        let info = self.get(self.info);
        info.split(|&b| b == b';')
            .filter(move |_| info != b".")
            .map(|kv| match kv.iter().position(|&b| b == b'=') {
                Some(i) => (&kv[..i], Some(&kv[i + 1..])),
                None => (kv, None),
            })
    }
    pub fn info(&self, key: &[u8]) -> Option<&[u8]> {
        self.info_entries()
            .find(|(k, _)| *k == key)
            .and_then(|(_, v)| v)
    }
    /// The FORMAT column (empty if the line has none).
    pub fn format(&self) -> &[u8] {
        self.get(self.format)
    }
    /// The column of sample `s`, if the line has it.
    pub fn sample(&self, s: usize) -> Option<&[u8]> {
        if self.samples.is_empty() {
            let start = self.format.1 as usize + 1;
            return (s == 0 && start <= self.line.len()).then(|| &self.line[start..]);
        }
        let start = *self.samples.get(s)? as usize;
        let end = self
            .samples
            .get(s + 1)
            .map_or(self.line.len(), |&e| e as usize - 1);
        Some(&self.line[start..end])
    }
    /// How many sample columns the line has.
    pub fn sample_count(&self) -> usize {
        if self.samples.is_empty() {
            usize::from(self.sample(0).is_some())
        } else {
            self.samples.len()
        }
    }
    /// The sample columns, in order.
    pub fn sample_texts(&self) -> impl Iterator<Item = &[u8]> {
        (0..self.sample_count()).filter_map(|s| self.sample(s))
    }
    /// FORMAT value of `key` for sample `s` (`None` if absent or ".").
    pub fn fmt(&self, s: usize, key: &[u8]) -> Option<&[u8]> {
        let i = self.format().split(|&b| b == b':').position(|k| k == key)?;
        let v = self.sample(s)?.split(|&b| b == b':').nth(i)?;
        (v != b".").then_some(v)
    }
}

impl Rec {
    /// The record that a merge wrote as `line`, for a place on contig `tid`.
    pub fn merged((tid, pos): (usize, i64), mut line: Vec<u8>) -> Self {
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        let mut tabs = memchr::memchr_iter(b'\t', &line).map(|i| i as u32);
        tabs.next();
        let mut from = tabs.next().map_or(0, |i| i + 1);
        let mut column = || {
            let to = tabs.next().unwrap_or(line.len() as u32);
            (std::mem::replace(&mut from, to + 1), to)
        };
        let (id, ref_allele, alt) = (column(), column(), column());
        let (_qual, _filter, info, format) = (column(), column(), column(), column());
        let samples = std::iter::once(format.1 + 1).chain(tabs.map(|i| i + 1));
        let samples = samples.collect();
        Self {
            tid,
            pos,
            end: pos + (ref_allele.1 - ref_allele.0) as i64 - 1,
            seq: 0,
            id,
            ref_allele,
            alt,
            info,
            format,
            samples,
            block: false,
            line,
        }
    }

    /// The same for a reference block up to `end`.
    pub fn merged_block(at: (usize, i64), end: i64, line: Vec<u8>) -> Self {
        Self {
            end,
            block: true,
            ..Self::merged(at, line)
        }
    }

    /// GATK merges only records that have `<NON_REF>`, as HaplotypeCaller
    /// writes them; `place` names this one.
    pub fn check_non_ref(&self, place: impl Fn() -> String) -> Result<(), Error> {
        if self.alts().any(|a| a == NON_REF) {
            return Ok(());
        }
        Err(format!(
            "the record at {} has no <NON_REF> allele. The input must be a GVCF, as HaplotypeCaller \
             writes it with -ERC GVCF or BP_RESOLUTION",
            place()
        )
        .into())
    }

    /// An allele that htsjdk does not read, if there is one.
    fn bad_allele(&self) -> Option<&[u8]> {
        let bases = |a: &[u8]| {
            !a.is_empty()
                && a.iter()
                    .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
        };
        let plain = |a: &&[u8]| bases(a) || *a == b"*" || a.first() == Some(&b'<');
        if !bases(self.ref_allele()) {
            return Some(self.ref_allele());
        }
        self.alts().find(|a| !plain(a))
    }

    /// GATK `isUnmixedMnpIgnoringNonRef`: REF and every ALT have the same
    /// length, of two bases or more.
    pub fn is_mnp(&self) -> bool {
        let n = self.ref_allele().len();
        n > 1
            && self
                .alts()
                .all(|a| a == NON_REF || (a.len() == n && a[0] != b'<'))
    }
}

/// For each FORMAT key whether all samples lack it. GT never counts as lacking.
fn empty_format<'a, I: Iterator<Item = &'a [u8]>>(
    format: &[u8],
    samples: impl Fn() -> I,
) -> Vec<bool> {
    let keys = format.split(|&b| b == b':').enumerate();
    keys.map(|(k, key)| {
        key != b"GT"
            && samples().all(|s| {
                let value = s.split(|&b| b == b':').nth(k);
                value.is_none_or(|v| v == b".")
            })
    })
    .collect()
}

/// Take the FORMAT keys that no sample gives a value for out of an output
/// line: htsjdk writes only those that a genotype has.
pub fn drop_empty_format(line: &mut Vec<u8>) {
    drop_unused_format(line, b"");
}

/// The same, where the values in `hidden` count too. It has columns that are not
/// written, each after a tab.
pub fn drop_unused_format(line: &mut Vec<u8>, hidden: &[u8]) {
    let mut columns = line.split(|&b| b == b'\t').skip(8);
    let Some(format) = columns.next() else { return };
    let hidden = hidden.split(|&b| b == b'\t').skip(1);
    let empty = empty_format(format, || columns.clone().chain(hidden.clone()));
    if !empty.contains(&true) {
        return;
    }
    let start = format.as_ptr() as usize - line.as_ptr() as usize;
    let mut rest = Vec::with_capacity(line.len() - start);
    for (c, column) in std::iter::once(format).chain(columns).enumerate() {
        if c > 0 {
            rest.push(b'\t');
        }
        let values = column.split(|&b| b == b':').zip(&empty);
        let mut end = rest.len();
        for (i, (v, _)) in values.filter(|(_, empty)| !**empty).enumerate() {
            if i > 0 {
                rest.push(b':');
            }
            rest.extend_from_slice(v);
            if i == 0 || v != b"." {
                end = rest.len();
            }
        }
        rest.truncate(end);
    }
    line.truncate(start);
    line.extend_from_slice(&rest);
}

/// An integer as Rust's `parse::<i64>` reads it.
pub fn parse_int(v: &[u8]) -> Option<i64> {
    if (1..=18).contains(&v.len()) && v.iter().all(u8::is_ascii_digit) {
        return Some(v.iter().fold(0, |a, &b| a * 10 + (b - b'0') as i64));
    }
    std::str::from_utf8(v).ok()?.parse().ok()
}

/// A float as Rust's `parse::<f64>` reads it.
pub fn parse_float(v: &[u8]) -> Option<f64> {
    std::str::from_utf8(v).ok()?.parse().ok()
}

/// htsjdk writes no higher GQ.
pub const MAX_GQ: i64 = 99;

/// GQ as htsjdk reads it: rounded, and missing when it is -1.
pub fn parse_gq(text: &[u8]) -> Option<i64> {
    match parse_int(text) {
        Some(-1) => None,
        Some(gq) => Some(gq),
        None => Some((parse_float(text)? + 0.5).floor() as i64),
    }
}

/// Append an integer in decimal.
pub fn push_int(out: &mut Vec<u8>, v: i64) {
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    let mut u = v.unsigned_abs();
    loop {
        i -= 1;
        buf[i] = b'0' + (u % 10) as u8;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    if v < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buf[i..]);
}

/// Contig names shared by the readers of one run.
struct Contigs {
    names: Vec<String>,
    /// Their lengths, `None` where the reference has no sequence.
    lengths: Vec<Option<i64>>,
    by_name: HashMap<Vec<u8>, usize>,
}

impl Contigs {
    fn new(contigs: &[Contig], own: &HashSet<&[u8]>) -> Arc<Self> {
        let length = |c: &Contig| own.contains(c.name.as_bytes()).then_some(c.len);
        let lengths = contigs.iter().map(length).collect();
        let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
        let mut by_name = HashMap::with_capacity(names.len());
        for (i, n) in names.iter().enumerate() {
            by_name.entry(n.as_bytes().to_vec()).or_insert(i);
        }
        Arc::new(Self {
            names,
            lengths,
            by_name,
        })
    }
}

/// A file, line by line.
struct Lines {
    path: String,
    source: Source,
}

enum Source {
    Bgzf(Blocks<BufReader<File>>),
    Threaded(bgzf::io::MultithreadedReader<File>),
    Other(Box<dyn BufRead + Send>),
}

impl Lines {
    /// Reads one line, without its line end, into `buf`; false at the end of the file.
    fn read(&mut self, buf: &mut Vec<u8>) -> std::io::Result<bool> {
        buf.clear();
        self.line(|part| buf.extend_from_slice(part))?;
        let any = !buf.is_empty();
        if any && !buf.ends_with(b"\n") {
            let path = &self.path;
            eprintln!("warning: the last line of {path} has no line end. The file may be cut off");
        }
        while matches!(buf.last(), Some(b'\n' | b'\r')) {
            buf.pop();
        }
        Ok(any)
    }

    /// Pass one line, with its line end, to `take`, in as many parts as the
    /// file's blocks cut it into.
    fn line(&mut self, mut take: impl FnMut(&[u8])) -> std::io::Result<()> {
        loop {
            let part = self.fill_buf()?;
            let end = memchr::memchr(b'\n', part);
            let n = end.map_or(part.len(), |i| i + 1);
            take(&part[..n]);
            self.consume(n);
            if end.is_some() || n == 0 {
                return Ok(());
            }
        }
    }

    /// What is at hand of the file; empty at its end.
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        let bytes = match &mut self.source {
            Source::Bgzf(r) => r.fill_buf(),
            Source::Threaded(r) => r.fill_buf(),
            Source::Other(r) => r.fill_buf(),
        };
        bytes.map_err(|e| unreadable(&self.path, e))
    }

    fn consume(&mut self, n: usize) {
        match &mut self.source {
            Source::Bgzf(r) => r.consume(n),
            Source::Threaded(r) => r.consume(n),
            Source::Other(r) => r.consume(n),
        }
    }

    /// Whether it can be read from any place.
    fn seekable(&self) -> bool {
        !matches!(self.source, Source::Other(_))
    }

    fn seek(&mut self, to: bgzf::VirtualPosition) -> std::io::Result<()> {
        let done = match &mut self.source {
            Source::Bgzf(r) => r.seek(to),
            Source::Threaded(r) => r.seek_to_virtual_position(to).map(|_| ()),
            Source::Other(_) => unreachable!("only a BGZF file is indexed"),
        };
        done.map_err(|e| unreadable(&self.path, e))
    }

    fn position(&self) -> bgzf::VirtualPosition {
        match &self.source {
            Source::Bgzf(r) => r.position(),
            Source::Threaded(r) => r.virtual_position(),
            Source::Other(_) => unreachable!("only a BGZF file is indexed"),
        }
    }
}

/// An error in the middle of a file, with its name.
fn unreadable(path: &str, e: std::io::Error) -> std::io::Error {
    let text = format!("{path}: cannot be read ({e}). The file may be damaged");
    std::io::Error::new(e.kind(), text)
}

fn open_source(path: &Path, threads: usize) -> Result<Source, Error> {
    let mut f = named(path, File::open(path))?;
    if !path.to_string_lossy().to_ascii_lowercase().ends_with(".gz") {
        return Ok(Source::Other(Box::new(BufReader::with_capacity(
            1 << 16,
            f,
        ))));
    }
    // BGZF is gzip with a "BC" extra field in every member.
    let mut head = [0u8; 18];
    let n = named(path, f.by_ref().take(18).read(&mut head))?;
    named(path, f.seek(SeekFrom::Start(0)))?;
    let is_bgzf = n == 18 && head[..4] == [31, 139, 8, 4] && head[12..14] == *b"BC";
    if !is_bgzf {
        return Ok(Source::Other(Box::new(BufReader::with_capacity(
            1 << 16,
            flate2::read::MultiGzDecoder::new(f),
        ))));
    }
    Ok(match std::num::NonZero::new(threads.saturating_sub(1)) {
        Some(workers) => {
            Source::Threaded(bgzf::io::MultithreadedReader::with_worker_count(workers, f))
        }
        None => Source::Bgzf(Blocks::new(BufReader::with_capacity(1 << 16, f))),
    })
}

/// Where the records of each interval start in an indexed file.
struct Seeker {
    starts: Vec<Option<bgzf::VirtualPosition>>,
}

/// The file whose name is that of `path` with `end` after it.
fn beside(path: &Path, end: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(end);
    name.into()
}

type Index = Box<dyn BinningIndex + Send + Sync>;

/// The `.tbi` or `.csi` beside `path`. `None` when there is none to trust (absent, or older
/// than the file).
fn index_of(path: &Path) -> Option<Index> {
    let changed = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    [".tbi", ".csi"].iter().find_map(|ext| {
        let p = beside(path, ext);
        let t = changed(&p)?;
        if t < changed(path)? {
            eprintln!(
                "warning: {} is older than its data file; reading the whole file instead",
                p.display()
            );
            return None;
        }
        if *ext == ".tbi" {
            noodles::tabix::fs::read(&p)
                .ok()
                .map(|i| Box::new(i) as Index)
        } else {
            noodles::csi::fs::read(&p)
                .ok()
                .map(|i| Box::new(i) as Index)
        }
    })
}

/// Look up `intervals` in the index of a file.
fn seeker(index: &Index, contigs: &Contigs, intervals: &[(usize, i64, i64)]) -> Option<Seeker> {
    let names = index.header()?.reference_sequence_names();
    let mut starts = Vec::with_capacity(intervals.len());
    for &(tid, lo, hi) in intervals {
        let Some(id) = names.get_index_of(contigs.names[tid].as_bytes()) else {
            starts.push(None);
            continue;
        };
        let s = noodles::core::Position::try_from(lo as usize + 1).ok()?;
        let e = noodles::core::Position::try_from(hi.max(lo + 1) as usize).ok()?;
        let chunks = index.query(id, (s..=e).into()).ok()?;
        starts.push(chunks.first().map(|c| c.start()));
    }
    Some(Seeker { starts })
}

/// Sorted intervals with overlapping and adjacent ones joined, as GATK merges `-L`.
pub fn merge_intervals(intervals: &[(usize, i64, i64)]) -> Vec<(usize, i64, i64)> {
    let mut merged: Vec<(usize, i64, i64)> = Vec::new();
    for &(t, s, e) in intervals {
        match merged.last_mut() {
            Some(l) if l.0 == t && s <= l.2 => l.2 = l.2.max(e),
            _ => merged.push((t, s, e)),
        }
    }
    merged
}

/// What it takes to read a record from its line.
pub struct Parser {
    path: String,
    contigs: Arc<Contigs>,
    /// How many samples the file has.
    samples: usize,
}

pub struct GvcfReader {
    path: String,
    lines: Lines,
    pub meta: Vec<String>,
    pub samples: Vec<String>,
    parser: Arc<Parser>,
    buf: Vec<u8>,
    last: (usize, i64),
    /// Sorted, disjoint intervals to read, the one being read, and their places in the file.
    intervals: Option<Vec<(usize, i64, i64)>>,
    current: usize,
    seeker: Option<Seeker>,
    /// It has no index, and has to be read whole for the intervals.
    unindexed: bool,
    sites_only: bool,
    /// The FORMAT column of the last reference block, and its number in a merge.
    format: (Vec<u8>, u32),
    /// A buffer for the next record's line.
    spare: Vec<u8>,
}

impl Parser {
    fn bad(&self, line: &[u8], what: &str) -> Error {
        format!(
            "{}: {what} in line: {}",
            self.path,
            String::from_utf8_lossy(line)
        )
        .into()
    }

    /// Contig, 0-based start and the end of the POS column of a line. `last`
    /// is the contig of the line before.
    fn locus(&self, l: &[u8], last: usize) -> Result<(usize, i64, usize), Error> {
        let tab = l.iter().position(|&b| b == b'\t');
        let chrom = &l[..tab.unwrap_or(l.len())];
        // Neighbouring lines share their contig.
        let tid = match self.contigs.names.get(last) {
            Some(n) if n.as_bytes() == chrom => last,
            _ => *self
                .contigs
                .by_name
                .get(chrom)
                .ok_or_else(|| self.bad(l, "contig not in the header"))?,
        };
        let from = tab.ok_or_else(|| self.bad(l, "bad POS"))? + 1;
        let to = l[from..]
            .iter()
            .position(|&b| b == b'\t')
            .map_or(l.len(), |i| from + i);
        let pos = parse_int(&l[from..to]).ok_or_else(|| self.bad(l, "bad POS"))?;
        Ok((tid, pos - 1, to))
    }

    /// Parse a line whose first two columns end at `at`. `spare` is a buffer to
    /// keep it in.
    fn parse(
        &self,
        l: &[u8],
        (tid, pos, at): (usize, i64, usize),
        mut spare: Vec<u8>,
    ) -> Result<Rec, Error> {
        spare.clear();
        let mut from = at + 1;
        let mut column = || -> Option<Span> {
            if from > l.len() {
                return None;
            }
            let to = l[from..]
                .iter()
                .position(|&b| b == b'\t')
                .map_or(l.len(), |i| from + i);
            let s = (from as u32, to as u32);
            from = to + 1;
            Some(s)
        };
        let id = column().ok_or_else(|| self.bad(l, "missing ID"))?;
        let ref_allele = column().ok_or_else(|| self.bad(l, "missing REF"))?;
        let alt = column().ok_or_else(|| self.bad(l, "missing ALT"))?;
        column().ok_or_else(|| self.bad(l, "missing QUAL"))?;
        column().ok_or_else(|| self.bad(l, "missing FILTER"))?;
        let info = column().ok_or_else(|| self.bad(l, "missing INFO"))?;
        let end_of_line = l.len() as u32;
        let format = column().unwrap_or((end_of_line, end_of_line));
        let samples = if self.samples == 1 || from > l.len() {
            Vec::new()
        } else {
            let mut v = Vec::with_capacity(self.samples);
            v.push(from as u32);
            v.extend(
                l[from..]
                    .iter()
                    .enumerate()
                    .filter(|&(_, &b)| b == b'\t')
                    .map(|(i, _)| (from + i + 1) as u32),
            );
            v
        };
        let mut rec = Rec {
            tid,
            pos,
            end: 0,
            seq: 0,
            line: spare,
            id,
            ref_allele,
            alt,
            info,
            format,
            samples,
            block: &l[alt.0 as usize..alt.1 as usize] == NON_REF,
        };
        rec.line.extend_from_slice(l);
        rec.line[ref_allele.0 as usize..ref_allele.1 as usize].make_ascii_uppercase();
        if !rec.block {
            for a in rec.line[alt.0 as usize..alt.1 as usize].split_mut(|&b| b == b',') {
                if a.first() != Some(&b'<') {
                    a.make_ascii_uppercase();
                }
            }
        }
        if let Some(a) = rec.bad_allele() {
            let what = format!(
                "the allele {} is not made of the bases A, C, G, T and N",
                String::from_utf8_lossy(a)
            );
            return Err(self.bad(l, &what));
        }
        if rec.sample_count() != self.samples {
            return Err(self.bad(
                l,
                &format!(
                    "{} sample columns instead of {}",
                    rec.sample_count(),
                    self.samples
                ),
            ));
        }
        rec.end = match rec.info(b"END") {
            Some(e) => parse_int(e).ok_or_else(|| self.bad(l, "bad END"))? - 1,
            None => pos + rec.ref_allele().len().max(1) as i64 - 1,
        };
        if rec.end < pos {
            return Err(self.bad(l, "END before POS"));
        }
        match self.contigs.lengths[tid] {
            None => return Err(self.bad(l, "contig not in the reference")),
            Some(len) if pos < 0 || rec.end >= len => {
                return Err(self.bad(l, &format!("not within the {len} bases of the contig")));
            }
            Some(_) => {}
        }
        Ok(rec)
    }
}

impl GvcfReader {
    /// Open a file and read its header. `threads` above 1 decompresses on other threads.
    pub fn open(path: &Path, threads: usize) -> Result<Self, Error> {
        check_whole(path)?;
        let mut lines = Lines {
            path: path.display().to_string(),
            source: open_source(path, threads)?,
        };
        let mut meta = Vec::new();
        let mut buf = Vec::new();
        let mut line = 0;
        let samples: Vec<String> = loop {
            line += 1;
            if !lines.read(&mut buf)? {
                return Err(format!("{}: no #CHROM header line", path.display()).into());
            }
            let l = String::from_utf8_lossy(&buf);
            if l.starts_with("##") {
                meta.extend(super::header::as_read(&l));
            } else if l.starts_with("#CHROM") {
                break l.split('\t').skip(9).map(str::to_string).collect();
            } else {
                return Err(format!(
                    "{}: not a GVCF: line {line} is neither a ## line nor the #CHROM line. \
                     To give many GVCFs at once, write one path per line in a text file, \
                     such as gvcfs.list",
                    path.display()
                )
                .into());
            }
        };
        if samples.is_empty() {
            return Err(format!("{}: no samples", path.display()).into());
        }
        let mut seen = HashSet::new();
        if let Some(twice) = samples.iter().find(|s| !seen.insert(s.as_str())) {
            return Err(format!("{}: two columns of sample {twice}", path.display()).into());
        }
        Ok(Self {
            path: path.display().to_string(),
            lines,
            meta,
            samples,
            parser: Arc::new(Parser {
                path: path.display().to_string(),
                contigs: Contigs::new(&[], &HashSet::new()),
                samples: 0,
            }),
            format: (Vec::new(), 0),
            buf: Vec::new(),
            last: (0, -1),
            intervals: None,
            current: 0,
            seeker: None,
            unindexed: false,
            sites_only: false,
            spare: Vec::new(),
        })
    }

    /// Number the contigs of `readers` and `reference` as the headers of the
    /// inputs list them. Returns the `intervals` on these contigs, sorted.
    pub fn agree(
        readers: &mut [Self],
        reference: &mut Reference,
        intervals: Option<&[Interval]>,
    ) -> Result<Option<Vec<Interval>>, Error> {
        let mut lists = Vec::with_capacity(readers.len());
        for reader in readers.iter() {
            // As the reference has them for a file that does not say.
            let declared = super::header::contigs(&reader.meta).filter(|v| !v.is_empty());
            lists.push(declared.unwrap_or_else(|| reference.contigs.clone()));
        }
        // The longest list goes first, and the others add what it lacks.
        lists.sort_by_key(|v| std::cmp::Reverse(v.len()));
        let mut contigs: Vec<Contig> = Vec::new();
        let mut known: HashMap<String, i64> = HashMap::new();
        for contig in lists.into_iter().flatten() {
            match known.get(&contig.name) {
                None => {
                    known.insert(contig.name.clone(), contig.len);
                    contigs.push(contig);
                }
                Some(&len) if len == contig.len => {}
                Some(_) => {
                    let name = contig.name;
                    return Err(format!("contig {name} has different lengths in the inputs").into());
                }
            }
        }
        let input = Path::new(readers.first().map_or("", |r| &r.path));
        let given = intervals.unwrap_or_default();
        let found = reference.follow(contigs, input, given)?;
        let contigs = Contigs::new(&reference.contigs, &reference.own());
        for reader in readers {
            reader.parser = Arc::new(Parser {
                path: reader.path.clone(),
                contigs: contigs.clone(),
                samples: reader.samples.len(),
            });
        }
        Ok(intervals.map(|_| {
            let mut found: Vec<Interval> = found.into_iter().flatten().collect();
            found.sort_unstable();
            found
        }))
    }

    /// Return only records with an ALT that can be genotyped (not `*` or `<NON_REF>`).
    pub fn variant_sites_only(&mut self) {
        self.sites_only = true;
    }

    /// Return only records that overlap `intervals` (sorted; 0-based, half-open).
    pub fn restrict(&mut self, intervals: &[(usize, i64, i64)]) -> Result<(), Error> {
        let merged = merge_intervals(intervals);
        if self.lines.seekable() {
            let indexes = [".tbi", ".csi"].map(|end| beside(Path::new(&self.path), end));
            self.unindexed = !indexes.iter().any(|x| x.exists());
            let index = index_of(Path::new(&self.path));
            self.seeker = index.and_then(|x| seeker(&x, &self.parser.contigs, &merged));
        }
        self.intervals = Some(merged);
        self.current = 0;
        self.enter_interval()?;
        Ok(())
    }

    /// Say so when `-L` is slow for want of an index. GATK stops there.
    pub fn warn_unindexed(readers: &[Self]) {
        let mut without = readers.iter().filter(|r| r.unindexed).map(|r| &r.path);
        let Some(first) = without.next() else {
            return;
        };
        let more = match without.count() {
            0 => String::new(),
            n => format!(" (and {n} more)"),
        };
        eprintln!(
            "warning: {first}{more} has no index, so -L reads the whole file, which is slow. \
             To make one: gatkrs IndexFeatureFile -I FILE"
        );
    }

    /// Move to the first place in the file that can hold records of the
    /// current interval, skipping intervals without any.
    /// Returns whether it skipped anything.
    fn enter_interval(&mut self) -> Result<bool, Error> {
        let (Some(iv), Some(seeker)) = (&self.intervals, &self.seeker) else {
            return Ok(false);
        };
        while self.current < iv.len() {
            if let Some(to) = seeker.starts[self.current] {
                let ahead = to > self.lines.position();
                if ahead {
                    self.lines.seek(to)?;
                }
                return Ok(ahead);
            }
            self.current += 1;
        }
        Ok(true)
    }

    /// Take a used line buffer for the next record.
    pub fn recycle(&mut self, used: &mut Vec<Vec<u8>>) {
        if self.spare.capacity() == 0
            && let Some(b) = used.pop()
        {
            self.spare = b;
        }
    }

    /// Pass over the next line without a copy of it, if nothing about it is
    /// unusual and it has no ALT to genotype. Such a line can be long: it has
    /// a column for every sample.
    fn skip_non_variant(&mut self) -> Result<bool, Error> {
        let (tid, last) = self.last;
        let Some(name) = self.parser.contigs.names.get(tid) else {
            return Ok(false);
        };
        let l = self.lines.fill_buf()?;
        let start = l.strip_prefix(name.as_bytes());
        let Some((pos, rest)) = start.and_then(|l| digits(l.strip_prefix(b"\t")?)) else {
            return Ok(false);
        };
        let pos = pos - 1;
        // The columns from ID to INFO must be at hand.
        let Some(info_end) = memchr::memchr_iter(b'\t', rest).nth(6) else {
            return Ok(false);
        };
        if pos < last || memchr::memchr(b'\n', &rest[..info_end]).is_some() {
            return Ok(false);
        }
        if let Some(iv) = &self.intervals
            && iv
                .get(self.current)
                .is_none_or(|x| (x.0, x.2) <= (tid, pos))
        {
            return Ok(false);
        }
        if has_variant_alt(rest, pos) {
            return Ok(false);
        }
        self.last = (tid, pos);
        self.lines.line(|_| {})?;
        Ok(true)
    }

    fn unsorted(&self, (tid, pos): (usize, i64)) -> Error {
        format!(
            "{}: records are not sorted in reference order at {}:{}",
            self.path,
            self.parser.contigs.names[tid],
            pos + 1
        )
        .into()
    }

    /// Next record, or None at end of file. Checks coordinate order against reference order.
    pub fn next_rec(&mut self) -> Result<Option<Rec>, Error> {
        loop {
            if let Some(iv) = &self.intervals
                && self.current >= iv.len()
            {
                return Ok(None);
            }
            if self.sites_only && self.skip_non_variant()? {
                continue;
            }
            if !self.lines.read(&mut self.buf)? {
                return Ok(None);
            }
            if self.buf.is_empty() {
                continue;
            }
            let (tid, pos, at) = self.parser.locus(&self.buf, self.last.0)?;
            if (tid, pos) < self.last {
                return Err(self.unsorted((tid, pos)));
            }
            self.last = (tid, pos);
            if let Some(iv) = &self.intervals {
                // Records are sorted by start: leave the intervals that end before this one.
                let mut k = self.current;
                while k < iv.len() && (iv[k].0, iv[k].2) <= (tid, pos) {
                    k += 1;
                }
                if k > self.current {
                    self.current = k;
                    if self.enter_interval()? {
                        // This record lies before everything the next interval holds.
                        continue;
                    }
                }
            }
            if self.sites_only && !has_variant_alt(&self.buf[at..], pos) {
                continue;
            }
            let spare = std::mem::take(&mut self.spare);
            let r = self.parser.parse(&self.buf, (tid, pos, at), spare)?;
            if let Some(iv) = &self.intervals
                && iv
                    .get(self.current)
                    .is_none_or(|&(t, lo, _)| (r.tid, r.end) < (t, lo))
            {
                continue;
            }
            return Ok(Some(r));
        }
    }

    /// Next record of a merge. A plain reference block of a single-sample
    /// GVCF is read where it lies, without a copy of its line.
    pub fn next_in_merge(&mut self, names: &Mutex<Names>) -> Result<Option<Record>, Error> {
        if self.samples.len() == 1 && !self.sites_only {
            while let Some((block, len)) = self.plain_block()? {
                let (tid, pos, end) = (block.tid(), block.pos(), block.end());
                if let Some(iv) = &self.intervals {
                    match iv.get(self.current) {
                        Some(x) if (x.0, x.2) > (tid, pos) => {
                            if (tid, end) < (x.0, x.1) {
                                self.lines.consume(len);
                                self.last = (tid, pos);
                                continue;
                            }
                        }
                        _ => break,
                    }
                }
                self.lines.consume(len);
                self.last = (tid, pos);
                return Ok(Some(block));
            }
        }
        let Some(rec) = self.next_rec()? else {
            return Ok(None);
        };
        let format = names.lock().unwrap().number(rec.format());
        if rec.is_block() && self.format.0 != rec.format() {
            self.format = (rec.format().to_vec(), format);
        }
        Ok(Some(Record::Full(Arc::new(rec), format)))
    }

    /// The next line, if it is all in the buffer and a reference block with
    /// nothing unusual about it, and how many bytes it takes. Anything else is
    /// left to [`Self::next_rec`].
    fn plain_block(&mut self) -> Result<Option<(Record, usize)>, Error> {
        let l = self.lines.fill_buf()?;
        Ok(plain_block(
            l,
            &self.parser.contigs,
            self.last,
            &self.format,
        ))
    }
}

/// Whether a record has an ALT to genotype. `line` follows its POS column. A
/// line with an error that [`GvcfReader::parse`] reports counts too.
fn has_variant_alt(line: &[u8], pos: i64) -> bool {
    let mut columns = line.split(|&b| b == b'\t').skip(3);
    let Some(alt) = columns.next() else {
        return true;
    };
    if alt != b"." && alt.split(|&b| b == b',').any(|a| a != b"*" && a != NON_REF) {
        return true;
    }
    let end = columns.nth(2).and_then(|info| info.strip_prefix(b"END="));
    end.and_then(parse_int).is_some_and(|e| e <= pos)
}

/// See [`GvcfReader::plain_block`]. `last` is where the line before it starts,
/// and `format` its FORMAT column.
fn plain_block(
    line: &[u8],
    contigs: &Contigs,
    last: (usize, i64),
    format: &(Vec<u8>, u32),
) -> Option<(Record, usize)> {
    let tid = last.0;
    let l = line.strip_prefix(contigs.names.get(tid)?.as_bytes())?;
    let (pos, l) = digits(l.strip_prefix(b"\t")?)?;
    let l = l.strip_prefix(b"\t.\t")?;
    let (base, l) = l.split_first()?;
    if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N') {
        return None;
    }
    let l = l.strip_prefix(b"\t<NON_REF>\t.\t.\t")?;
    let (end, l) = match l.strip_prefix(b"END=") {
        Some(l) => digits(l)?,
        None => (pos, l.strip_prefix(b".")?),
    };
    let l = l.strip_prefix(b"\t")?.strip_prefix(format.0.as_slice())?;
    let l = l.strip_prefix(b"\t")?;
    let len = l.iter().take(SHORT + 1).position(|&b| b < b' ')?;
    let known = contigs.lengths[tid].is_some_and(|n| end <= n);
    if l[len] != b'\n' || format.0.is_empty() || !known || pos < 1 || pos <= last.1 || end < pos {
        return None;
    }
    let mut text = [0; SHORT];
    text[..len].copy_from_slice(&l[..len]);
    let block = Record::Block {
        pos: pos - 1,
        end: end - 1,
        seq: 0,
        tid: tid as u32,
        format: format.1,
        len: len as u8,
        text,
    };
    Some((block, line.len() - l.len() + len + 1))
}

/// The number that `l` starts with, and the rest.
fn digits(l: &[u8]) -> Option<(i64, &[u8])> {
    let n = l.iter().take(19).position(|b| !b.is_ascii_digit())?;
    (n > 0).then(|| {
        let number = l[..n].iter().fold(0, |a, &b| a * 10 + (b - b'0') as i64);
        (number, &l[n..])
    })
}

/// Reference bases with a small sliding cache (for block REF bases).
pub struct RefCache {
    tid: usize,
    start: i64,
    bases: Vec<u8>,
}

impl Default for RefCache {
    fn default() -> Self {
        Self {
            tid: usize::MAX,
            start: 0,
            bases: Vec::new(),
        }
    }
}

impl RefCache {
    pub fn base(&mut self, reference: &mut Reference, tid: usize, pos: i64) -> Result<u8, Error> {
        if tid != self.tid || pos < self.start || pos >= self.start + self.bases.len() as i64 {
            const W: i64 = 1 << 16;
            self.tid = tid;
            self.start = pos;
            self.bases = reference.fetch(tid, pos, pos + W)?;
            if self.bases.is_empty() {
                return Err(format!(
                    "position {}:{} is outside the reference",
                    reference.contigs[tid].name,
                    pos + 1
                )
                .into());
            }
        }
        Ok(self.bases[(pos - self.start) as usize])
    }
}

/// Number of alleles in a GT string (ploidy), e.g. "0/1" -> 2, "./././." -> 4.
pub fn gt_ploidy(gt: &[u8]) -> usize {
    1 + gt.iter().filter(|&&b| b == b'/' || b == b'|').count()
}

/// GATK VCF median: the element at index n/2 of the sorted values.
pub fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    Some(v[v.len() / 2])
}
