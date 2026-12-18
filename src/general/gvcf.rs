//! Streaming reader for (multi-sample) GVCF/VCF text, plain or bgzipped.
//!
//! Records are parsed into a small owned structure that keeps INFO and
//! FORMAT values as strings; callers interpret only the keys they need.

use super::io::{Error, Reference};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

pub const NON_REF: &[u8] = b"<NON_REF>";

#[derive(Clone, Debug)]
pub struct Rec {
    /// Reference (FASTA) contig index.
    pub tid: usize,
    /// 0-based start.
    pub pos: i64,
    /// 0-based inclusive end (END for blocks, else pos + len(REF) - 1).
    pub end: i64,
    pub id: String,
    pub ref_allele: Vec<u8>,
    /// ALT alleles in file order (may include `<NON_REF>` and `*`).
    pub alts: Vec<Vec<u8>>,
    pub qual: String,
    pub filter: String,
    /// INFO in file order; flags have `None`.
    pub info: Vec<(String, Option<String>)>,
    pub format: Vec<String>,
    /// One value list per sample, aligned with `format` (may be shorter).
    pub samples: Vec<Vec<String>>,
    /// Order in which a multi-input merge handed this record out (0 when unused).
    pub seq: u64,
}

impl Rec {
    /// Reference block: only `<NON_REF>` as ALT.
    pub fn is_block(&self) -> bool {
        self.alts.len() == 1 && self.alts[0] == NON_REF
    }
    pub fn info(&self, key: &str) -> Option<&str> {
        self.info
            .iter()
            .find(|(k, _)| k == key)
            .and_then(|(_, v)| v.as_deref())
    }
    pub fn fmt_index(&self, key: &str) -> Option<usize> {
        self.format.iter().position(|k| k == key)
    }
    /// FORMAT value of `key` for sample `s` (`None` if absent or ".").
    pub fn fmt(&self, s: usize, key: &str) -> Option<&str> {
        let i = self.fmt_index(key)?;
        let v = self.samples.get(s)?.get(i)?;
        if v == "." { None } else { Some(v.as_str()) }
    }
    pub fn non_ref_index(&self) -> Option<usize> {
        self.alts.iter().position(|a| a == NON_REF).map(|i| i + 1)
    }
    /// All alleles, REF first.
    pub fn alleles(&self) -> Vec<Vec<u8>> {
        let mut v = vec![self.ref_allele.clone()];
        v.extend(self.alts.iter().cloned());
        v
    }
}

pub struct GvcfReader {
    path: String,
    lines: Box<dyn BufRead + Send>,
    pub meta: Vec<String>,
    pub samples: Vec<String>,
    /// Map from the file's contig names to reference tids, by name.
    reference_names: Vec<String>,
    peeked: Option<Rec>,
    buf: String,
    last: (usize, i64),
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead + Send>, Error> {
    let f = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let gz = path.to_string_lossy().to_ascii_lowercase().ends_with(".gz");
    Ok(if gz {
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::read::MultiGzDecoder::new(f),
        ))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

impl GvcfReader {
    pub fn open(path: &Path, reference: &Reference) -> Result<Self, Error> {
        let mut lines = open_text(path)?;
        let mut meta = Vec::new();
        let mut buf = String::new();
        let samples = loop {
            buf.clear();
            if lines.read_line(&mut buf)? == 0 {
                return Err(format!("{}: no #CHROM header line", path.display()).into());
            }
            let l = buf.trim_end_matches(['\n', '\r']);
            if let Some(m) = l.strip_prefix("##") {
                meta.push(format!("##{m}"));
            } else if l.starts_with("#CHROM") {
                break l
                    .split('\t')
                    .skip(9)
                    .map(str::to_string)
                    .collect::<Vec<_>>();
            } else {
                return Err(format!("{}: malformed header line", path.display()).into());
            }
        };
        Ok(Self {
            path: path.display().to_string(),
            lines,
            meta,
            samples,
            reference_names: reference.contigs.iter().map(|c| c.name.clone()).collect(),
            peeked: None,
            buf,
            last: (0, -1),
        })
    }

    fn parse(&self, l: &str) -> Result<Rec, Error> {
        let bad = |what: &str| -> Error { format!("{}: {what} in line: {l}", self.path).into() };
        let mut it = l.split('\t');
        let chrom = it.next().ok_or_else(|| bad("missing CHROM"))?;
        let tid = self
            .reference_names
            .iter()
            .position(|n| n == chrom)
            .ok_or_else(|| bad("contig not in reference"))?;
        let pos: i64 = it
            .next()
            .and_then(|p| p.parse().ok())
            .ok_or_else(|| bad("bad POS"))?;
        let id = it.next().ok_or_else(|| bad("missing ID"))?.to_string();
        let ref_allele = it
            .next()
            .ok_or_else(|| bad("missing REF"))?
            .as_bytes()
            .to_ascii_uppercase();
        let alt = it.next().ok_or_else(|| bad("missing ALT"))?;
        let alts: Vec<Vec<u8>> = if alt == "." {
            Vec::new()
        } else {
            alt.split(',').map(|a| a.as_bytes().to_vec()).collect()
        };
        let qual = it.next().ok_or_else(|| bad("missing QUAL"))?.to_string();
        let filter = it.next().ok_or_else(|| bad("missing FILTER"))?.to_string();
        let info_s = it.next().ok_or_else(|| bad("missing INFO"))?;
        let info: Vec<(String, Option<String>)> = if info_s == "." {
            Vec::new()
        } else {
            info_s
                .split(';')
                .map(|kv| match kv.split_once('=') {
                    Some((k, v)) => (k.to_string(), Some(v.to_string())),
                    None => (kv.to_string(), None),
                })
                .collect()
        };
        let format: Vec<String> = match it.next() {
            Some(f) => f.split(':').map(str::to_string).collect(),
            None => Vec::new(),
        };
        let samples: Vec<Vec<String>> = it
            .map(|s| s.split(':').map(str::to_string).collect())
            .collect();
        let p0 = pos - 1;
        let end = match info
            .iter()
            .find(|(k, _)| k == "END")
            .and_then(|(_, v)| v.as_deref())
        {
            Some(e) => e.parse::<i64>().map_err(|_| bad("bad END"))? - 1,
            None => p0 + ref_allele.len().max(1) as i64 - 1,
        };
        Ok(Rec {
            tid,
            pos: p0,
            end,
            id,
            ref_allele,
            alts,
            qual,
            filter,
            info,
            format,
            samples,
            seq: 0,
        })
    }

    /// Next record, or None at end of file. Checks coordinate order against reference order.
    pub fn next_rec(&mut self) -> Result<Option<Rec>, Error> {
        if let Some(r) = self.peeked.take() {
            return Ok(Some(r));
        }
        loop {
            self.buf.clear();
            if self.lines.read_line(&mut self.buf)? == 0 {
                return Ok(None);
            }
            let l = self.buf.trim_end_matches(['\n', '\r']);
            if l.is_empty() {
                continue;
            }
            let r = self.parse(l)?;
            if (r.tid, r.pos) < self.last {
                return Err(format!(
                    "{}: records are not sorted in reference order at {}:{}",
                    self.path,
                    self.reference_names[r.tid],
                    r.pos + 1
                )
                .into());
            }
            self.last = (r.tid, r.pos);
            return Ok(Some(r));
        }
    }

    pub fn peek(&mut self) -> Result<Option<&Rec>, Error> {
        if self.peeked.is_none() {
            self.peeked = self.next_rec()?;
        }
        Ok(self.peeked.as_ref())
    }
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
            const W: i64 = 1 << 20;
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
pub fn gt_ploidy(gt: &str) -> usize {
    gt.split(['/', '|']).count()
}

/// GATK VCF median: the element at index n/2 of the sorted values.
pub fn median(mut v: Vec<f64>) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    Some(v[v.len() / 2])
}
