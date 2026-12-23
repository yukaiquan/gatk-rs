//! General CombineGVCFs: merge per-sample (or already combined) GVCFs into one
//! multi-sample GVCF, following GATK 4.7's ReferenceConfidenceVariantContextMerger.
//!
//! - Records are emitted at every position where any input record starts or
//!   the position after any input record ends, so reference blocks are split
//!   at the union of all inputs' boundaries.
//! - Every position covered by a variant record (including positions inside
//!   a deletion that started earlier) gets its own merged record; a spanning
//!   variant's ALT alleles become `*`.
//! - Alleles are merged against the longest REF; PL and AD are remapped, with
//!   alleles absent from a sample mapped to its `<NON_REF>`.
//! - INFO DP sums the variant records' DP and the reference blocks' MIN_DP;
//!   RAW_MQandDP is summed; other numeric annotations take the median.
//! - Genotypes are written as no-calls; QUAL is missing.

use super::caller::format_vcf_double;
use super::genotype::{genotype_index, genotypes};
use super::gvcf::{GvcfReader, NON_REF, Rec, RefCache, gt_ploidy, median};
use super::io::{Error, Reference};
use super::vcfout::VcfWriter;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

pub struct CombineConfig {
    pub reference: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub intervals: Option<Vec<(usize, i64, i64)>>,
}

const DROP_INFO: &[&str] = &[
    "DP",
    "END",
    "MLEAC",
    "MLEAF",
    "AC",
    "AF",
    "AN",
    "RAW_MQandDP",
];

struct Column {
    input: usize,
    col: usize,
    name: String,
}

pub fn run(cfg: &CombineConfig, command: &str) -> Result<(), Error> {
    let mut reference = Reference::open(&cfg.reference)?;
    let mut readers: Vec<GvcfReader> = Vec::new();
    for p in &cfg.inputs {
        readers.push(GvcfReader::open(p, &reference)?);
    }
    let mut columns: Vec<Column> = Vec::new();
    for (i, r) in readers.iter().enumerate() {
        for (c, n) in r.samples.iter().enumerate() {
            columns.push(Column {
                input: i,
                col: c,
                name: n.clone(),
            });
        }
    }
    columns.sort_by(|a, b| a.name.cmp(&b.name));
    for w in columns.windows(2) {
        if w[0].name == w[1].name {
            return Err(format!("sample {} appears in more than one input", w[0].name).into());
        }
    }
    let contigs: Vec<(String, i64)> = reference
        .contigs
        .iter()
        .map(|c| (c.name.clone(), c.len))
        .collect();
    let header = build_header(&readers, &contigs, &columns, command);
    let mut out = VcfWriter::create(&cfg.output, &header, &contigs)?;
    let queue = MergeQueue::new(&mut readers)?;
    let mut st = State {
        readers,
        queue,
        active: Vec::new(),
        columns,
        refc: RefCache::default(),
    };
    st.active = vec![Vec::new(); st.readers.len()];
    for (tid, (name, len)) in contigs.iter().enumerate() {
        let spans: Vec<(i64, i64)> = match &cfg.intervals {
            None => vec![(0, *len)],
            Some(v) => v
                .iter()
                .filter(|x| x.0 == tid)
                .map(|x| (x.1, x.2))
                .collect(),
        };
        st.combine_contig(&mut reference, &mut out, tid, name, &spans)?;
    }
    out.finish()
}

struct State {
    readers: Vec<GvcfReader>,
    queue: MergeQueue,
    active: Vec<Vec<Rec>>,
    columns: Vec<Column>,
    refc: RefCache,
}

/// Hands out records from all inputs in coordinate order, breaking ties the
/// way GATK's merging iterator does (a binary heap keyed on contig and start
/// only, like `java.util.PriorityQueue`). The order of records that start at
/// the same position decides the merged ALT allele order, so it is copied
/// exactly rather than tie-broken by input.
struct MergeQueue {
    heap: Vec<usize>,
    keys: Vec<(usize, i64)>,
    seq: u64,
}

impl MergeQueue {
    fn new(readers: &mut [GvcfReader]) -> Result<Self, Error> {
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 0); readers.len()],
            seq: 0,
        };
        for (i, r) in readers.iter_mut().enumerate() {
            if let Some(x) = r.peek()? {
                q.keys[i] = (x.tid, x.pos);
                q.offer(i);
            }
        }
        Ok(q)
    }

    fn less(&self, a: usize, b: usize) -> bool {
        self.keys[a] < self.keys[b]
    }

    fn offer(&mut self, i: usize) {
        let mut k = self.heap.len();
        self.heap.push(i);
        while k > 0 {
            let parent = (k - 1) >> 1;
            let e = self.heap[parent];
            if !self.less(i, e) {
                break;
            }
            self.heap[k] = e;
            k = parent;
        }
        self.heap[k] = i;
    }

    fn poll(&mut self) -> Option<usize> {
        if self.heap.is_empty() {
            return None;
        }
        let result = self.heap[0];
        let x = self.heap.pop().unwrap();
        let n = self.heap.len();
        if n > 0 {
            let mut k = 0;
            let half = n >> 1;
            while k < half {
                let mut child = 2 * k + 1;
                let right = child + 1;
                if right < n && self.less(self.heap[right], self.heap[child]) {
                    child = right;
                }
                if !self.less(self.heap[child], x) {
                    break;
                }
                self.heap[k] = self.heap[child];
                k = child;
            }
            self.heap[k] = x;
        }
        Some(result)
    }

    fn head(&self) -> Option<(usize, i64)> {
        self.heap.first().map(|&i| self.keys[i])
    }

    /// Next record and the input it came from.
    fn pop(&mut self, readers: &mut [GvcfReader]) -> Result<Option<(usize, Rec)>, Error> {
        let Some(i) = self.poll() else {
            return Ok(None);
        };
        let mut rec = readers[i].next_rec()?.expect("queued reader has a record");
        rec.seq = self.seq;
        self.seq += 1;
        if let Some(x) = readers[i].peek()? {
            self.keys[i] = (x.tid, x.pos);
            self.offer(i);
        }
        Ok(Some((i, rec)))
    }
}

impl State {
    /// Smallest start of a not-yet-loaded record on `tid`, skipping records on earlier contigs.
    fn next_start(&mut self, tid: usize) -> Result<Option<i64>, Error> {
        while let Some((t, pos)) = self.queue.head() {
            if t < tid {
                self.queue.pop(&mut self.readers)?;
                continue;
            }
            return Ok((t == tid).then_some(pos));
        }
        Ok(None)
    }

    fn load(&mut self, tid: usize, p: i64) -> Result<(), Error> {
        for a in &mut self.active {
            a.retain(|x| x.tid == tid && x.end >= p);
        }
        while let Some(k) = self.queue.head() {
            if k > (tid, p) {
                break;
            }
            let (i, x) = self.queue.pop(&mut self.readers)?.unwrap();
            if x.tid == tid && x.end >= p {
                // GATK endPreviousStates: once a record of the same sample
                // starts, the sample's earlier records leave the merge, even
                // if they extend past this position.
                if x.pos == p {
                    self.active[i].retain(|r| r.pos == p);
                }
                self.active[i].push(x);
            }
        }
        Ok(())
    }

    fn combine_contig(
        &mut self,
        reference: &mut Reference,
        out: &mut VcfWriter,
        tid: usize,
        chrom: &str,
        spans: &[(i64, i64)],
    ) -> Result<(), Error> {
        for &(lo, hi) in spans {
            let mut p = match self.next_start(tid)? {
                Some(n) => n.max(lo),
                None => lo,
            };
            loop {
                if p >= hi {
                    break;
                }
                self.load(tid, p)?;
                if self.active.iter().all(Vec::is_empty) {
                    match self.next_start(tid)? {
                        Some(n) if n > p => {
                            p = n;
                            continue;
                        }
                        _ => break,
                    }
                }
                let any_var = self.active.iter().flatten().any(|r| !r.is_block());
                if any_var {
                    let line = self.variant_line(reference, tid, chrom, p)?;
                    if let Some((line, len)) = line {
                        out.record(tid, p, p + len, &line)?;
                    }
                    p += 1;
                    continue;
                }
                // Reference blocks only: extend to the next boundary.
                let mut nb = hi;
                for a in &self.active {
                    for r in a {
                        nb = nb.min(r.end + 1);
                    }
                }
                if let Some(n) = self.next_start(tid)?
                    && n > p
                {
                    nb = nb.min(n);
                }
                let line = self.block_line(reference, tid, chrom, p, nb - 1)?;
                out.record(tid, p, nb, &line)?;
                p = nb;
            }
        }
        Ok(())
    }

    fn block_line(
        &mut self,
        reference: &mut Reference,
        tid: usize,
        chrom: &str,
        s: i64,
        e: i64,
    ) -> Result<String, Error> {
        let base = self.refc.base(reference, tid, s)? as char;
        let mut keys: BTreeSet<String> = BTreeSet::new();
        for r in self.active.iter().flatten() {
            keys.extend(r.format.iter().filter(|k| *k != "GT").cloned());
        }
        let keys: Vec<String> = keys.into_iter().collect();
        let mut line = format!(
            "{chrom}\t{}\t.\t{base}\t<NON_REF>\t.\t.\t{}\tGT",
            s + 1,
            if e > s {
                format!("END={}", e + 1)
            } else {
                ".".into()
            }
        );
        for k in &keys {
            line.push(':');
            line.push_str(k);
        }
        for c in &self.columns {
            let rec = self.active[c.input].first();
            let mut vals: Vec<String> = Vec::with_capacity(keys.len() + 1);
            match rec {
                Some(r) => {
                    vals.push(no_call(
                        r.fmt(c.col, "GT").map(gt_ploidy).unwrap_or(2),
                        is_phased(r.fmt(c.col, "GT")),
                    ));
                    for k in &keys {
                        vals.push(r.fmt(c.col, k).unwrap_or(".").to_string());
                    }
                }
                None => vals.push(no_call(2, false)),
            }
            push_sample(&mut line, vals);
        }
        line.push('\n');
        Ok(line)
    }

    /// Merged record at `p`. Returns the line and the length of its REF.
    fn variant_line(
        &mut self,
        reference: &mut Reference,
        tid: usize,
        chrom: &str,
        p: i64,
    ) -> Result<Option<(String, i64)>, Error> {
        // One record per input: a variant starting here, else a spanning variant, else a block.
        let chosen: Vec<Option<(Rec, Kind)>> = self
            .active
            .iter()
            .map(|a| {
                a.iter()
                    .find(|r| !r.is_block() && r.pos == p)
                    .map(|r| (r.clone(), Kind::Start))
                    .or_else(|| {
                        a.iter()
                            .find(|r| !r.is_block())
                            .map(|r| (r.clone(), Kind::Span))
                    })
                    .or_else(|| a.first().map(|r| (r.clone(), Kind::Block)))
            })
            .collect();
        let longest = chosen
            .iter()
            .flatten()
            .filter(|(_, k)| *k == Kind::Start)
            .map(|(r, _)| r.ref_allele.clone())
            .max_by_key(Vec::len);
        let ref_allele = match longest {
            Some(r) => r,
            None => vec![self.refc.base(reference, tid, p)?],
        };
        // Remapped alleles of each chosen record.
        let remapped: Vec<Option<Vec<Vec<u8>>>> = chosen
            .iter()
            .map(|c| {
                c.as_ref().map(|(r, k)| {
                    let mut v = vec![ref_allele.clone()];
                    for a in &r.alts {
                        let symbolic = a.first() == Some(&b'<') || a.as_slice() == b"*";
                        v.push(match k {
                            _ if symbolic => a.clone(),
                            Kind::Span => b"*".to_vec(),
                            _ => {
                                let mut x = a.clone();
                                if r.ref_allele.len() < ref_allele.len() {
                                    x.extend_from_slice(&ref_allele[r.ref_allele.len()..]);
                                }
                                x
                            }
                        });
                    }
                    v
                })
            })
            .collect();
        // Merged ALT order: first appearance, walking the records from the most
        // recently handed out to the oldest (GATK collects the overlapping
        // records back to front); <NON_REF> last.
        let mut order: Vec<usize> = (0..chosen.len()).filter(|&i| chosen[i].is_some()).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(chosen[i].as_ref().map(|(r, _)| r.seq)));
        let mut alts: Vec<Vec<u8>> = Vec::new();
        for i in order {
            if let Some(v) = &remapped[i] {
                for a in &v[1..] {
                    if a.as_slice() != NON_REF && !alts.contains(a) {
                        alts.push(a.clone());
                    }
                }
            }
        }
        alts.push(NON_REF.to_vec());
        let n_alleles = alts.len() + 1;

        // INFO.
        let mut dp: i64 = 0;
        let mut have_dp = false;
        let mut raw_mq: Option<Vec<f64>> = None;
        let mut numeric: Vec<(String, Vec<f64>)> = Vec::new();
        let mut other: Vec<(String, Option<String>)> = Vec::new();
        let mut id = String::from(".");
        for (i, c) in chosen.iter().enumerate() {
            let Some((r, k)) = c else { continue };
            match k {
                Kind::Block => {
                    for s in self.columns.iter().filter(|c| c.input == i) {
                        if let Some(v) = r
                            .fmt(s.col, "MIN_DP")
                            .or_else(|| r.fmt(s.col, "DP"))
                            .and_then(|v| v.parse::<i64>().ok())
                        {
                            dp += v;
                            have_dp = true;
                        }
                    }
                }
                Kind::Span | Kind::Start => {
                    if let Some(v) = r.info("DP").and_then(|v| v.parse::<i64>().ok()) {
                        dp += v;
                        have_dp = true;
                    }
                }
            }
            if *k != Kind::Start {
                continue;
            }
            if id == "." && r.id != "." {
                id = r.id.clone();
            }
            for (key, val) in &r.info {
                if key == "RAW_MQandDP" {
                    if let Some(v) = val {
                        let xs: Vec<f64> = v.split(',').filter_map(|x| x.parse().ok()).collect();
                        match &mut raw_mq {
                            Some(acc) if acc.len() == xs.len() => {
                                for (a, x) in acc.iter_mut().zip(xs) {
                                    *a += x;
                                }
                            }
                            None => raw_mq = Some(xs),
                            _ => {}
                        }
                    }
                    continue;
                }
                if DROP_INFO.contains(&key.as_str()) {
                    continue;
                }
                match val.as_deref().map(str::parse::<f64>) {
                    Some(Ok(x)) => match numeric.iter_mut().find(|(k, _)| k == key) {
                        Some((_, v)) => v.push(x),
                        None => numeric.push((key.clone(), vec![x])),
                    },
                    _ => {
                        if !other.iter().any(|(k, _)| k == key) {
                            other.push((key.clone(), val.clone()));
                        }
                    }
                }
            }
        }
        let mut info: Vec<(String, String)> = Vec::new();
        if have_dp {
            info.push(("DP".into(), format!("DP={dp}")));
        }
        if let Some(v) = raw_mq {
            let s: Vec<String> = v.iter().map(|x| fmt_num(*x)).collect();
            info.push(("RAW_MQandDP".into(), format!("RAW_MQandDP={}", s.join(","))));
        }
        for (k, v) in numeric {
            if let Some(m) = median(v) {
                info.push((k.clone(), format!("{k}={}", format_vcf_double(m))));
            }
        }
        for (k, v) in other {
            let s = match v {
                Some(v) => format!("{k}={v}"),
                None => k.clone(),
            };
            info.push((k, s));
        }
        info.sort_by(|a, b| a.0.cmp(&b.0));
        let info_s = if info.is_empty() {
            ".".to_string()
        } else {
            info.into_iter().map(|x| x.1).collect::<Vec<_>>().join(";")
        };

        // FORMAT keys.
        let mut keys: BTreeSet<String> = BTreeSet::new();
        for (r, _) in chosen.iter().flatten() {
            keys.extend(r.format.iter().filter(|k| *k != "GT").cloned());
        }
        let keys: Vec<String> = keys.into_iter().collect();
        let alt_s: Vec<String> = alts
            .iter()
            .map(|a| String::from_utf8_lossy(a).into_owned())
            .collect();
        let mut line = format!(
            "{chrom}\t{}\t{id}\t{}\t{}\t.\t.\t{info_s}\tGT",
            p + 1,
            String::from_utf8_lossy(&ref_allele),
            alt_s.join(",")
        );
        for k in &keys {
            line.push(':');
            line.push_str(k);
        }
        let mut merged = vec![ref_allele.clone()];
        merged.extend(alts.iter().cloned());
        for c in &self.columns {
            let Some((r, _)) = &chosen[c.input] else {
                push_sample(&mut line, vec![no_call(2, false)]);
                continue;
            };
            let rem = remapped[c.input].as_ref().unwrap();
            let nr = r.non_ref_index().unwrap_or(0);
            let pl_old: Option<Vec<i64>> = r
                .fmt(c.col, "PL")
                .map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect());
            let ploidy = r
                .fmt(c.col, "GT")
                .map(gt_ploidy)
                .or_else(|| {
                    pl_old
                        .as_ref()
                        .and_then(|pl| ploidy_from_pl(pl.len(), rem.len()))
                })
                .unwrap_or(2);
            let map = relevant_alleles(&merged, rem, nr, pl_old.as_deref(), ploidy);
            let mut vals = vec![no_call(ploidy, is_phased(r.fmt(c.col, "GT")))];
            for k in &keys {
                let v = match k.as_str() {
                    "PL" => pl_old
                        .as_ref()
                        .and_then(|pl| remap_pl(pl, &map, ploidy, n_alleles)),
                    "AD" => r.fmt(c.col, "AD").and_then(|v| {
                        let ad: Vec<&str> = v.split(',').collect();
                        let out: Option<Vec<&str>> =
                            map.iter().map(|&j| ad.get(j).copied()).collect();
                        out.map(|o| o.join(","))
                    }),
                    _ => r.fmt(c.col, k).map(str::to_string),
                };
                vals.push(v.unwrap_or_else(|| ".".into()));
            }
            push_sample(&mut line, vals);
        }
        line.push('\n');
        Ok(Some((line, ref_allele.len() as i64)))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Start,
    Span,
    Block,
}

/// GATK `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF`: the
/// source allele behind each merged allele, `<NON_REF>` when there is none.
/// When the sample's remapped alleles hold more than one `*` (a deletion
/// turned into `*` beside an existing `*`), the merged `*` takes the one
/// whose hom-alt PL is lowest (`indexOfBestDel`, first on ties).
fn relevant_alleles(
    merged: &[Vec<u8>],
    rem: &[Vec<u8>],
    nr: usize,
    pl: Option<&[i64]>,
    ploidy: usize,
) -> Vec<usize> {
    let spans = rem.iter().filter(|x| x.as_slice() == b"*").count();
    merged
        .iter()
        .enumerate()
        .map(|(i, a)| {
            if i == 0 {
                return 0;
            }
            if a.as_slice() == b"*"
                && spans > 1
                && let Some(pl) = pl
            {
                let mut best: Option<(usize, i64)> = None;
                for (j, x) in rem.iter().enumerate() {
                    if x.as_slice() != b"*" {
                        continue;
                    }
                    let hom = super::genotype::genotype_count(ploidy, j + 1) - 1;
                    let v = pl.get(hom).copied().unwrap_or(i64::MAX);
                    if best.is_none_or(|(_, b)| v < b) {
                        best = Some((j, v));
                    }
                }
                return best.map_or(nr, |(j, _)| j);
            }
            rem.iter().position(|x| x == a).unwrap_or(nr)
        })
        .collect()
}

/// No-call genotype; phased (`.|.`) when the input genotype was phased.
fn no_call(ploidy: usize, phased: bool) -> String {
    vec!["."; ploidy.max(1)].join(if phased { "|" } else { "/" })
}

fn is_phased(gt: Option<&str>) -> bool {
    gt.is_some_and(|g| g.contains('|'))
}

/// Append one sample column, dropping trailing missing fields (GT always kept).
fn push_sample(line: &mut String, mut vals: Vec<String>) {
    while vals.len() > 1 && vals.last().is_some_and(|v| v == ".") {
        vals.pop();
    }
    line.push('\t');
    line.push_str(&vals.join(":"));
}

fn fmt_num(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 9.0e15 {
        format!("{}", x as i64)
    } else {
        format_vcf_double(x)
    }
}

fn ploidy_from_pl(len: usize, alleles: usize) -> Option<usize> {
    (1..=20).find(|&p| super::genotype::genotype_count(p, alleles) == len)
}

/// PL over the merged alleles: each merged genotype takes the PL of the
/// sample genotype its alleles map to.
pub fn remap_pl(pl: &[i64], map: &[usize], ploidy: usize, n_alleles: usize) -> Option<String> {
    let gts = genotypes(ploidy, n_alleles);
    let mut out = Vec::with_capacity(gts.len());
    let mut g2 = vec![0usize; ploidy];
    for g in gts.iter() {
        for (k, &a) in g.iter().enumerate() {
            g2[k] = map[a];
        }
        g2.sort_unstable();
        out.push(pl.get(genotype_index(&g2))?.to_string());
    }
    Some(out.join(","))
}

fn build_header(
    readers: &[GvcfReader],
    contigs: &[(String, i64)],
    columns: &[Column],
    command: &str,
) -> String {
    let mut lines: BTreeSet<String> = BTreeSet::new();
    let mut ids: BTreeSet<String> = BTreeSet::new();
    for r in readers {
        for m in &r.meta {
            if m.starts_with("##fileformat")
                || m.starts_with("##contig")
                || m.starts_with("##source=CombineGVCFs")
            {
                continue;
            }
            // One definition per INFO/FORMAT/FILTER/ALT ID.
            if let Some(rest) = [
                "##INFO=<",
                "##FORMAT=<",
                "##FILTER=<",
                "##ALT=<",
                "##GATKCommandLine=<",
                "##gatkrsCommandLine=<",
            ]
            .iter()
            .find(|p| m.starts_with(**p))
            {
                let id = m[rest.len()..].split(',').next().unwrap_or("").to_string();
                if !ids.insert(format!("{rest}{id}")) {
                    continue;
                }
            }
            lines.insert(m.clone());
        }
    }
    let mut ensure = |prefix: &str, line: &str| {
        if ids.insert(prefix.to_string()) {
            lines.insert(line.to_string());
        }
    };
    ensure(
        "##FORMAT=<ID=MIN_DP",
        "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">",
    );
    ensure(
        "##INFO=<ID=DP",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
    );
    ensure(
        "##INFO=<ID=END",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">",
    );
    // Standard annotations that joint genotyping fills in later.
    ensure(
        "##INFO=<ID=AC",
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    );
    ensure(
        "##INFO=<ID=AF",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    );
    ensure(
        "##INFO=<ID=AN",
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
    );
    ensure(
        "##INFO=<ID=FS",
        "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
    );
    ensure(
        "##INFO=<ID=MQ",
        "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
    );
    ensure(
        "##INFO=<ID=QD",
        "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
    );
    ensure(
        "##INFO=<ID=SOR",
        "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
    );
    ensure(
        "##ALT=<ID=NON_REF",
        "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">",
    );
    lines.retain(|l| !l.starts_with("##gatkrsCommandLine=<ID=CombineGVCFs,"));
    lines.insert(format!(
        "##gatkrsCommandLine=<ID=CombineGVCFs,CommandLine=\"{}\">",
        command.replace('"', "'")
    ));
    lines.insert("##source=CombineGVCFs".to_string());
    let mut h = String::from("##fileformat=VCFv4.2\n");
    let (pre, post): (Vec<&String>, Vec<&String>) =
        lines.iter().partition(|l| l.as_str() < "##contig");
    for l in pre {
        h.push_str(l);
        h.push('\n');
    }
    for (n, l) in contigs {
        h.push_str(&format!("##contig=<ID={n},length={l}>\n"));
    }
    for l in post {
        h.push_str(l);
        h.push('\n');
    }
    h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for c in columns {
        h.push('\t');
        h.push_str(&c.name);
    }
    h.push('\n');
    h
}

pub fn input_list(path: &Path) -> Result<Vec<PathBuf>, Error> {
    let s = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(s.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(PathBuf::from)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merged_span_del_takes_the_best_of_two() {
        // A deletion remapped to "*" beside an existing "*": GATK takes the
        // one with the lower hom-alt PL (here the second, 461 < 470).
        let v = |x: &str| x.as_bytes().to_vec();
        let merged = vec![v("G"), v("*"), v("<NON_REF>")];
        let rem = vec![v("G"), v("*"), v("*"), v("<NON_REF>")];
        let pl = [1389, 547, 470, 553, 0, 461, 1280, 540, 543, 1231];
        assert_eq!(
            relevant_alleles(&merged, &rem, 3, Some(&pl), 2),
            vec![0, 2, 3]
        );
        assert_eq!(relevant_alleles(&merged, &rem, 3, None, 2), vec![0, 1, 3]);
    }

    #[test]
    fn remap_pl_moves_missing_alleles_to_non_ref() {
        // Input alleles A,T,<NON_REF>; merged alleles A,G,T,<NON_REF>.
        let pl = [0, 1, 2, 3, 4, 5];
        let map = [0, 2, 1, 2];
        assert_eq!(remap_pl(&pl, &map, 2, 4).unwrap(), "0,3,5,1,4,2,3,5,4,5");
        // Too short a PL for the ploidy gives no value instead of a panic.
        assert_eq!(remap_pl(&pl[..3], &map, 2, 4), None);
    }

    #[test]
    fn no_calls_keep_ploidy_and_phasing() {
        assert_eq!(no_call(2, false), "./.");
        assert_eq!(no_call(2, true), ".|.");
        assert_eq!(no_call(6, false), "./././././.");
        assert!(is_phased(Some("0|1")));
        assert!(!is_phased(Some("0/1")));
    }

    #[test]
    fn merge_queue_breaks_ties_like_java_priority_queue() {
        // Four inputs whose next records all start at the same position.
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 10); 4],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![0, 3, 2, 1]);

        // Earlier starts always come first.
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 30), (0, 10), (1, 5), (0, 20)],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![1, 3, 0, 2]);
    }
}
