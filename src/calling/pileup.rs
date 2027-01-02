//! Pileups, activity profile, assembly-region partition and the reference
//! confidence model.
use super::activity::NonReference;
use super::genotype::{self, AfPriors, to_pls_into};
use super::jmath;
use super::read::{Op, Read};
use std::borrow::Borrow;
use std::cell::RefCell;
use std::ops::Range;
use std::rc::Rc;

pub const DEL: u8 = 1;
pub const BEFORE_DEL: u8 = 2;
pub const AFTER_DEL: u8 = 4;
pub const BEFORE_INS: u8 = 8;
pub const AFTER_INS: u8 = 16;
pub const NEXT_SOFT: u8 = 32;

#[derive(Clone, Copy, Debug, Default)]
pub struct Elem {
    pub read: u32,
    /// Read offset of the base; for a deletion, of the base before it.
    pub offset: u32,
    pub base: u8,
    pub qual: u8,
    pub flags: u8,
}

/// The bases of the reads over each position that a read covers. Positions
/// without reads take no room: they are most of a sparsely covered contig.
pub struct Pileup {
    /// The covered stretches, in order and apart.
    stretches: Vec<Stretch>,
    /// Where the elements of each covered position start in `elems`, and how
    /// many there are.
    columns: Vec<(usize, u32)>,
    elems: Vec<Elem>,
}

/// Covered positions [start, end), whose first is column `first`.
struct Stretch {
    start: i64,
    end: i64,
    first: usize,
}

impl Stretch {
    fn column(&self, pos: i64) -> usize {
        self.first + (pos - self.start) as usize
    }
}

impl Pileup {
    /// The pileup over reference positions [lo, hi).
    pub fn build<R: Borrow<Read>>(reads: &[R], lo: i64, hi: i64) -> Self {
        let spans = clipped_spans(reads, lo, hi);
        let stretches = join_spans(&spans);
        // Give each column its room at once: the reads whose span covers it
        // bound its elements.
        let (starts, _) = column_starts(&spans, &stretches);
        let total = starts.last().copied().unwrap_or(0);
        let starts = &starts[..starts.len().saturating_sub(1)];
        let mut columns: Vec<(usize, u32)> = starts.iter().map(|&start| (start, 0)).collect();
        let mut elems = vec![Elem::default(); total];
        let mut put = |column: usize, elem: Elem| {
            let (start, n) = &mut columns[column];
            elems[*start + *n as usize] = elem;
            *n += 1;
        };
        for (ri, r) in reads.iter().enumerate() {
            let r = r.borrow();
            let (lo_r, hi_r) = spans[ri];
            if lo_r >= hi_r {
                continue;
            }
            let stretch = &stretches[stretches.partition_point(|s| s.end <= lo_r)];
            let ops: Vec<(Op, u32)> = r
                .cigar
                .iter()
                .copied()
                .filter(|(o, _)| *o != Op::H)
                .collect();
            let mut rp = r.start;
            let mut q = 0usize;
            for k in 0..ops.len() {
                let (op, l) = ops[k];
                let l = l as usize;
                let prev = if k > 0 { Some(ops[k - 1].0) } else { None };
                let next = ops.get(k + 1).map(|x| x.0);
                match op {
                    Op::M | Op::Eq | Op::X => {
                        for i in 0..l {
                            let p = rp + i as i64;
                            if p >= lo_r && p < hi_r {
                                let mut f = 0u8;
                                if i == 0 {
                                    match prev {
                                        Some(Op::D) => f |= AFTER_DEL,
                                        Some(Op::I) => f |= AFTER_INS,
                                        Some(Op::S) => f |= NEXT_SOFT,
                                        _ => {}
                                    }
                                }
                                if i == l - 1 {
                                    match next {
                                        Some(Op::D) => f |= BEFORE_DEL,
                                        Some(Op::I) => f |= BEFORE_INS,
                                        Some(Op::S) => f |= NEXT_SOFT,
                                        _ => {}
                                    }
                                }
                                let elem = Elem {
                                    read: ri as u32,
                                    offset: (q + i) as u32,
                                    base: r.seq[q + i],
                                    qual: r.qual[q + i],
                                    flags: f,
                                };
                                put(stretch.column(p), elem);
                            }
                        }
                        rp += l as i64;
                        q += l;
                    }
                    Op::D => {
                        for i in 0..l {
                            let p = rp + i as i64;
                            if p >= lo_r && p < hi_r {
                                let elem = Elem {
                                    read: ri as u32,
                                    offset: q.saturating_sub(1) as u32,
                                    base: b'D',
                                    qual: 0,
                                    flags: DEL,
                                };
                                put(stretch.column(p), elem);
                            }
                        }
                        rp += l as i64;
                    }
                    Op::N => rp += l as i64,
                    Op::I | Op::S => q += l,
                    _ => {}
                }
            }
        }
        Self {
            stretches,
            columns,
            elems,
        }
    }

    /// The covered positions in order, each with its elements. A position that
    /// reads only skip over has none.
    pub fn covered(&self) -> impl Iterator<Item = (i64, &[Elem])> {
        let positions = self.stretches.iter().flat_map(|s| s.start..s.end);
        positions.zip(&self.columns).map(|(pos, &(start, n))| {
            let elems = &self.elems[start..start + n as usize];
            (pos, elems)
        })
    }
}

/// Where the reads of each column would start in a list of all, with the end of
/// the last, and the most reads in a column.
fn column_starts(spans: &[(i64, i64)], stretches: &[Stretch]) -> (Vec<usize>, usize) {
    let columns = (stretches.last()).map_or(0, |s| s.column(s.end));
    let mut change = vec![0i32; columns + 1];
    for &(a, b) in spans.iter().filter(|(a, b)| a < b) {
        let s = &stretches[stretches.partition_point(|s| s.end <= a)];
        change[s.column(a)] += 1;
        change[s.column(b)] -= 1;
    }
    let (mut depth, mut total, mut deepest) = (0i32, 0usize, 0);
    let starts = (change.iter()).map(|&x| {
        depth += x;
        deepest = deepest.max(depth as usize);
        let start = total;
        total += depth as usize;
        start
    });
    (starts.collect(), deepest)
}

/// The stretches that these spans cover together; empty spans do not count.
fn join_spans(spans: &[(i64, i64)]) -> Vec<Stretch> {
    let mut spans: Vec<(i64, i64)> = spans.iter().copied().filter(|(a, b)| a < b).collect();
    spans.sort_unstable();
    let mut out: Vec<Stretch> = Vec::new();
    for (start, end) in spans {
        match out.last_mut() {
            Some(last) if start <= last.end => last.end = last.end.max(end),
            last => {
                let first = last.map_or(0, |s| s.column(s.end));
                out.push(Stretch { start, end, first });
            }
        }
    }
    out
}

/// GATK approximateLog10SumLog10 (1e-4 grid).
pub fn approx_sum(a: f64, b: f64) -> f64 {
    genotype::approx_log10_sum_log10(a, b)
}

/// What one observation adds to each reference-vs-any genotype likelihood (alt
/// copy count 0..=ploidy), for every base quality and both kinds of
/// observation, and the likelihoods of the reference model for indels.
struct Terms {
    ploidy: usize,
    /// Values from one row to the next. A row has room for at least four, so that
    /// those of a diploid are added at once.
    stride: usize,
    /// Row `2 * quality + alt`.
    snp: Vec<f64>,
    /// Row `n`: with `n` reads that are informative about indels.
    indel: Vec<f64>,
    log_ploidy: f64,
}

/// GATK counts no more reads than this as informative about indels.
const MAX_INFORMATIVE: usize = 40;

impl Terms {
    /// Those for `ploidy`; each thread keeps the ones it used.
    fn of(ploidy: usize) -> Rc<Self> {
        thread_local! {
            static KNOWN: RefCell<Vec<Rc<Terms>>> = const { RefCell::new(Vec::new()) };
        }
        KNOWN.with(|known| {
            let mut known = known.borrow_mut();
            if let Some(terms) = known.iter().find(|t| t.ploidy == ploidy) {
                return Rc::clone(terms);
            }
            known.push(Rc::new(Self::new(ploidy)));
            Rc::clone(&known[known.len() - 1])
        })
    }

    fn new(ploidy: usize) -> Self {
        let lp = jmath::log10(ploidy as f64);
        let stride = (ploidy + 1).max(4);
        let log_n: Vec<f64> = (0..=ploidy)
            .map(|i| if i == 0 { 0.0 } else { jmath::log10(i as f64) })
            .collect();
        let mut snp = Vec::with_capacity(512 * stride);
        for q in 0..=255u8 {
            // QualityUtils.qualToProbLog10 and qualToErrorProbLog10 + LOG10_ONE_THIRD.
            let qf = f64::from(q);
            let correct = jmath::log10(1.0 - jmath::pow(10.0, qf / -10.0));
            let wrong = qf * -0.1 + -jmath::log10(3.0);
            for (r, a) in [(correct, wrong), (wrong, correct)] {
                snp.push(r + lp);
                for i in 1..ploidy {
                    snp.push(approx_sum(r + log_n[ploidy - i], a + log_n[i]));
                }
                snp.push(a + lp);
                snp.resize(snp.len().next_multiple_of(stride), 0.0);
            }
        }
        let no_indel = jmath::log10(1.0 - jmath::pow(10.0, -4.5));
        let mut indel = Vec::with_capacity((MAX_INFORMATIVE + 1) * stride);
        for n in 0..=MAX_INFORMATIVE {
            let n = n as f64;
            indel.push(n * no_indel);
            for k in 1..=ploidy {
                let r = if k == ploidy {
                    f64::NEG_INFINITY
                } else {
                    no_indel + jmath::log10((ploidy - k) as f64)
                };
                indel.push(n * (approx_sum(r, -4.5 + jmath::log10(k as f64)) - lp));
            }
            indel.resize(indel.len().next_multiple_of(stride), 0.0);
        }
        Self {
            ploidy,
            stride,
            snp,
            indel,
            log_ploidy: lp,
        }
    }
}

/// Aligned bases of a read, or deleted ones, that follow each other.
struct Run {
    /// Reference positions [start, end).
    start: i64,
    end: i64,
    /// Read offset of the first base.
    offset: usize,
    deletion: bool,
    /// What is before the first and after the last base.
    before: Option<Op>,
    after: Option<Op>,
}

/// The runs of a read in order.
fn runs(r: &Read) -> impl Iterator<Item = Run> {
    let ops = r.cigar.iter().copied().filter(|(o, _)| *o != Op::H);
    let mut ops = ops.peekable();
    let (mut pos, mut offset, mut before) = (r.start, 0usize, None);
    std::iter::from_fn(move || {
        loop {
            let (op, l) = ops.next()?;
            let run = Run {
                start: pos,
                end: pos + i64::from(l),
                offset,
                deletion: op == Op::D,
                before,
                after: ops.peek().map(|x| x.0),
            };
            before = Some(op);
            if op.consumes_ref() {
                pos = run.end;
            }
            if op.consumes_read() {
                offset += l as usize;
            }
            if op.is_match() || op == Op::D {
                return Some(run);
            }
        }
    })
}

/// What counts in a [`Tally`].
struct Counted {
    /// Bases at or below this quality do not.
    min_quality: u8,
    deletion_quality: u8,
    /// A base beside an indel or a soft clip is an alt, whichever base it is.
    beside: bool,
}

/// Reference-vs-any genotype likelihoods at each position that a read covers. The
/// reads are taken one after the other, so every position adds its observations
/// up in the order of its pileup.
struct Tally {
    terms: Rc<Terms>,
    stretches: Vec<Stretch>,
    /// `Terms::stride` of them for each column.
    likelihoods: Vec<f64>,
    /// Observations that count, and the alts among them.
    depth: Vec<u32>,
    alts: Vec<u32>,
}

impl Tally {
    /// Over [lo, hi), whose bases are `refs`. `at_clip` gets the column and the
    /// read of each base beside a soft clip that counts.
    fn build<R: Borrow<Read>>(
        reads: &[R],
        (lo, hi): (i64, i64),
        refs: &[u8],
        ploidy: usize,
        counted: &Counted,
        mut at_clip: impl FnMut(usize, usize),
    ) -> Self {
        let spans = clipped_spans(reads, lo, hi);
        let stretches = join_spans(&spans);
        let columns = (stretches.last()).map_or(0, |s| s.column(s.end));
        let terms = Terms::of(ploidy);
        let mut tally = Self {
            likelihoods: vec![0.0; columns * terms.stride],
            depth: vec![0; columns],
            alts: vec![0; columns],
            terms,
            stretches: Vec::new(),
        };
        for (ri, (r, &(from, to))) in reads.iter().zip(&spans).enumerate() {
            if from >= to {
                continue;
            }
            let r = r.borrow();
            let stretch = &stretches[stretches.partition_point(|s| s.end <= from)];
            for run in runs(r) {
                let (a, b) = (run.start.max(from), run.end.min(to));
                if a >= b {
                    continue;
                }
                let columns = stretch.column(a)..stretch.column(b);
                if run.deletion {
                    let alts = std::iter::repeat((counted.deletion_quality, true));
                    tally.add(columns, alts);
                    continue;
                }
                let n = columns.len();
                let offset = run.offset + (a - run.start) as usize;
                let bases = r.seq[offset..][..n]
                    .iter()
                    .zip(&refs[(a - lo) as usize..][..n]);
                let quals = &r.qual[offset..][..n];
                let is_alt = |i: usize, alt: bool| {
                    // Only the ends of a run have neighbours.
                    let before = i == 0 && a == run.start && beside(run.before);
                    let after = i + 1 == n && b == run.end && beside(run.after);
                    alt || (counted.beside && (before || after))
                };
                let min = counted.min_quality;
                let seen = bases.zip(quals).enumerate();
                let seen = seen.map(|(i, ((x, y), &q))| (q, is_alt(i, x != y)));
                tally.add_above(min, columns.clone(), seen);
                if !counted.beside {
                    continue;
                }
                let first = a == run.start && run.before == Some(Op::S);
                let last = b == run.end && run.after == Some(Op::S);
                if first && quals[0] > min {
                    at_clip(columns.start, ri);
                }
                if last && quals[n - 1] > min && !(first && n == 1) {
                    at_clip(columns.end - 1, ri);
                }
            }
        }
        tally.stretches = stretches;
        tally
    }

    /// Add an observation (quality, whether it is an alt) to each of `columns`.
    #[inline(always)]
    fn add(&mut self, columns: Range<usize>, seen: impl Iterator<Item = (u8, bool)>) {
        self.add_if(|_| true, columns, seen);
    }

    /// `add`, but only those with a quality above `min`.
    #[inline(always)]
    fn add_above(
        &mut self,
        min: u8,
        columns: Range<usize>,
        seen: impl Iterator<Item = (u8, bool)>,
    ) {
        self.add_if(|q| q > min, columns, seen);
    }

    #[inline(always)]
    fn add_if(
        &mut self,
        counts: impl Fn(u8) -> bool,
        columns: Range<usize>,
        seen: impl Iterator<Item = (u8, bool)>,
    ) {
        let (terms, stride) = (&self.terms.snp, self.terms.stride);
        let depth = self.depth[columns.clone()].iter_mut();
        let counters = depth.zip(&mut self.alts[columns.clone()]);
        let sums = &mut self.likelihoods[columns.start * stride..columns.end * stride];
        if stride == 4 {
            // One vector operation for a diploid.
            let (sums, (rows, _)) = (sums.as_chunks_mut::<4>().0, terms.as_chunks::<4>());
            for ((sum, (depth, alts)), (q, alt)) in sums.iter_mut().zip(counters).zip(seen) {
                if counts(q) {
                    let row = &rows[usize::from(q) * 2 + usize::from(alt)];
                    *sum = std::array::from_fn(|k| sum[k] + row[k]);
                    *depth += 1;
                    *alts += u32::from(alt);
                }
            }
            return;
        }
        let sums = sums.chunks_exact_mut(stride);
        for ((sum, (depth, alts)), (q, alt)) in sums.zip(counters).zip(seen) {
            if counts(q) {
                let row = (usize::from(q) * 2 + usize::from(alt)) * stride;
                for (x, y) in sum.iter_mut().zip(&terms[row..row + stride]) {
                    *x += y;
                }
                *depth += 1;
                *alts += u32::from(alt);
            }
        }
    }

    /// The likelihoods of a column, divided by the number of ways to draw a read.
    fn likelihoods(&self, column: usize, out: &mut Vec<f64>) {
        let from = column * self.terms.stride;
        let per_read = f64::from(self.depth[column]) * self.terms.log_ploidy;
        out.clear();
        let sums = &self.likelihoods[from..=from + self.terms.ploidy];
        out.extend(sums.iter().map(|x| x - per_read));
    }

    /// The positions of the columns, in order.
    fn positions(&self) -> impl Iterator<Item = i64> {
        self.stretches.iter().flat_map(|s| s.start..s.end)
    }
}

/// GATK counts a base beside one of these as an alt before the assembly.
fn beside(op: Option<Op>) -> bool {
    matches!(op, Some(Op::D | Op::I | Op::S))
}

/// What GATK's pileups show of each read, within [lo, hi).
fn clipped_spans<R: Borrow<Read>>(reads: &[R], lo: i64, hi: i64) -> Vec<(i64, i64)> {
    let spans = reads.iter().map(|r| r.borrow().pileup_span());
    spans.map(|(a, b)| (a.max(lo), b.min(hi))).collect()
}

/// Raw activity probability (GATK `isActive`) of the positions [lo, hi), whose
/// bases are `refs`: position, probability and copies of those that are not all
/// zero. Bases at or below `min_bq` do not count and deletions have quality
/// `deletion_qual`. When the alt bases next to soft clips average more than 6 high-quality
/// (>28) soft-clipped bases per read, GATK spreads the probability over that many
/// positions on each side, but its band-pass filter centres every copy on
/// this position; the last value is that number of copies (2n+1).
pub fn activity<R: Borrow<Read>>(
    reads: &[R],
    span: (i64, i64),
    refs: &[u8],
    ploidy: usize,
    (min_bq, deletion_qual): (u8, u8),
    priors: AfPriors,
) -> Vec<(i64, f64, u32)> {
    let counted = Counted {
        min_quality: min_bq,
        deletion_quality: deletion_qual,
        beside: true,
    };
    let mut clips: Vec<(usize, usize)> = Vec::new();
    let at_clip = |column, read| clips.push((column, read));
    let tally = Tally::build(reads, span, refs, ploidy.max(2), &counted, at_clip);
    // Reads stay in order within a column.
    clips.sort_by_key(|x| x.0);
    let mut clips = clips.into_iter().peekable();
    let (ref_pc, snp_pc, _) = priors.pseudocounts();
    let prior = NonReference::new(ploidy.max(2), ref_pc, snp_pc);
    let (mut gl, mut pl) = (Vec::new(), Vec::new());
    let mut out = Vec::new();
    for (column, pos) in tally.positions().enumerate() {
        // GATK keeps a running mean, whose rounding can put a whole mean just
        // below itself; the part after the point is dropped further down.
        let (mut mean, mut n) = (0f64, 0usize);
        while let Some((_, read)) = clips.next_if(|x| x.0 == column) {
            n += 1;
            let clipped = count_hq_soft_clips(reads[read].borrow(), 28) as f64;
            mean += (clipped - mean) / n as f64;
        }
        let copies = if mean > 6.0 {
            2 * (mean as usize).min(1000) as u32 + 1
        } else {
            1
        };
        let mut p = 0.0;
        // Without an alt the reference is the most likely genotype, but for
        // bases that are more likely wrong than right.
        if tally.alts[column] > 0 || min_bq < 3 {
            tally.likelihoods(column, &mut gl);
            to_pls_into(&gl, &mut pl);
            p = prior.probability(&pl);
        }
        if p > 0.0 || copies > 1 {
            out.push((pos, p, copies));
        }
    }
    out
}

/// GATK `AlignmentUtils.countHighQualitySoftClips`.
fn count_hq_soft_clips(r: &Read, thr: u8) -> usize {
    let mut n = 0;
    let mut pos = 0usize;
    for &(o, l) in &r.cigar {
        let l = l as usize;
        if o == Op::S {
            n += r.qual[pos..pos + l].iter().filter(|&&q| q > thr).count();
            pos += l;
        } else if o.consumes_read() {
            pos += l;
        }
    }
    n
}

/// GATK `BandPassActivityProfile.makeKernel`.
fn kernel(radius: usize, sigma: f64) -> Vec<f64> {
    let root_two_pi = (2.0 * std::f64::consts::PI).sqrt();
    let k: Vec<f64> = (0..=2 * radius)
        .map(|i| {
            let x = i as f64 - radius as f64;
            jmath::exp(-x * x / (2.0 * sigma * sigma)) / (sigma * root_two_pi)
        })
        .collect();
    let mut s = 0.0;
    for &x in &k {
        s += x;
    }
    k.into_iter().map(|x| x / s).collect()
}

/// How GATK cuts a contig into assembly regions, with its defaults.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegionArgs {
    /// `--active-probability-threshold`.
    pub threshold: f64,
    /// `--min-assembly-region-size`.
    pub min_size: usize,
    /// `--max-assembly-region-size`.
    pub max_size: usize,
    /// `--assembly-region-padding`.
    pub padding: i64,
    /// `--max-prob-propagation-distance`.
    pub propagation: usize,
}

impl Default for RegionArgs {
    fn default() -> Self {
        Self {
            threshold: 0.002,
            min_size: 50,
            max_size: 300,
            padding: 100,
            propagation: 50,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Region {
    pub start: i64,
    pub end: i64,
    pub padded_start: i64,
    pub padded_end: i64,
    pub active: bool,
    /// The locus that made it certain, or where its stretch of loci ends.
    pub found_at: i64,
}

/// GATK `AssemblyRegionIterator` with a `BandPassActivityProfile`
/// (by default threshold 0.002, region sizes 50..300, padding 100,
/// propagation 50 plus the filter size). Loci are added one at a time and
/// regions are popped before each locus is added, exactly when GATK pops
/// them, so a cut can see probability that later loci would still change.
///
/// The activity is fed a piece at a time, in reference order: pieces that
/// together cover the same loci give the same regions, so a contig's
/// activity need not be held in memory at once.
pub struct Partitioner {
    contig_len: i64,
    args: RegionArgs,
    k: Vec<f64>,
    r: usize,
    propagation: usize,
    out: Vec<Region>,
    list: std::collections::VecDeque<f64>,
    start: i64,
    stop: i64,
    /// The locus it is at.
    at: i64,
}

impl Partitioner {
    pub fn new(contig_len: i64, args: RegionArgs) -> Self {
        let (max_r, sigma) = (50usize, 17.0);
        let full = kernel(max_r, sigma);
        let mut fe = max_r;
        while fe > 0 && full[fe - 1] >= 1e-5 {
            fe -= 1;
        }
        let r = max_r - fe;
        Self {
            contig_len,
            args,
            k: kernel(r, sigma),
            r,
            propagation: args.propagation + r,
            out: Vec::new(),
            list: std::collections::VecDeque::new(),
            start: 0,
            stop: 0,
            at: 0,
        }
    }

    fn pop(&mut self, force: bool) {
        let RegionArgs {
            threshold,
            min_size,
            max_size,
            ..
        } = self.args;
        let list = &mut self.list;
        loop {
            if list.is_empty() {
                return;
            }
            if force {
                list.truncate((self.stop - self.start + 1) as usize);
            }
            let active = list[0] > threshold;
            if !force && list.len() < max_size + self.propagation {
                return;
            }
            let mut e = 0usize;
            while e < list.len() && e < max_size && (list[e] > threshold) == active {
                e += 1;
            }
            if active && e == max_size {
                let mut min_i = e - 1;
                let mut min_p = f64::MAX;
                for i in (min_size - 1..e).rev() {
                    let cur = list[i];
                    let is_min =
                        i != list.len() - 1 && i >= 1 && cur <= list[i + 1] && cur < list[i - 1];
                    if cur < min_p && is_min {
                        min_p = cur;
                        min_i = i;
                    }
                }
                e = min_i + 1;
            }
            let s = self.start;
            let en = s + e as i64;
            self.out.push(Region {
                start: s,
                end: en,
                padded_start: (s - self.args.padding).max(0),
                padded_end: (en + self.args.padding).min(self.contig_len),
                active,
                found_at: self.at,
            });
            list.drain(..e);
            self.start = en;
        }
    }

    /// Activity `p` and read multiplicities `mult` of loci `s0..s0 + p.len()`.
    pub fn feed(&mut self, p: &[f64], mult: &[u32], s0: i64) {
        let contig_len = self.contig_len;
        let r = self.r;
        let mut skip = 0;
        for (idx, &v) in p.iter().enumerate() {
            if idx < skip {
                continue;
            }
            let x = s0 + idx as i64;
            if !self.list.is_empty() {
                let force = x != self.stop + 1;
                self.at = x;
                self.pop(force);
            }
            if self.list.is_empty() {
                self.start = x;
            }
            self.stop = x;
            if v == 0.0 && mult[idx] <= 1 {
                // A run without activity adds zeros. `pop` cuts nothing before
                // the list is this long, so go there in one step.
                let full = self.args.max_size + self.propagation;
                let room = (self.start + full as i64 - x).max(1) as usize;
                let run = (p[idx..].iter().zip(&mult[idx..]).take(room))
                    .take_while(|&(&v, &m)| v == 0.0 && m <= 1)
                    .count();
                skip = idx + run;
                self.stop = x + run as i64 - 1;
                let len = (self.stop - self.start + 1) as usize;
                if len > self.list.len() {
                    self.list.resize(len, 0.0);
                }
                continue;
            }
            let copies = if mult[idx] > 1 {
                let n = ((mult[idx] as i64 - 1) / 2).min(self.propagation as i64);
                (-n..=n)
                    .filter(|&i| x + i >= 0 && x + i < contig_len)
                    .count()
            } else {
                1
            };
            let start = self.start;
            let list = &mut self.list;
            let mut add = |loc: i64, val: f64| {
                let pos = loc - start;
                if pos >= 0 {
                    let pos = pos as usize;
                    if pos < list.len() {
                        list[pos] += val;
                    } else {
                        debug_assert_eq!(pos, list.len());
                        list.push_back(val);
                    }
                }
            };
            for _ in 0..copies {
                if v > 0.0 {
                    for i in -(r as i64)..=(r as i64) {
                        let loc = x + i;
                        if loc >= 0 && loc < contig_len {
                            add(loc, v * self.k[(i + r as i64) as usize]);
                        }
                    }
                } else {
                    add(x, v);
                }
            }
        }
    }

    /// Take the regions found so far whose padded span ends by `pos`.
    pub fn take(&mut self, pos: i64) -> Vec<Region> {
        let n = self.out.partition_point(|r| r.padded_end <= pos);
        self.out.drain(..n).collect()
    }

    /// The regions that were not taken.
    pub fn finish(mut self) -> Vec<Region> {
        if !self.list.is_empty() {
            self.at = self.stop + 1;
            self.pop(true);
        }
        self.out
    }
}

/// GATK `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne`: with an
/// I or D in the CIGAR, inserted and soft-clipped bases are skipped, deleted
/// bases become `-` with quality 0, and the arrays are sized to the
/// reference bases plus soft clips (so they end in zero bytes). `None` for a read
/// whose bases stay as they are.
fn gatk_one_to_one(r: &Read) -> Option<(Vec<u8>, Vec<u8>)> {
    if !r.cigar.iter().any(|c| matches!(c.0, Op::I | Op::D)) {
        return None;
    }
    let n: usize = r
        .cigar
        .iter()
        .filter(|c| c.0.consumes_ref() || c.0 == Op::S)
        .map(|c| c.1 as usize)
        .sum();
    let mut b = vec![0u8; n];
    let mut q = vec![0u8; n];
    let (mut lit, mut pad) = (0usize, 0usize);
    for &(o, l) in &r.cigar {
        let l = l as usize;
        if o.consumes_read() {
            if o.consumes_ref() {
                b[pad..pad + l].copy_from_slice(&r.seq[lit..lit + l]);
                q[pad..pad + l].copy_from_slice(&r.qual[lit..lit + l]);
                pad += l;
            }
            lit += l;
        } else if o.consumes_ref() {
            b[pad..pad + l].fill(b'-');
            pad += l;
        }
    }
    Some((b, q))
}

/// htsjdk `Nucleotide` bit masks (IUPAC); anything else is 0. In a read, `-` for
/// a deleted base shares a bit with every reference base: it is no mismatch.
const fn nucleotide_masks(read: bool) -> [u8; 256] {
    const DELETED: u8 = 16;
    let codes = b"ACGTURYSWKMBDHVN";
    let masks = [1, 2, 4, 8, 8, 5, 10, 6, 9, 12, 3, 14, 13, 11, 7, 15];
    let mut table = [if read { 0 } else { DELETED }; 256];
    let mut i = 0;
    while i < codes.len() {
        table[codes[i] as usize] |= masks[i];
        table[codes[i].to_ascii_lowercase() as usize] |= masks[i];
        i += 1;
    }
    if read {
        table[b'-' as usize] = DELETED;
    }
    table
}

fn mismatch_not_gap(read: u8, refb: u8) -> bool {
    const READ: [u8; 256] = nucleotide_masks(true);
    const REFERENCE: [u8; 256] = nucleotide_masks(false);
    READ[usize::from(read)] & REFERENCE[usize::from(refb)] == 0
}

/// Whether two bases differ, or are not both one of A, C, G and T: only then
/// `mismatch_not_gap` has to be asked.
fn unlike(read: u8, refb: u8) -> bool {
    read != refb || !matches!(read, b'A' | b'C' | b'G' | b'T')
}

/// `indel_bits` in a list of its own.
fn indel_bits(r: &Read, read_start: usize, refs: &[u8], ref_start: usize, max: usize) -> Vec<bool> {
    let mut bits = IndelBits::default();
    bits.fill(r, read_start, refs, ref_start, max);
    bits.bits
}

/// GATK `ReferenceConfidenceModel.readHasNoPlausibleIdealsOfSize` bitset for
/// one read, computed from the first site at which it is asked (the result
/// is cached per read for the rest of the region).
#[derive(Default)]
struct IndelBits {
    bits: Vec<bool>,
    /// Mismatching base qualities added up from each base to the end.
    base: Vec<i64>,
}

impl IndelBits {
    fn fill(&mut self, r: &Read, read_start: usize, refs: &[u8], ref_start: usize, max: usize) {
        self.fill_with(r, read_start, (refs, ref_start), max, true);
    }

    /// `quick` allows a short way for reads that are like the reference.
    fn fill_with(
        &mut self,
        r: &Read,
        read_start: usize,
        (refs, ref_start): (&[u8], usize),
        max: usize,
        quick: bool,
    ) {
        let Self { bits, base } = self;
        let (rs, fs, mx) = (read_start as i64, ref_start as i64, max as i64);
        let rlen = r.seq.len() as i64;
        bits.clear();
        bits.resize(r.seq.len().max(1) + max + 2, false);
        if rlen - rs < mx || refs.len() as i64 - fs < mx {
            return;
        }
        let secondary = rlen - mx;
        let padded = gatk_one_to_one(r);
        let (rb, rq) = match &padded {
            Some((b, q)) => (&b[..], &q[..]),
            None => (&r.seq[..], &r.qual[..]),
        };
        let rbl = rb.len() as i64;
        if bits.len() < rb.len() + max + 2 {
            bits.resize(rb.len() + max + 2, false);
        }
        if rbl - rs <= mx {
            return;
        }
        let refl = refs.len() as i64;
        let (last, ref_shorter) = if rbl < refl - fs + rs + 1 {
            (rbl - mx, false)
        } else {
            (refl - fs + rs - mx + 1, true)
        };
        let flip_to = if last <= secondary {
            last
        } else {
            secondary + 1
        };
        let flip = |bits: &mut [bool]| {
            for b in &mut bits[..flip_to.max(0) as usize] {
                *b = !*b;
            }
            if last <= secondary && ref_shorter && last >= 1 {
                bits[(last - 1) as usize] = false;
            }
        };
        let n = (rbl - rs).min(refl - fs) as usize;
        let (rb, rq, refs) = (&rb[read_start..], &rq[read_start..], &refs[ref_start..]);
        // The end of the read and of the reference, with a gap of `size` in one.
        let ends = |size: i64, ins: bool| {
            let (il, dl) = if ins { (size, 0) } else { (0, size) };
            let nc = (rbl - rs - il).min(refl - fs - dl);
            (nc, nc + il, nc + dl)
        };
        if quick && alike(rb, rq, refs, n, max) {
            // Any mismatch rules an indel out: only the bases that are the same
            // from the end on allow it.
            for (size, ins) in (1..=mx).flat_map(|size| [(size, false), (size, true)]) {
                let (nc, ro, fo) = ends(size, ins);
                let n = common_end(&rb[..ro.max(0) as usize], &refs[..fo.max(0) as usize]) as i64;
                let to = nc.min(last - rs).min(secondary - rs + 1);
                let from = (nc - n).max(0);
                if from < to {
                    bits[(rs + from) as usize..(rs + to) as usize].fill(true);
                }
            }
            flip(bits);
            return;
        }
        // Baseline mismatch sums.
        base.clear();
        base.resize(n, 0);
        let mut sum = 0i64;
        // Most reads are like the reference all along.
        let mut end = n;
        while end > 0 {
            let start = end.saturating_sub(32);
            let bases = rb[start..end].iter().zip(&refs[start..end]);
            let same = !bases.fold(false, |any, (&x, &y)| any | unlike(x, y));
            if same {
                base[start..end].fill(sum);
            } else {
                for i in (start..end).rev() {
                    if mismatch_not_gap(rb[i], refs[i]) {
                        sum += i64::from(rq[i]);
                    }
                    base[i] = sum;
                }
            }
            end = start;
        }
        let global = sum;
        for size in 1..=mx {
            for ins in [false, true] {
                let (_, ro, fo) = ends(size, ins);
                let (mut ro, mut fo) = (ro - 1, fo - 1);
                let mut q = 0i64;
                while ro >= 0 && fo >= 0 {
                    if mismatch_not_gap(rb[ro as usize], refs[fo as usize]) {
                        q += i64::from(rq[ro as usize]);
                        if q > global {
                            break;
                        }
                    }
                    let site = ro.min(fo);
                    if rb[site as usize] != b'-'
                        && rs + site < last
                        && rs + site <= secondary
                        && base[site as usize] >= q
                    {
                        bits[(rs + site) as usize] = true;
                    }
                    ro -= 1;
                    fo -= 1;
                }
            }
        }
        flip(bits);
    }
}

/// Whether the first `n` bases of a read are those of the reference, while none
/// has a quality of 0, and the reference has only A, C, G and T up to `max`
/// bases further.
fn alike(read: &[u8], quals: &[u8], refs: &[u8], n: usize, max: usize) -> bool {
    let known = |refs: &[u8]| {
        let odd = |b: u8| !matches!(b, b'A' | b'C' | b'G' | b'T');
        !refs.iter().fold(false, |any, &b| any | odd(b))
    };
    read[..n] == refs[..n]
        && known(&refs[..refs.len().min(n + max)])
        && known(&read[n..])
        && !quals.iter().fold(false, |any, &q| any | (q == 0))
}

/// How many bases are the same from the end back.
fn common_end(a: &[u8], b: &[u8]) -> usize {
    let (mut a, mut b) = (a, b);
    let mut n = 0;
    while let (Some((x, xs)), Some((y, ys))) = (
        a.split_last_chunk::<8>().map(|(r, x)| (x, r)),
        b.split_last_chunk::<8>().map(|(r, x)| (x, r)),
    ) {
        let differ = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if differ != 0 {
            return n + differ.leading_zeros() as usize / 8;
        }
        (a, b) = (xs, ys);
        n += 8;
    }
    let rest = a.iter().rev().zip(b.iter().rev());
    n + rest.take_while(|(x, y)| x == y).count()
}

/// The reference model at one position; its PLs are kept apart (`RefSites::pls`).
#[derive(Clone, Copy)]
pub struct RefSite {
    pub pos: i64,
    pub dp: u32,
    pub gq: i32,
    /// Reads matching the reference base and reads that do not.
    pub ad: (u32, u32),
}

/// The options of GATK's reference model, with its defaults.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefModelArgs {
    /// `--indel-size-to-eliminate-in-ref-model`.
    pub indel_size: usize,
    /// `--reference-model-deletion-quality`.
    pub deletion_qual: u8,
}

impl Default for RefModelArgs {
    fn default() -> Self {
        Self {
            indel_size: 10,
            deletion_qual: 30,
        }
    }
}

/// GATK `ReferenceConfidenceModel.calculateRefConfidence` over [from, to), with
/// the reference haplotype `hap` that starts at `h0`: every position that a read
/// covers, but those in `skip`. The PLs of the sites, `ploidy + 1` for each, are
/// added to `pls`.
pub fn ref_confidence(
    reads: &[Read],
    (from, to): (i64, i64),
    (hap, h0): (&[u8], i64),
    ploidy: usize,
    args: &RefModelArgs,
    skip: &[i64],
    pls: &mut Vec<i32>,
) -> Vec<RefSite> {
    // GATK isAltAfterAssembly (the reference model always passes
    // readsWereRealigned = true); bases of quality 6 or less do not count.
    let counted = Counted {
        min_quality: 6,
        deletion_quality: args.deletion_qual,
        beside: false,
    };
    let refs = &hap[(from - h0) as usize..(to - h0) as usize];
    let tally = Tally::build(reads, (from, to), refs, ploidy, &counted, |_, _| {});
    let informative = informative_reads(reads, (from, to), &tally.stretches, (hap, h0), args, skip);
    let mut out = Vec::with_capacity(informative.len());
    pls.reserve(informative.len() * (ploidy + 1));
    let (mut snp, mut pl) = (Vec::new(), Vec::new());
    for ((column, pos), &n) in tally.positions().enumerate().zip(&informative) {
        if skip.contains(&pos) {
            continue;
        }
        let (depth, alts) = (tally.depth[column], tally.alts[column]);
        let site = |gq: i32| RefSite {
            pos,
            dp: depth,
            gq,
            ad: (depth - alts, alts),
        };
        if ploidy == 2 {
            // As below, with room for three values and no more.
            let of = |all: &[f64], row: usize| [0, 1, 2].map(|k| all[row * 4 + k]);
            let per_read = f64::from(depth) * tally.terms.log_ploidy;
            let snp = of(&tally.likelihoods, column).map(|x| x - per_read);
            let snp = [snp[0], snp[1].min(snp[0]), snp[2].min(snp[0])];
            let indel = of(&tally.terms.indel, (n as usize).min(MAX_INFORMATIVE));
            let gap = |g: &[f64; 3]| g[0] - g[1].max(g[2]);
            let gl = if gap(&indel) < gap(&snp) { indel } else { snp };
            let pl = genotype::diploid_pls(&gl);
            pls.extend_from_slice(&pl);
            out.push(site(genotype::calculate_gq_from_pls(&pl)));
            continue;
        }
        tally.likelihoods(column, &mut snp);
        for i in 1..snp.len() {
            snp[i] = snp[i].min(snp[0]);
        }
        let n = (n as usize).min(MAX_INFORMATIVE);
        let indel = &tally.terms.indel[n * tally.terms.stride..][..=ploidy];
        let gap = |g: &[f64]| g[0] - g[1..].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let gl = if gap(indel) < gap(&snp) { indel } else { &snp };
        to_pls_into(gl, &mut pl);
        pls.extend_from_slice(&pl);
        out.push(site(genotype::calculate_gq_from_pls(&pl)));
    }
    out
}

/// The site of a position without reads, and its PLs.
pub fn bare_site(ploidy: usize) -> (RefSite, Vec<i32>) {
    let pls = vec![0; ploidy + 1];
    let site = RefSite {
        pos: 0,
        dp: 0,
        gq: 0,
        ad: (0, 0),
    };
    (site, pls)
}

/// GATK `calcNReadsWithNoPlausibleIndelsReads`: for each column the reads that
/// rule out an indel, at least up to `MAX_INFORMATIVE` of them. A read's answers
/// are computed from the first site at which it is asked and kept, as in GATK.
fn informative_reads(
    reads: &[Read],
    (from, to): (i64, i64),
    stretches: &[Stretch],
    (hap, h0): (&[u8], i64),
    args: &RefModelArgs,
    skip: &[i64],
) -> Vec<u32> {
    let columns = (stretches.last()).map_or(0, |s| s.column(s.end));
    let mut out = vec![0u32; columns];
    let spans = clipped_spans(reads, from, to);
    let deepest = column_starts(&spans, stretches).1;
    if deepest > MAX_INFORMATIVE + 1 {
        // GATK stops asking at a site that has enough reads, so where a read is
        // asked first depends on the others.
        informative_by_site(reads, (from, to), (hap, h0), args, skip, &mut out);
        return out;
    }
    let mut answers = IndelBits::default();
    for (r, &(a, b)) in reads.iter().zip(&spans).filter(|(_, (a, b))| a < b) {
        let stretch = &stretches[stretches.partition_point(|s| s.end <= a)];
        // getCigarModifiedOffset: soft clips and reference-consuming bases.
        let soft_start = r.start - r.leading_soft_clip() as i64;
        let mut filled = false;
        for run in runs(r).filter(|run| !run.deletion) {
            // The base before an indel is not asked.
            let last = i64::from(matches!(run.after, Some(Op::D | Op::I)));
            let (a, b) = (run.start.max(a), (run.end - last).min(b));
            if a >= b {
                continue;
            }
            if !filled {
                let Some(first) = (a..b).find(|pos| !skip.contains(pos)) else {
                    continue;
                };
                let (offset, at) = ((first - soft_start) as usize, (first - h0) as usize);
                answers.fill(r, offset, hap, at, args.indel_size);
                filled = true;
            }
            let bits = answers
                .bits
                .get((a - soft_start) as usize..)
                .unwrap_or_default();
            for (n, &bit) in out[stretch.column(a)..stretch.column(b)]
                .iter_mut()
                .zip(bits)
            {
                *n += u32::from(bit);
            }
        }
    }
    out
}

/// `informative_reads`, one site after the other.
fn informative_by_site(
    reads: &[Read],
    (from, to): (i64, i64),
    (hap, h0): (&[u8], i64),
    args: &RefModelArgs,
    skip: &[i64],
    out: &mut [u32],
) {
    let mut cache: Vec<Option<(i64, Vec<bool>)>> = vec![None; reads.len()];
    for ((pos, elems), n) in Pileup::build(reads, from, to).covered().zip(out) {
        if skip.contains(&pos) {
            continue;
        }
        for e in elems {
            if e.flags & (DEL | BEFORE_DEL | BEFORE_INS) != 0 {
                continue;
            }
            let (soft_start, bits) = cache[e.read as usize].get_or_insert_with(|| {
                let r = &reads[e.read as usize];
                let soft_start = r.start - r.leading_soft_clip() as i64;
                let (offset, at) = ((pos - soft_start) as usize, (pos - h0) as usize);
                (soft_start, indel_bits(r, offset, hap, at, args.indel_size))
            });
            if bits.get((pos - *soft_start) as usize) == Some(&true) {
                *n += 1;
                if *n as usize > MAX_INFORMATIVE {
                    break;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::genotype::to_pls;
    use crate::calling::read::flag;

    // The model one site at a time, over the elements of its pileup. It is what
    // `Tally` replaced, kept to check that.

    /// Reference-vs-any genotype likelihoods (alt copy count 0..=ploidy).
    /// Returns (log10 GLs, counted depth).
    /// An observation is whether it is an alt, its quality, and whether it is a deletion.
    fn ref_vs_any(
        obs: impl Iterator<Item = (bool, u8, bool)>,
        ploidy: usize,
        min_q: u8,
    ) -> (Vec<f64>, usize) {
        thread_local! {
            static TERMS: std::cell::RefCell<(usize, Vec<f64>)> =
                const { std::cell::RefCell::new((0, Vec::new())) };
        }
        TERMS.with(|t| {
            let mut t = t.borrow_mut();
            if t.0 != ploidy || t.1.is_empty() {
                *t = (ploidy, ref_vs_any_terms(ploidy));
            }
            let terms = &t.1;
            let lp = jmath::log10(ploidy as f64);
            let mut gl = vec![0.0; ploidy + 1];
            let mut n = 0usize;
            for (is_alt, q, del) in obs {
                if !del && q <= min_q {
                    continue;
                }
                n += 1;
                let row = (usize::from(q) * 2 + usize::from(is_alt)) * (ploidy + 1);
                for (v, x) in gl.iter_mut().zip(&terms[row..row + ploidy + 1]) {
                    *v += x;
                }
            }
            let den = n as f64 * lp;
            for x in &mut gl {
                *x -= den;
            }
            (gl, n)
        })
    }

    /// What one observation adds to each likelihood of `ref_vs_any`, for every
    /// base quality and both kinds of observation (the same expressions, so the
    /// same bits as computing them per observation).
    fn ref_vs_any_terms(ploidy: usize) -> Vec<f64> {
        let lp = jmath::log10(ploidy as f64);
        let log_n: Vec<f64> = (0..=ploidy)
            .map(|i| if i == 0 { 0.0 } else { jmath::log10(i as f64) })
            .collect();
        let mut out = Vec::with_capacity(512 * (ploidy + 1));
        for q in 0..=255u8 {
            // QualityUtils.qualToProbLog10 and qualToErrorProbLog10 + LOG10_ONE_THIRD.
            let qf = f64::from(q);
            let correct = jmath::log10(1.0 - jmath::pow(10.0, qf / -10.0));
            let wrong = qf * -0.1 + -jmath::log10(3.0);
            for is_alt in [false, true] {
                let (r, a) = if is_alt {
                    (wrong, correct)
                } else {
                    (correct, wrong)
                };
                out.push(r + lp);
                for i in 1..ploidy {
                    out.push(approx_sum(r + log_n[ploidy - i], a + log_n[i]));
                }
                out.push(a + lp);
            }
        }
        out
    }

    const PRE_ASSEMBLY_ALT: u8 = DEL | BEFORE_DEL | AFTER_DEL | BEFORE_INS | AFTER_INS | NEXT_SOFT;

    /// Raw activity probability at one position (GATK `isActive`). When the
    /// alt bases next to soft clips average more than 6 high-quality (>28)
    /// soft-clipped bases per read, GATK spreads the probability over that many
    /// positions on each side, but its band-pass filter centres every copy on
    /// this position; the second value is that number of copies (2n+1).
    fn activity_at<R: Borrow<Read>>(
        elems: &[Elem],
        reads: &[R],
        ref_base: u8,
        ploidy: usize,
        min_bq: u8,
        priors: AfPriors,
    ) -> (f64, u32) {
        if elems.is_empty() {
            return (0.0, 1);
        }
        // GATK keeps a running mean, whose rounding can put a whole mean just
        // below itself; the part after the point is dropped further down.
        let mut mean = 0f64;
        let mut hq_n = 0usize;
        let obs = elems.iter().map(|e| {
            let del = e.flags & DEL != 0;
            let alt = del || e.base != ref_base || e.flags & PRE_ASSEMBLY_ALT != 0;
            let q = if del { 30 } else { e.qual };
            if alt && e.flags & NEXT_SOFT != 0 && (del || q > min_bq) {
                hq_n += 1;
                let clips = count_hq_soft_clips(reads[e.read as usize].borrow(), 28) as f64;
                mean += (clips - mean) / hq_n as f64;
            }
            (alt, q, del)
        });
        let (gl, _) = ref_vs_any(obs, ploidy.max(2), min_bq);
        let (ref_pc, snp_pc, _) = priors.pseudocounts();
        let p = NonReference::new(ploidy.max(2), ref_pc, snp_pc).probability(&to_pls(&gl));
        if mean > 6.0 {
            let n = (mean as usize).min(1000);
            (p, (2 * n + 1) as u32)
        } else {
            (p, 1)
        }
    }

    /// Reference confidence at `pos` (GATK ReferenceConfidenceModel).
    /// `refs` holds reference bases from `ref_lo`.
    fn ref_confidence_at(
        elems: &[Elem],
        reads: &[Read],
        (refs, ref_lo): (&[u8], i64),
        pos: i64,
        ploidy: usize,
        args: &RefModelArgs,
        cache: &mut [Option<Vec<bool>>],
    ) -> (RefSite, Vec<i32>) {
        let fs = (pos - ref_lo) as usize;
        let ref_base = refs[fs];
        let mut alts = 0u32;
        let obs = elems.iter().map(|e| {
            let del = e.flags & DEL != 0;
            // GATK isAltAfterAssembly (the reference model always passes
            // readsWereRealigned = true).
            let alt = del || e.base != ref_base;
            // Bases at or below the minimum quality are left out of DP and AD.
            alts += u32::from(alt && (del || e.qual > 6));
            (alt, if del { args.deletion_qual } else { e.qual }, del)
        });
        let (mut snp, used) = ref_vs_any(obs, ploidy, 6);
        for i in 1..snp.len() {
            snp[i] = snp[i].min(snp[0]);
        }
        // GATK calcNReadsWithNoPlausibleIndelsReads.
        let mut ni = 0usize;
        for e in elems {
            if e.flags & (DEL | BEFORE_DEL | BEFORE_INS) != 0 {
                continue;
            }
            let ri = e.read as usize;
            let r = &reads[ri];
            // getCigarModifiedOffset: soft clips and reference-consuming bases.
            let off = (pos - (r.start - r.leading_soft_clip() as i64)) as usize;
            let bits =
                cache[ri].get_or_insert_with(|| indel_bits(r, off, refs, fs, args.indel_size));
            if bits.get(off).copied().unwrap_or(false) {
                ni += 1;
                if ni > 40 {
                    ni = 40;
                    break;
                }
            }
        }
        let n = ni.min(40) as f64;
        let no_indel = jmath::log10(1.0 - jmath::pow(10.0, -4.5));
        let lp = jmath::log10(ploidy as f64);
        let mut indel = vec![0.0; ploidy + 1];
        indel[0] = n * no_indel;
        for k in 1..=ploidy {
            let r = if k == ploidy {
                f64::NEG_INFINITY
            } else {
                no_indel + jmath::log10((ploidy - k) as f64)
            };
            indel[k] = n * (approx_sum(r, -4.5 + jmath::log10(k as f64)) - lp);
        }
        let gap = |g: &[f64]| g[0] - g[1..].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let gl = if gap(&indel) < gap(&snp) {
            &indel
        } else {
            &snp
        };
        let pl = crate::calling::genotype::to_pls(gl);
        let gq = crate::calling::genotype::calculate_gq_from_pls(&pl);
        let site = RefSite {
            pos,
            dp: used as u32,
            gq,
            ad: (used as u32 - alts, alts),
        };
        (site, pl)
    }

    /// Reads with indels, clips, short fragments and every quality, in all depths:
    /// both passes give what the pileup of each site gives, bit for bit.
    #[test]
    fn reads_one_by_one_add_up_to_the_pileup() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n) as i64
        };
        let (mut deep, mut wide, mut active) = (0, 0, 0);
        for round in 0..600 {
            let refs: Vec<u8> = (0..400).map(|_| b"ACGTN"[rnd(41) as usize / 10]).collect();
            let depth = [3, 30, 45, 120][round % 4];
            let mut reads: Vec<Read> = (0..rnd(depth) + 1)
                .map(|i| {
                    let mut cigar = Vec::new();
                    if rnd(5) == 0 {
                        cigar.push((Op::S, 1 + rnd(20) as u32));
                    }
                    cigar.push((Op::M, 1 + rnd(60) as u32));
                    for _ in 0..rnd(3) {
                        let op = [Op::I, Op::D][rnd(2) as usize];
                        cigar.push((op, 1 + rnd(4) as u32));
                        cigar.push(([Op::M, Op::Eq, Op::X][rnd(3) as usize], 1 + rnd(40) as u32));
                    }
                    if rnd(5) == 0 {
                        cigar.push((Op::S, 1 + rnd(20) as u32));
                    }
                    let start = 30 + rnd([40, 200][round / 4 % 2] as u64);
                    let mut seq = Vec::new();
                    let mut pos = start as usize;
                    for &(op, l) in &cigar {
                        for _ in 0..l {
                            if op.is_match() && rnd(12) > 0 {
                                seq.push(refs[pos]);
                            } else if op.consumes_read() {
                                seq.push(b"ACGTN"[rnd(5) as usize]);
                            }
                            pos += usize::from(op.consumes_ref());
                        }
                    }
                    let lowest = rnd(40) as u64;
                    let qual: Vec<u8> = (seq.iter())
                        .map(|_| (lowest as i64 + rnd(42 - lowest)) as u8)
                        .collect();
                    let paired = rnd(3) == 0;
                    Read {
                        name: vec![i as u8].into(),
                        flags: if paired {
                            flag::PAIRED | flag::MATE_REVERSE
                        } else {
                            0
                        },
                        start,
                        mapq: 60,
                        cigar: cigar.into(),
                        seq: seq.into(),
                        qual: qual.into(),
                        mate_start: start + rnd(50),
                        tlen: if paired { rnd(130) } else { 0 },
                        ..Read::default()
                    }
                })
                .collect();
            reads.sort_by_key(|r| r.start);
            let from = 30 + rnd(100);
            let to = from + 1 + rnd(250);
            let ploidy = [2, 1, 3, 6][rnd(4) as usize];
            let pile = Pileup::build(&reads, from, to);

            let args = RefModelArgs {
                indel_size: [10, 10, 3][rnd(3) as usize],
                deletion_qual: 30,
            };
            let mut skip: Vec<i64> = (0..rnd(4))
                .map(|_| from + rnd((to - from) as u64))
                .collect();
            skip.sort_unstable();
            let hap = (&refs[20..390], 20);
            let mut pls = Vec::new();
            let sites = ref_confidence(&reads, (from, to), hap, ploidy, &args, &skip, &mut pls);
            let mut cache = vec![None; reads.len()];
            let mut got = sites.iter().zip(pls.chunks_exact(ploidy + 1));
            for (pos, elems) in pile.covered().filter(|x| !skip.contains(&x.0)) {
                let (a, pl) = ref_confidence_at(elems, &reads, hap, pos, ploidy, &args, &mut cache);
                let (b, got) = got.next().unwrap();
                assert_eq!(
                    (a.pos, a.dp, a.gq, a.ad, &pl[..]),
                    (b.pos, b.dp, b.gq, b.ad, got)
                );
                deep += usize::from(elems.len() > MAX_INFORMATIVE + 1);
                wide += 1;
            }
            assert!(got.next().is_none());

            let min_bq = [10, 0, 1, 30][rnd(4) as usize];
            let span = &refs[from as usize..to as usize];
            let priors = AfPriors::default();
            let found = activity(&reads, (from, to), span, ploidy, (min_bq, 30), priors);
            let wanted: Vec<(i64, f64, u32)> = (pile.covered())
                .map(|(pos, elems)| {
                    let base = refs[pos as usize];
                    let (p, copies) = activity_at(elems, &reads, base, ploidy, min_bq, priors);
                    (pos, p, copies)
                })
                .filter(|x| x.1 > 0.0 || x.2 > 1)
                .collect();
            active += found.len();
            assert_eq!(found, wanted);
        }
        assert!(
            deep > 500 && wide > 10_000 && active > 1000,
            "{deep} {wide} {active}"
        );
    }

    /// Runs without activity are taken in one step; fed one locus at a time
    /// they are not, and the regions must be the same.
    #[test]
    fn quiet_runs_do_not_change_the_regions() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let mut active = 0;
        for _ in 0..200 {
            let len = 1 + rnd(6000) as usize;
            let (mut p, mut copies) = (vec![0.0; len], vec![1u32; len]);
            for _ in 0..rnd(12) {
                let at = rnd(len as u64) as usize;
                for i in at..len.min(at + 1 + rnd(400) as usize) {
                    if rnd(3) == 0 {
                        p[i] = rnd(1000) as f64 / 1000.0;
                        let most = if rnd(9) == 0 { 60 } else { 1 };
                        copies[i] = 1 + 2 * rnd(most) as u32;
                    }
                }
            }
            // Starts at a later locus, and maybe with a gap in between.
            let (s0, gap) = (rnd(300) as i64, if rnd(2) == 0 { 0 } else { 777 });
            let half = rnd(len as u64) as usize;
            let place = |i: usize| s0 + i as i64 + if i < half { 0 } else { gap };
            let contig = s0 + gap + len as i64 + rnd(200) as i64;
            let (mut runs, mut single) = (
                Partitioner::new(contig, RegionArgs::default()),
                Partitioner::new(contig, RegionArgs::default()),
            );
            runs.feed(&p[..half], &copies[..half], place(0));
            runs.feed(&p[half..], &copies[half..], place(half));
            for i in 0..len {
                single.feed(&p[i..=i], &copies[i..=i], place(i));
            }
            let key = |r: &Region| (r.start, r.end, r.padded_start, r.padded_end, r.active);
            let (a, b) = (runs.finish(), single.finish());
            active += a.iter().filter(|r| r.active).count();
            assert_eq!(
                a.iter().map(key).collect::<Vec<_>>(),
                b.iter().map(key).collect::<Vec<_>>()
            );
        }
        assert!(active > 100, "{active} active regions");
    }

    /// The mean here is exactly 16. As a running mean GATK gets
    /// 15.999999999999998, and counts 15.
    #[test]
    fn clipped_bases_are_averaged_as_gatk_does() {
        let reads: Vec<Read> = [8, 12, 36, 8]
            .iter()
            .map(|&n| Read {
                flags: flag::PAIRED,
                start: 100,
                mapq: 60,
                cigar: vec![(Op::S, n), (Op::M, 10)].into(),
                seq: vec![b'C'; n as usize + 10].into(),
                qual: vec![37; n as usize + 10].into(),
                ..Read::default()
            })
            .collect();
        let first = activity(&reads, (100, 101), b"A", 2, (10, 30), AfPriors::default());
        assert_eq!(first[0].2, 2 * 15 + 1);
    }

    /// Only covered positions are there, with the elements of all their reads.
    #[test]
    fn a_pileup_holds_the_covered_positions() {
        let read = |start, cigar: &[(Op, u32)]| Read {
            start,
            cigar: cigar.into(),
            seq: vec![b'C'; 10].into(),
            qual: vec![37; 10].into(),
            ..Read::default()
        };
        let reads = [
            read(95, &[(Op::M, 10)]),
            read(103, &[(Op::M, 5), (Op::N, 2), (Op::M, 5)]),
            read(140, &[(Op::M, 5), (Op::D, 1), (Op::M, 5)]),
            read(500, &[(Op::M, 10)]),
        ];
        let pile = Pileup::build(&reads, 100, 145);
        let depths: Vec<(i64, usize)> = pile.covered().map(|(p, e)| (p, e.len())).collect();
        let expected = (100..115).chain(140..145).map(|p| match p {
            103 | 104 => (p, 2),
            108 | 109 => (p, 0),
            _ => (p, 1),
        });
        assert_eq!(depths, expected.collect::<Vec<_>>());
        assert_eq!(Pileup::build::<Read>(&[], 0, 10).covered().count(), 0);
    }

    #[test]
    fn a_read_like_the_reference_rules_the_same_indels_out() {
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        let (mut quick, mut slow) = (IndelBits::default(), IndelBits::default());
        let mut open = 0;
        for _ in 0..20_000 {
            // Repeats leave indels open.
            let unit: Vec<u8> = (0..1 + rnd(4)).map(|_| b"ACGT"[rnd(4)]).collect();
            let from = rnd(80);
            let refs: Vec<u8> = (0..30 + rnd(120))
                .map(|i| match i < from || rnd(60) == 0 {
                    true if rnd(40) == 0 => b'N',
                    true => b"ACGT"[rnd(4)],
                    false => unit[i % unit.len()],
                })
                .collect();
            let start = rnd(refs.len());
            let clipped = rnd(6);
            let n = 1 + rnd(refs.len() - start);
            let mut seq: Vec<u8> = (0..clipped).map(|_| b"ACGT"[rnd(4)]).collect();
            seq.extend_from_slice(&refs[start..start + n]);
            // Some go on past the reference.
            if start + n == refs.len() {
                seq.extend((0..rnd(15)).map(|_| b"ACGT"[rnd(4)]));
            }
            let mut qual = vec![30; seq.len()];
            if rnd(10) == 0 {
                qual[rnd(seq.len())] = 0;
            }
            let mut cigar = vec![(Op::M, (seq.len() - clipped) as u32)];
            if clipped > 0 {
                cigar.insert(0, (Op::S, clipped as u32));
            }
            let r = Read {
                cigar: cigar.into(),
                seq: seq.into(),
                qual: qual.into(),
                ..Read::default()
            };
            let skipped = rnd(n);
            let (at, max) = ((&refs[..], start + skipped), 1 + rnd(12));
            quick.fill_with(&r, clipped + skipped, at, max, true);
            slow.fill_with(&r, clipped + skipped, at, max, false);
            assert_eq!(quick.bits, slow.bits);
            open += usize::from(slow.bits[clipped + skipped..].contains(&false));
        }
        assert!(open > 1000);
    }
}
