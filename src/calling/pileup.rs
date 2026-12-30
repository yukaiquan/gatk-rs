//! Pileups, activity profile, assembly-region partition and the reference
//! confidence model.
use super::genotype::{AfPriors, to_pls};
use super::jmath;
use super::read::{Op, Read};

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
    pub fn build(reads: &[Read], lo: i64, hi: i64) -> Self {
        let clip = |(a, b): (i64, i64)| (a.max(lo), b.min(hi));
        let spans: Vec<(i64, i64)> = reads.iter().map(|r| clip(r.pileup_span())).collect();
        let stretches = join_spans(&spans);
        let holder = |pos: i64| {
            let i = stretches.partition_point(|s| s.end <= pos);
            &stretches[i]
        };
        // Give each column its room at once: the reads whose span covers it
        // bound its elements.
        let covered = (stretches.last()).map_or(0, |s| s.column(s.end));
        let mut depth = vec![0i32; covered + 1];
        for &(a, b) in spans.iter().filter(|(a, b)| a < b) {
            let s = holder(a);
            depth[s.column(a)] += 1;
            depth[s.column(b)] -= 1;
        }
        let (mut d, mut total) = (0i32, 0usize);
        let mut columns: Vec<(usize, u32)> = depth[..covered]
            .iter()
            .map(|&x| {
                d += x;
                let start = total;
                total += d as usize;
                (start, 0)
            })
            .collect();
        let mut elems = vec![Elem::default(); total];
        let mut put = |column: usize, elem: Elem| {
            let (start, n) = &mut columns[column];
            elems[*start + *n as usize] = elem;
            *n += 1;
        };
        for (ri, r) in reads.iter().enumerate() {
            let (lo_r, hi_r) = spans[ri];
            if lo_r >= hi_r {
                continue;
            }
            let stretch = holder(lo_r);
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
    super::genotype::approx_log10_sum_log10(a, b)
}

/// Reference-vs-any genotype likelihoods (alt copy count 0..=ploidy).
/// Returns (log10 GLs, counted depth).
/// An observation is whether it is an alt, its quality, and whether it is a deletion.
pub fn ref_vs_any(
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
pub fn activity_at(
    elems: &[Elem],
    reads: &[Read],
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
            let clips = count_hq_soft_clips(&reads[e.read as usize], 28) as f64;
            mean += (clips - mean) / hq_n as f64;
        }
        (alt, q, del)
    });
    let (gl, _) = ref_vs_any(obs, ploidy.max(2), min_bq);
    let (ref_pc, snp_pc, _) = priors.pseudocounts();
    let p = super::activity::non_reference(&to_pls(&gl), ref_pc, snp_pc);
    if mean > 6.0 {
        let n = (mean as usize).min(1000);
        (p, (2 * n + 1) as u32)
    } else {
        (p, 1)
    }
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

    pub fn finish(mut self) -> Vec<Region> {
        if !self.list.is_empty() {
            self.pop(true);
        }
        self.out
    }
}

/// GATK `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne`: with an
/// I or D in the CIGAR, inserted and soft-clipped bases are skipped, deleted
/// bases become `-` with quality 0, and the arrays are sized to the
/// reference bases plus soft clips (so they end in zero bytes).
fn gatk_one_to_one(r: &Read) -> (Vec<u8>, Vec<u8>) {
    if !r.cigar.iter().any(|c| matches!(c.0, Op::I | Op::D)) {
        return (r.seq.clone(), r.qual.clone());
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
            for _ in 0..l {
                b[pad] = b'-';
                pad += 1;
            }
        }
    }
    (b, q)
}

/// htsjdk `Nucleotide` bit masks (IUPAC); anything else is 0.
fn nuc_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => 0,
    }
}

fn mismatch_not_gap(read: u8, refb: u8) -> bool {
    nuc_mask(read) & nuc_mask(refb) == 0 && read != b'-'
}

/// GATK `ReferenceConfidenceModel.readHasNoPlausibleIdealsOfSize` bitset for
/// one read, computed from the first site at which it is asked (the result
/// is cached per read for the rest of the region).
fn indel_bits(r: &Read, read_start: usize, refs: &[u8], ref_start: usize, max: usize) -> Vec<bool> {
    let (rs, fs, mx) = (read_start as i64, ref_start as i64, max as i64);
    let rlen = r.seq.len() as i64;
    let mut bits = vec![false; r.seq.len().max(1) + max + 2];
    if rlen - rs < mx || refs.len() as i64 - fs < mx {
        return bits;
    }
    let secondary = rlen - mx;
    let (rb, rq) = gatk_one_to_one(r);
    let rbl = rb.len() as i64;
    if bits.len() < rb.len() + max + 2 {
        bits.resize(rb.len() + max + 2, false);
    }
    if rbl - rs <= mx {
        return bits;
    }
    let refl = refs.len() as i64;
    let (last, ref_shorter) = if rbl < refl - fs + rs + 1 {
        (rbl - mx, false)
    } else {
        (refl - fs + rs - mx + 1, true)
    };
    // Baseline mismatch sums.
    let n = (rbl - rs).min(refl - fs) as usize;
    let mut base = vec![0i64; n];
    let mut sum = 0i64;
    for i in (0..n).rev() {
        if mismatch_not_gap(rb[read_start + i], refs[ref_start + i]) {
            sum += i64::from(rq[read_start + i]);
        }
        base[i] = sum;
    }
    let global = base.first().copied().unwrap_or(0);
    for size in 1..=mx {
        for ins in [false, true] {
            let il = if ins { size } else { 0 };
            let dl = if ins { 0 } else { size };
            let nc = (rbl - rs - il).min(refl - fs - dl);
            let mut ro = nc + il - 1;
            let mut fo = nc + dl - 1;
            let mut q = 0i64;
            while ro >= 0 && fo >= 0 {
                let rbase = rb[(rs + ro) as usize];
                let fbase = refs[(fs + fo) as usize];
                if mismatch_not_gap(rbase, fbase) {
                    q += i64::from(rq[(rs + ro) as usize]);
                    if q > global {
                        break;
                    }
                }
                let site = ro.min(fo);
                if rb[(rs + site) as usize] != b'-'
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
    let flip_to = if last <= secondary {
        last
    } else {
        secondary + 1
    };
    for b in bits.iter_mut().take(flip_to.max(0) as usize) {
        *b = !*b;
    }
    if last <= secondary && ref_shorter && last >= 1 {
        bits[(last - 1) as usize] = false;
    }
    bits
}

#[derive(Clone)]
pub struct RefSite {
    pub pos: i64,
    pub dp: u32,
    pub pl: Vec<i32>,
    pub gq: i32,
    /// Reads matching the reference base and reads that do not.
    pub ad: (u32, u32),
}

impl RefSite {
    /// The site of a position without reads; only `pos` differs between them.
    pub fn bare(ploidy: usize) -> Self {
        let args = RefModelArgs::default();
        ref_confidence(&[], &[], (b"N", 0), 0, ploidy, &args, &mut [])
    }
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

/// Reference confidence at `pos` (GATK ReferenceConfidenceModel).
/// `refs` holds reference bases from `ref_lo`.
pub fn ref_confidence(
    elems: &[Elem],
    reads: &[Read],
    (refs, ref_lo): (&[u8], i64),
    pos: i64,
    ploidy: usize,
    args: &RefModelArgs,
    cache: &mut [Option<Vec<bool>>],
) -> RefSite {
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
        let bits = cache[ri].get_or_insert_with(|| indel_bits(r, off, refs, fs, args.indel_size));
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
    let pl = super::genotype::to_pls(gl);
    let gq = super::genotype::calculate_gq_from_pls(&pl);
    RefSite {
        pos,
        dp: used as u32,
        pl,
        gq,
        ad: (used as u32 - alts, alts),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::read::flag;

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
                cigar: vec![(Op::S, n), (Op::M, 10)],
                seq: vec![b'C'; n as usize + 10],
                qual: vec![37; n as usize + 10],
                ..Read::default()
            })
            .collect();
        let pile = Pileup::build(&reads, 100, 110);
        let (_, first) = pile.covered().next().unwrap();
        let (_, copies) = activity_at(first, &reads, b'A', 2, 10, AfPriors::default());
        assert_eq!(copies, 2 * 15 + 1);
    }

    /// Only covered positions are there, with the elements of all their reads.
    #[test]
    fn a_pileup_holds_the_covered_positions() {
        let read = |start, cigar: &[(Op, u32)]| Read {
            start,
            cigar: cigar.to_vec(),
            seq: vec![b'C'; 10],
            qual: vec![37; 10],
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
        assert_eq!(Pileup::build(&[], 0, 10).covered().count(), 0);
    }
}
