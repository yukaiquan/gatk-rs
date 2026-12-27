//! Calling one active assembly region: assembly, PairHMM likelihoods,
//! per-site allele marginalization, genotyping and GVCF annotations.
use super::align::{self, Event};
use super::genotype::{self, AfPriors, AlleleKind};
use super::gkl::GklPairHmm;
use super::pileup::Region;
use super::read::{Op, Read, flag};
use super::realign;
use super::{cmath, jmath};
use super::{gsw, rta};

#[derive(Clone)]
pub struct CallConfig {
    pub ploidy: usize,
    pub priors: AfPriors,
    /// Bases below this quality are left out of the assembly.
    pub min_base_quality: u8,
    pub max_alt_alleles: usize,
}
impl Default for CallConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            priors: AfPriors::default(),
            min_base_quality: 10,
            max_alt_alleles: 6,
        }
    }
}

/// One GVCF variant record (single sample).
#[derive(Clone, Debug)]
pub struct VarRecord {
    pub pos: i64,
    pub ref_allele: Vec<u8>,
    /// Alternate alleles excluding <NON_REF>; "*" is the spanning deletion.
    pub alts: Vec<Vec<u8>>,
    pub qual: f64,
    pub info: Vec<(String, String)>,
    pub gt: Vec<usize>,
    /// Allele depths for REF, ALTs and <NON_REF>.
    pub ad: Vec<u32>,
    pub dp: u32,
    pub gq: i32,
    pub pl: Vec<i32>,
    pub sb: [u32; 4],
    /// Physical phasing (GATK `phaseCalls`): when set, `gt` is in phased
    /// order and the record carries PGT/PID/PS.
    pub phase: Option<Phase>,
}

/// Physical phasing fields of one record.
#[derive(Clone, Debug)]
pub struct Phase {
    pub pgt: &'static str,
    pub pid: String,
    pub ps: i64,
}

/// Haplotype sets of one call, for physical phasing.
struct PhaseHaps {
    /// Haplotypes mapped to any output allele of the call.
    called: Vec<usize>,
    /// Haplotypes carrying the call's one site-specific alternate allele
    /// (empty when the call has none or several).
    with_alt: Vec<usize>,
}

struct Hap {
    seq: Vec<u8>,
    events: Vec<Event>,
    cigar: align::Cigar,
    /// Path score in the assembly graph ([`rta::AsmHap::score`]).
    score: f64,
}

/// GATK 4.7 `ReadPosRankSumTest`: `isUsableRead` (soft-clipped span
/// overlaps `[vc_start, vc_end + 1]`) and `getReadPosition`, which locates
/// the site from the soft-clipped start (soft clips consume reference) and
/// counts the hard-clipped bases on both sides.
fn read_position(r: &Read, vc_start: i64, vc_end: i64) -> Option<f64> {
    let lead_s = r.leading_soft_clip() as i64;
    let trail_s = r.trailing_soft_clip() as i64;
    let soft_start = r.start - lead_s;
    let soft_end = r.end() - 1 + trail_s;
    if soft_start > vc_end + 1 || soft_end < vc_start {
        return None;
    }
    if r.start == vc_end + 1 && r.cigar.iter().find(|c| c.0 != Op::S).map(|c| c.0) == Some(Op::I) {
        return Some(0.0);
    }
    if vc_start < soft_start {
        return None;
    }
    let (mut rd, mut rf) = (0usize, soft_start);
    let mut off = None;
    for &(o, l) in &r.cigar {
        let (frd, frf) = (rd, rf);
        if o.consumes_read() {
            rd += l as usize;
        }
        if o.consumes_ref() || o == Op::S {
            rf += i64::from(l);
        }
        if frf <= vc_start && vc_start < rf {
            off = Some(
                frd + if o.consumes_read() {
                    (vc_start - frf) as usize
                } else {
                    0
                },
            );
            break;
        }
    }
    let off = off? as i64;
    let left = i64::from(r.hard_left) + off;
    let right = r.seq.len() as i64 - 1 - off + i64::from(r.hard_right);
    Some(left.min(right) as f64)
}

/// GATK `MannWhitneyU.test(alt, ref, FIRST_DOMINATES).getZ()`: ranks are
/// Java floats; with fewer than 10 values on both sides the exact
/// permutation p-value is turned into a z-score through the inverse normal
/// CDF (commons-math `Erf.erfInv`).
fn mann_whitney_z(alt: &[f64], refs: &[f64]) -> Option<f64> {
    let (n1, n2) = (alt.len(), refs.len());
    if n1 == 0 || n2 == 0 {
        return None;
    }
    let mut s1 = alt.to_vec();
    let mut s2 = refs.to_vec();
    s1.sort_by(|a, b| a.partial_cmp(b).unwrap());
    s2.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = n1 + n2;
    let mut vals = Vec::with_capacity(n);
    let mut series = Vec::with_capacity(n);
    let mut rank: Vec<f32> = Vec::with_capacity(n);
    let (mut i, mut j) = (0, 0);
    while vals.len() < n {
        let r = (vals.len() + 1) as f32;
        if i >= n1 {
            vals.push(s2[j]);
            series.push(2u8);
            j += 1;
        } else if j >= n2 || s1[i] <= s2[j] {
            vals.push(s1[i]);
            series.push(1);
            i += 1;
        } else {
            vals.push(s2[j]);
            series.push(2);
            j += 1;
        }
        rank.push(r);
    }
    let mut ties: Vec<usize> = Vec::new();
    let mut k = 0;
    while k < n {
        let mut r = rank[k];
        let mut count = 1;
        let mut m = k + 1;
        while m < n && vals[m] == vals[k] {
            r += rank[m];
            count += 1;
            m += 1;
        }
        if count > 1 {
            r /= count as f32;
            for x in &mut rank[k..k + count] {
                *x = r;
            }
            ties.push(count);
        }
        k += count;
    }
    let nties: f64 = ties
        .iter()
        .filter(|&&c| c != n)
        .map(|&c| jmath::pow(c as f64, 3.0) - c as f64)
        .sum();
    let mut r1: f32 = 0.0;
    for (r, &sr) in rank.iter().zip(&series) {
        if sr == 1 {
            r1 += *r;
        }
    }
    let u = f64::from(r1) - ((n1 * (n1 + 1)) as f64 / 2.0);
    let z = if n1 >= 10 || n2 >= 10 {
        let m = (n1 * n2) as f64 / 2.0;
        let correction = if nties == 0.0 { 0.0 } else { -0.5 };
        let sigma = (((n1 * n2) as f64 / 12.0)
            * ((n1 + n2 + 1) as f64 - nties / ((n1 + n2) * (n1 + n2 - 1)) as f64))
            .sqrt();
        (u - m - correction) / sigma
    } else {
        let p = permutation_p(&rank, n1, u);
        cmath::norm_inv(p)
    };
    if z.is_nan() { None } else { Some(z) }
}

/// GATK `MannWhitneyU.permutationTest`: over every assignment of n1 of the
/// ranks to the first series, the share with a smaller U, ties counted half.
fn permutation_p(rank: &[f32], n1: usize, u: f64) -> f64 {
    let n = rank.len();
    let base = (n1 * (n1 + 1)) as f64 / 2.0;
    let mut hist: std::collections::BTreeMap<i64, u64> = std::collections::BTreeMap::new();
    let mut pick: Vec<usize> = (0..n1).collect();
    let mut total = 0u64;
    loop {
        let mut sum = 0.0f64;
        for &p in &pick {
            sum += f64::from(rank[p]);
        }
        let key = (2.0 * (sum - base) + 0.5).floor() as i64;
        *hist.entry(key).or_insert(0) += 1;
        total += 1;
        // Next combination in lexicographic order.
        let mut i = n1 as isize - 1;
        while i >= 0 && pick[i as usize] == n - n1 + i as usize {
            i -= 1;
        }
        if i < 0 {
            break;
        }
        let i = i as usize;
        pick[i] += 1;
        for k in i + 1..n1 {
            pick[k] = pick[k - 1] + 1;
        }
    }
    let tkey = (2.0 * u + 0.5).floor() as i64;
    let mut smaller = *hist.get(&tkey).unwrap_or(&0) as f64 / 2.0;
    for (&k, &c) in &hist {
        if k < tkey {
            smaller += c as f64;
        }
    }
    smaller / total as f64
}

pub fn read_index_at(r: &Read, pos: i64) -> Option<usize> {
    let mut rp = r.start;
    let mut q = 0usize;
    for &(o, l) in &r.cigar {
        let l = l as usize;
        match o {
            Op::M | Op::Eq | Op::X => {
                if pos >= rp && pos < rp + l as i64 {
                    return Some(q + (pos - rp) as usize);
                }
                rp += l as i64;
                q += l;
            }
            Op::D | Op::N => {
                if pos >= rp && pos < rp + l as i64 {
                    return None;
                }
                rp += l as i64;
            }
            Op::I | Op::S => q += l,
            _ => {}
        }
    }
    None
}

fn fmt_rank(z: f64) -> String {
    if z.is_infinite() {
        return if z > 0.0 {
            "Infinity".into()
        } else {
            "-Infinity".into()
        };
    }
    // Java's %.3f keeps the sign of a value that rounds to zero.
    java_fixed(z, 3)
}

/// Java's `%.Nf`: rounds the shortest decimal form of the double half-up.
pub fn java_fixed(d: f64, prec: usize) -> String {
    let neg = d.is_sign_negative();
    let s = format!("{}", d.abs());
    let (ip, fp) = s.split_once('.').unwrap_or((s.as_str(), ""));
    if s.contains('e') {
        return format!("{d:.prec$}");
    }
    let mut digits: Vec<u8> = ip
        .bytes()
        .chain(fp.bytes().chain(std::iter::repeat(b'0')).take(prec))
        .collect();
    let round_up = fp.as_bytes().get(prec).is_some_and(|&c| c >= b'5');
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, b'1');
                break;
            }
            i -= 1;
            if digits[i] == b'9' {
                digits[i] = b'0';
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let n = digits.len();
    let int_part = std::str::from_utf8(&digits[..n - prec]).unwrap();
    let body = if prec == 0 {
        int_part.to_string()
    } else {
        format!(
            "{int_part}.{}",
            std::str::from_utf8(&digits[n - prec..]).unwrap()
        )
    };
    // Java's %.Nf keeps the sign even when the digits round to zero.
    if neg { format!("-{body}") } else { body }
}

/// htsjdk `VCFEncoder.formatVCFDouble`.
pub fn format_vcf_double(d: f64) -> String {
    if d.is_nan() {
        return "NaN".to_string();
    }
    if d.is_infinite() {
        return if d > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 {
                java_sci(d, 3)
            } else {
                // htsjdk prints values this close to zero, -0.0 included, as 0.00.
                "0.00".to_string()
            }
        } else {
            java_fixed(d, 3)
        }
    } else {
        java_fixed(d, 2)
    }
}

/// Java's `%.Ne`: rounds the shortest decimal form of the double half-up,
/// with at least two exponent digits.
pub fn java_sci(d: f64, prec: usize) -> String {
    let sign = if d.is_sign_negative() { "-" } else { "" };
    if d == 0.0 {
        return format!("{sign}0.{}e+00", "0".repeat(prec));
    }
    let s = format!("{:e}", d.abs());
    let (m, e) = s.split_once('e').unwrap();
    let mut exp: i32 = e.parse().unwrap();
    let mut digits: Vec<u8> = m.bytes().filter(|c| c.is_ascii_digit()).collect();
    if digits.len() > prec + 1 {
        let up = digits[prec + 1] >= b'5';
        digits.truncate(prec + 1);
        if up {
            let mut i = digits.len();
            loop {
                if i == 0 {
                    digits.insert(0, b'1');
                    digits.pop();
                    exp += 1;
                    break;
                }
                i -= 1;
                if digits[i] == b'9' {
                    digits[i] = b'0';
                } else {
                    digits[i] += 1;
                    break;
                }
            }
        }
    }
    while digits.len() < prec + 1 {
        digits.push(b'0');
    }
    let head = digits[0] as char;
    let tail = std::str::from_utf8(&digits[1..]).unwrap();
    let body = if prec == 0 {
        format!("{head}")
    } else {
        format!("{head}.{tail}")
    };
    format!(
        "{sign}{body}e{}{:02}",
        if exp < 0 { "-" } else { "+" },
        exp.abs()
    )
}

fn hmm_inputs(r: &Read) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
    let bases: Vec<u8> = r
        .seq
        .iter()
        .map(|&b| match b.to_ascii_uppercase() {
            x @ (b'A' | b'C' | b'G' | b'T') => x,
            _ => b'N',
        })
        .collect();
    let quals: Vec<u8> = r
        .qual
        .iter()
        .map(|&q| {
            let q = q.min(r.mapq);
            if q < 18 { 6 } else { q }
        })
        .collect();
    let n = bases.len();
    let (ins, del) = super::pcr_error::adjust(
        &bases,
        &vec![45; n],
        &vec![45; n],
        super::pcr_error::Model::Conservative,
    )
    .unwrap_or((vec![45; n], vec![45; n]));
    (bases, quals, ins, del)
}

/// commons-math `Median` (Percentile 50, LEGACY estimation).
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return v[0];
    }
    let pos = 50.0 * (n as f64 + 1.0) / 100.0;
    let fpos = pos.floor();
    let dif = pos - fpos;
    if pos < 1.0 {
        return v[0];
    }
    if pos >= n as f64 {
        return v[n - 1];
    }
    let i = fpos as usize;
    let (lower, upper) = (v[i - 1], v[i]);
    lower + dif * (upper - lower)
}

/// Result of calling one active region.
#[derive(Default)]
pub struct CallResult {
    pub records: Vec<VarRecord>,
    /// Variant span [start, end) inside the region when calls were made.
    pub span: Option<(i64, i64)>,
    /// Reads used for genotyping (clipped to the genotyping window); used for
    /// the reference model inside `span`.
    pub reads: Vec<Read>,
    /// Trimmed padded window [start, end): the reference haplotype span.
    pub window: (i64, i64),
}

/// Call variants in an active region. `reads` are finalized reads (sorted by
/// start) with their mapping qualities; `refs` holds the reference from `ref_lo`.
pub fn call_region(
    region: &Region,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    cfg: &CallConfig,
    upstream: &mut Vec<(i64, i64)>,
) -> CallResult {
    let none = CallResult::default;
    let (ps, pe) = (region.padded_start, region.padded_end);
    let wref = &refs[(ps - ref_lo) as usize..(pe - ref_lo) as usize];
    // Region reads clipped to the padded span, in GATK's coordinate order;
    // remember their source index.
    let mut rreads: Vec<(Read, usize)> = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        if r.start >= pe {
            break;
        }
        if r.end() <= ps {
            continue;
        }
        let mut c = r.clone();
        if c.clip_to(ps, pe) {
            rreads.push((c, i));
        }
    }
    if rreads.is_empty() {
        return none();
    }
    rreads.sort_by(|a, b| read_coordinate_cmp(&a.0, &b.0));
    // Assembly sees the reads with soft clips removed.
    let asm_in: Vec<(&[u8], &[u8])> = rreads
        .iter()
        .map(|(r, _)| {
            let a = r.leading_soft_clip();
            let b = r.seq.len() - r.trailing_soft_clip();
            (&r.seq[a..b], &r.qual[a..b])
        })
        .collect();
    let haps = rta::assemble(wref, &asm_in, cfg.min_base_quality);
    if haps.len() < 2 {
        return none();
    }
    // AssemblyRegionTrimmer.trim over the events of all haplotypes.
    let Some((min_p, max_e, tw0, tw1)) = trim_span(region, wref, ps, pe, &haps) else {
        return none();
    };
    let tref = &refs[(tw0 - ref_lo) as usize..(tw1 - ref_lo) as usize];
    // AssemblyResultSet.trimTo: trim each haplotype (bases and CIGAR) to the
    // padded variant span, merge equal ones, sort by length then bases.
    let ref_k = haps.len() - 1;
    let mut trimmed: Vec<(Vec<u8>, align::Cigar, bool, f64)> = Vec::new();
    for (k, h) in haps.iter().enumerate() {
        let Some((tb, tc)) = trim_haplotype(
            &h.seq,
            &h.cigar,
            (tw0 - ps) as usize,
            (tw1 - ps) as usize - 1,
        ) else {
            if k == ref_k {
                return none();
            }
            continue;
        };
        match trimmed.iter_mut().find(|t| t.0 == tb) {
            Some(t) => {
                if k == ref_k {
                    t.1 = tc;
                    t.2 = true;
                    t.3 = h.score;
                }
            }
            None => trimmed.push((tb, tc, k == ref_k, h.score)),
        }
    }
    trimmed.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
    let ref_idx = trimmed.iter().position(|t| t.2).unwrap();
    let thaps: Vec<Hap> = trimmed
        .into_iter()
        .map(|(seq, cigar, _, score)| Hap {
            events: align::events(&cigar, tref, &seq),
            seq,
            cigar,
            score,
        })
        .collect();
    if thaps.len() < 2 {
        return none();
    }
    // Reads clipped to the window.
    let mut greads: Vec<(Read, usize)> = Vec::new();
    let mut aside: Vec<Read> = Vec::new();
    for (r, src) in rreads {
        let mut c = r;
        // GATK drops stubs shorter than 10 bases, and sets reads whose mate
        // maps to another contig aside: they count in DP and RAW_MQandDP.
        if c.clip_to(tw0, tw1) && c.seq.len() - c.leading_soft_clip() - c.trailing_soft_clip() >= 10
        {
            if c.mapq >= 20 && !c.mate_elsewhere() {
                greads.push((c, src));
            } else {
                aside.push(c);
            }
        }
    }
    // Likelihoods. Haplotypes are visited in sorted order so the PairHMM can
    // reuse the columns of a shared prefix.
    let mut hap_order: Vec<usize> = (0..thaps.len()).collect();
    hap_order.sort_by(|&a, &b| {
        (thaps[a].seq.len(), &thaps[a].seq).cmp(&(thaps[b].seq.len(), &thaps[b].seq))
    });
    let mut hmm = GklPairHmm::new();
    let mut lk: Vec<Vec<f64>> = Vec::with_capacity(greads.len());
    let mut keep: Vec<bool> = Vec::with_capacity(greads.len());
    for (r, _) in &greads {
        let (b, q, ins, del) = hmm_inputs(r);
        let gcp = vec![10u8; b.len()];
        hmm.load_read(&b, &q, &ins, &del, &gcp);
        let mut row = vec![0.0; thaps.len()];
        for &h in &hap_order {
            row[h] = hmm.log10_likelihood(&thaps[h].seq);
        }
        let best = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // GATK filterPoorlyModeledEvidence: at most 2 expected errors (capped).
        let min_true = (r.seq.len() as f64 * 0.02).ceil().min(2.0) * -4.0;
        keep.push(best >= min_true);
        for v in &mut row {
            if *v < best - 4.5 {
                *v = best - 4.5;
            }
        }
        lk.push(row);
    }
    // Realign reads to the reference through their best haplotype, breaking
    // near-ties by GATK's HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY.
    for (ri, (r, _)) in greads.iter_mut().enumerate() {
        if !keep[ri] {
            continue;
        }
        let row = &lk[ri];
        let prio: Vec<f64> = (0..thaps.len())
            .map(|h| f64::from(u8::from(h == ref_idx)) + (1.0 - thaps[h].cigar.len() as f64))
            .collect();
        let best = search_best_allele(row, &prio);
        *r = realign::realign(r, &thaps[best].seq, &thaps[best].cigar, tref, tw0);
    }
    // Sites.
    let mut starts: Vec<usize> = thaps
        .iter()
        .flat_map(|h| h.events.iter().map(|e| e.pos))
        .filter(|&p| {
            let c = tw0 + p as i64;
            c >= region.start && c < region.end
        })
        .collect();
    starts.sort_unstable();
    starts.dedup();
    let mut out = Vec::new();
    let mut phase_haps = Vec::new();
    let vs0 = min_p;
    let vs1 = max_e;
    for p in starts {
        if let Some((rec, ph)) = genotype_site(
            p, tw0, tref, &thaps, &greads, &lk, &keep, &aside, cfg, upstream,
        ) {
            out.push(rec);
            phase_haps.push(ph);
        }
    }
    // GATK containsCalls: without a called genotype the region is written as
    // reference, whatever was found.
    if out.iter().all(|r| r.gt.is_empty()) {
        return none();
    }
    if cfg.ploidy == 2 {
        phase_calls(&mut out, &phase_haps);
    }
    let mut rc_reads: Vec<Read> = greads
        .into_iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|((r, _), _)| r)
        .collect();
    // GATK re-sorts the realigned reads before building pileups.
    rc_reads.sort_by(read_coordinate_cmp);
    CallResult {
        records: out,
        span: Some((vs0, vs1)),
        reads: rc_reads,
        window: (tw0, tw1),
    }
}

/// GATK ReadCoordinateComparator (single contig).
pub fn read_coordinate_cmp(a: &Read, b: &Read) -> std::cmp::Ordering {
    a.start
        .cmp(&b.start)
        .then_with(|| a.is_reverse().cmp(&b.is_reverse()))
        .then_with(|| a.name.cmp(&b.name))
        .then_with(|| a.flags.cmp(&b.flags))
        .then_with(|| a.mapq.cmp(&b.mapq))
        .then_with(|| {
            let paired = a.flags & flag::PAIRED != 0 && b.flags & flag::PAIRED != 0;
            if !paired {
                return std::cmp::Ordering::Equal;
            }
            let mt = |r: &Read| r.mate_tid.map_or(-1, |t| t as i64);
            mt(a)
                .cmp(&mt(b))
                .then_with(|| a.mate_start.cmp(&b.mate_start))
        })
        .then_with(|| a.tlen.cmp(&b.tlen))
}

/// GATK `AssemblyRegionTrimmer.trim`: returns the variant span start and
/// end (0-based, half-open on the end) and the padded variant span.
fn trim_span(
    region: &Region,
    wref: &[u8],
    ps: i64,
    pe: i64,
    haps: &[rta::AsmHap],
) -> Option<(i64, i64, i64, i64)> {
    let mut evs: Vec<(i64, i64, Vec<u8>, Vec<u8>)> = Vec::new();
    for h in haps {
        for e in align::events(&h.cigar, wref, &h.seq) {
            let s = ps + e.pos as i64;
            let end = s + e.ref_allele.len() as i64 - 1;
            if s < region.end && end >= region.start {
                evs.push((s, end, e.ref_allele, e.alt_allele));
            }
        }
    }
    if evs.is_empty() {
        return None;
    }
    let mut min_start = evs.iter().map(|e| e.0).min().unwrap();
    let mut max_end = evs.iter().map(|e| e.1).max().unwrap();
    let vs0 = min_start.max(region.start);
    let vs1 = max_end.min(region.end - 1) + 1;
    for (s, end, r, a) in &evs {
        let mut pad: i64 = 20;
        if r.len() != a.len() {
            pad = 75;
            let start_index = (s - ps + 1) as usize;
            if start_index <= wref.len()
                && let Some((counts, unit)) = tandem_repeat_units(r, a, &wref[start_index..])
            {
                pad = 75 + counts.iter().copied().max().unwrap_or(0) * unit as i64;
            }
        }
        min_start = min_start.min((s - pad).max(0));
        max_end = max_end.max(end + pad);
    }
    let tw0 = min_start.max(ps);
    let tw1 = (max_end + 1).min(pe);
    Some((vs0, vs1, tw0, tw1))
}

/// GATK `GATKVariantContextUtils.findRepeatedSubstring`.
fn find_repeated_substring(b: &[u8]) -> usize {
    let mut rep = 1;
    while rep <= b.len() {
        let unit = &b[..rep];
        let mut all = true;
        let mut start = rep;
        while start < b.len() {
            // Arrays.copyOfRange pads past the end with zero bytes.
            if start + rep > b.len() || b[start..start + rep] != *unit {
                all = false;
                break;
            }
            start += rep;
        }
        if all {
            return rep;
        }
        rep += 1;
    }
    rep
}

/// GATK `findNumberOfRepetitions` with leading repeats.
fn leading_repeats(unit: &[u8], test: &[u8]) -> i64 {
    if test.is_empty() || test.len() < unit.len() {
        return 0;
    }
    let mut n = 0;
    let mut start = 0;
    while start + unit.len() <= test.len() {
        if test[start..start + unit.len()] == *unit {
            n += 1;
        } else {
            return n;
        }
        start += unit.len();
    }
    n
}

/// GATK `getNumTandemRepeatUnits` for one indel event: the repeat counts
/// (reference, alternate) and the unit length, or `None`.
fn tandem_repeat_units(r: &[u8], a: &[u8], remaining: &[u8]) -> Option<(Vec<i64>, usize)> {
    if r.len() == a.len() {
        return None;
    }
    let rb = &r[1..];
    let ab = &a[1..];
    let long_b = if ab.len() > rb.len() { ab } else { rb };
    let ul = find_repeated_substring(long_b);
    let unit: Vec<u8> = (0..ul)
        .map(|i| long_b.get(i).copied().unwrap_or(0))
        .collect();
    let in_ref = leading_repeats(&unit, rb);
    let cat = |x: &[u8]| {
        let mut v = x.to_vec();
        v.extend_from_slice(remaining);
        v
    };
    let c0 = leading_repeats(&unit, &cat(rb)) - in_ref;
    let c1 = leading_repeats(&unit, &cat(ab)) - in_ref;
    if c0 == 0 || c1 == 0 {
        return None;
    }
    Some((vec![c0, c1], unit.len()))
}

/// GATK `Haplotype.trim`: bases and CIGAR covering reference offsets
/// `new_start..=new_stop` (relative to the haplotype's reference window).
fn trim_haplotype(
    bases: &[u8],
    cigar: &align::Cigar,
    new_start: usize,
    new_stop: usize,
) -> Option<(Vec<u8>, align::Cigar)> {
    // AlignmentUtils.getBasesCoveringRefInterval
    let (mut rp, mut bp) = (0usize, 0usize);
    let (mut bs, mut be): (Option<usize>, Option<usize>) = (None, None);
    'outer: for &(op, n) in cigar {
        match op {
            Op::I => bp += n as usize,
            Op::M | Op::X | Op::Eq => {
                for _ in 0..n {
                    if rp == new_start {
                        bs = Some(bp);
                    }
                    if rp == new_stop {
                        be = Some(bp);
                        break 'outer;
                    }
                    rp += 1;
                    bp += 1;
                }
            }
            Op::D => {
                for _ in 0..n {
                    if rp == new_stop || rp == new_start {
                        return None;
                    }
                    rp += 1;
                }
            }
            _ => return None,
        }
    }
    let (bs, be) = (bs?, be?);
    let nb = bases[bs..=be].to_vec();
    if nb.is_empty() {
        return None;
    }
    let (nc, _, _) = gsw::trim_cigar_by_reference(cigar, new_start, new_stop);
    if nc.is_empty() {
        return None;
    }
    let lead_ins = !nc[0].0.consumes_ref();
    let trail_ins = !nc[nc.len() - 1].0.consumes_ref();
    let first = usize::from(lead_ins);
    let last = nc.len() - usize::from(trail_ins);
    if last <= first {
        return None;
    }
    let out = if lead_ins || trail_ins {
        let mut b = gsw::CigarBuilder::keep_end_deletions();
        for &(o, n) in &nc[first..last] {
            b.add(o, n);
        }
        b.make().0
    } else {
        nc
    };
    Some((nb, out))
}

#[allow(clippy::too_many_arguments)]
fn genotype_site(
    p: usize,
    tw0: i64,
    tref: &[u8],
    haps: &[Hap],
    greads: &[(Read, usize)],
    lk: &[Vec<f64>],
    keep: &[bool],
    aside: &[Read],
    cfg: &CallConfig,
    upstream: &mut Vec<(i64, i64)>,
) -> Option<(VarRecord, PhaseHaps)> {
    // Merge alleles starting at p.
    let at: Vec<Option<&Event>> = haps
        .iter()
        .map(|h| h.events.iter().find(|e| e.pos == p))
        .collect();
    let ref_len = at.iter().flatten().map(|e| e.ref_allele.len()).max()?;
    let ref_allele = tref[p..p + ref_len].to_vec();
    let mut alleles: Vec<Vec<u8>> = vec![ref_allele.clone()];
    let mut hap_allele: Vec<Option<usize>> = vec![None; haps.len()];
    // GATK `getVariantsFromActiveHaplotypes` visits haplotypes sorted by
    // length, then bases, and adds each event overlapping p the first time
    // it is seen; an upstream deletion spanning p becomes "*" in that same
    // pass, so "*" takes its place among the alt alleles in haplotype order.
    let mut order: Vec<usize> = (0..haps.len()).collect();
    order.sort_by(|&a, &b| {
        haps[a]
            .seq
            .len()
            .cmp(&haps[b].seq.len())
            .then_with(|| haps[a].seq.cmp(&haps[b].seq))
    });
    let mut span_idx = None;
    for &h in &order {
        if let Some(e) = at[h] {
            let mut a = e.alt_allele.clone();
            a.extend_from_slice(&ref_allele[e.ref_allele.len()..]);
            let idx = match alleles.iter().position(|x| *x == a) {
                Some(i) => i,
                None => {
                    alleles.push(a);
                    alleles.len() - 1
                }
            };
            hap_allele[h] = Some(idx);
        } else if haps[h]
            .events
            .iter()
            .any(|e| e.is_deletion() && e.pos < p && e.ref_end() > p)
        {
            let i = *span_idx.get_or_insert_with(|| {
                alleles.push(b"*".to_vec());
                alleles.len() - 1
            });
            hap_allele[h] = Some(i);
        } else {
            hap_allele[h] = Some(0);
        }
    }
    if alleles.len() < 2 || (alleles.len() == 2 && span_idx.is_some()) {
        return None;
    }
    let merged_alleles = alleles.len();
    prune_alleles(&mut alleles, &mut hap_allele, haps, cfg.ploidy);
    let pos = tw0 + p as i64;
    let lo = pos - 2;
    let hi = pos + ref_len as i64 + 2;
    let na = alleles.len();
    // Marginal read likelihoods per allele.
    let mut rl: Vec<Vec<f64>> = Vec::new();
    let mut rsrc: Vec<usize> = Vec::new();
    for (ri, (r, _)) in greads.iter().enumerate() {
        if !keep[ri] || r.end() <= lo || r.start >= hi {
            continue;
        }
        let mut v = vec![f64::NEG_INFINITY; na];
        for (h, a) in hap_allele.iter().enumerate() {
            if let Some(a) = *a {
                v[a] = v[a].max(lk[ri][h]);
            }
        }
        rl.push(v);
        rsrc.push(ri);
    }
    let kinds_of = |alleles: &[Vec<u8>]| -> Vec<AlleleKind> {
        let mut k: Vec<AlleleKind> = alleles
            .iter()
            .enumerate()
            .map(|(i, a)| {
                if i == 0 {
                    AlleleKind::Ref
                } else if a == b"*" {
                    AlleleKind::SpanDel
                } else if a.len() == ref_len {
                    AlleleKind::Snp
                } else {
                    AlleleKind::Indel
                }
            })
            .collect();
        k.push(AlleleKind::NonRef);
        k
    };
    // NON_REF likelihood per read (GATK updateNonRefAlleleLikelihoods): the
    // median of the concrete likelihoods strictly below the best; the best
    // itself when there are none (with two or more concrete alleles).
    for v in &mut rl {
        let best = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut rest: Vec<f64> = v
            .iter()
            .copied()
            .filter(|&x| x < best && !x.is_nan())
            .collect();
        let nr = median(&mut rest);
        v.push(if !nr.is_nan() {
            nr
        } else if na <= 1 {
            f64::NAN
        } else {
            best
        });
    }
    let ploidy = cfg.ploidy;
    // GATK GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods.
    let gls = |rl: &[Vec<f64>], nall: usize| -> Vec<f64> {
        let gts = genotype::genotypes(ploidy, nall);
        let lp = jmath::log10(ploidy as f64);
        let nreads = rl.len() as f64;
        let multi = nall > 2 && ploidy > 2;
        // Rescaled non-log likelihoods for genotypes with three or more alleles.
        let (scaled, rescale) = if multi {
            let maxima: Vec<f64> = rl
                .iter()
                .map(|v| v[..nall].iter().copied().fold(f64::NEG_INFINITY, f64::max))
                .collect();
            let mut sf = 0.0;
            for &m in &maxima {
                sf += m;
            }
            let sc: Vec<Vec<f64>> = rl
                .iter()
                .zip(&maxima)
                .map(|(v, &m)| v[..nall].iter().map(|&x| jmath::pow(10.0, x - m)).collect())
                .collect();
            (sc, sf)
        } else {
            (Vec::new(), 0.0)
        };
        gts.iter()
            .map(|g| {
                let counts = genotype::allele_counts(g);
                match counts.len() {
                    1 => {
                        let a = counts[0].0;
                        let mut s = 0.0;
                        for v in rl {
                            s += v[a];
                        }
                        s
                    }
                    2 => {
                        let (a1, c1) = counts[0];
                        let (a2, _) = counts[1];
                        let l1 = jmath::log10(c1 as f64);
                        let l2 = jmath::log10((ploidy - c1) as f64);
                        let mut s = 0.0;
                        for v in rl {
                            s += genotype::approx_log10_sum_log10(v[a1] + l1, v[a2] + l2);
                        }
                        s - nreads * lp
                    }
                    _ => {
                        let mut s = 0.0;
                        for sc in &scaled {
                            let mut b = 0.0;
                            for &(a, c) in &counts {
                                b += c as f64 * sc[a];
                            }
                            s += jmath::log10(b);
                        }
                        s - nreads * lp + rescale
                    }
                }
            })
            .collect()
    };
    let full_n = na + 1;
    // GATK stores genotype likelihoods as integer PLs; later steps (QUAL,
    // allele subsetting) read them back as PL / -10.
    let gl_full: Vec<f64> = genotype::to_pls(&gls(&rl, full_n))
        .iter()
        .map(|&p| f64::from(p) / -10.0)
        .collect();
    // GATK `calculateGenotypes`: past the largest number of alternate alleles
    // the frequencies are computed for the most likely ones only, which are
    // also the only ones that can be written.
    let considered = most_likely_alleles(&gl_full, na, ploidy, cfg.max_alt_alleles);
    let af = if considered.len() == na {
        genotype::allele_frequency(
            &kinds_of(&alleles),
            ref_len,
            &[(ploidy, &gl_full)],
            cfg.priors,
        )
    } else {
        let some: Vec<Vec<u8>> = considered.iter().map(|&a| alleles[a].clone()).collect();
        let with_non_ref: Vec<usize> = considered.iter().copied().chain([na]).collect();
        let gl = subset_likelihoods(&gl_full, full_n, &with_non_ref, ploidy);
        let mx = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let scaled: Vec<f64> = gl.iter().map(|&g| g - mx).collect();
        let gl: Vec<f64> = genotype::to_pls(&scaled)
            .iter()
            .map(|&p| f64::from(p) / -10.0)
            .collect();
        genotype::allele_frequency(&kinds_of(&some), ref_len, &[(ploidy, &gl)], cfg.priors)
    };
    // GATK calculateOutputAlleleSubset in GVCF mode: every allele is kept
    // (forceKeepAllele) except a spanning deletion that no emitted upstream
    // deletion covers; the site is dropped when no kept allele is plausible.
    let start1 = pos + 1;
    let covered = upstream.iter().any(|&(s, e)| s < start1 && start1 <= e);
    let mut kept: Vec<usize> = vec![0];
    let mut monomorphic = true;
    let mut mle: Vec<usize> = Vec::new();
    for (i, &a) in considered.iter().enumerate().skip(1) {
        let spurious = alleles[a] == b"*" && !covered;
        let plausible = af.log10_p_ref_by_allele[i] + 1e-10 < 0.0;
        if plausible && !spurious {
            monomorphic = false;
        }
        if !spurious {
            kept.push(a);
            mle.push(af.mle_counts[i - 1]);
        }
    }
    if monomorphic || (kept.len() == 2 && alleles[kept[1]] == b"*") {
        return None;
    }
    // GATK recordDeletions: the queue drops spans ending before this site,
    // then records a span for each emitted allele shorter than the
    // reference, <NON_REF> (length 0) included.
    upstream.retain(|&(_, e)| e >= start1);
    for &a in kept.iter().skip(1) {
        let d = ref_len as i64 - alleles[a].len() as i64;
        if d > 0 {
            upstream.push((start1, start1 + d));
        }
    }
    upstream.push((start1, start1 + ref_len as i64));
    kept.push(na); // NON_REF
    let untrimmed: Vec<Vec<u8>> = kept[..kept.len() - 1]
        .iter()
        .map(|&a| alleles[a].clone())
        .collect();
    // GATK `makeAnnotatedCall`: alleles that lost one of their number are
    // trimmed to what the rest needs.
    let out_alleles = if kept.len() == merged_alleles + 1 {
        untrimmed.clone()
    } else {
        reverse_trim(&untrimmed)
    };
    // Subset genotype likelihoods.
    let n_out = kept.len();
    let gts_out = genotype::genotypes(ploidy, n_out);
    let gl_out = subset_likelihoods(&gl_full, full_n, &kept, ploidy);
    // AlleleSubsettingUtils.subsetAlleles scales the likelihoods, then
    // GATKVariantContextUtils.makeGenotypeCall (USE_PLS_TO_ASSIGN) calls GT.
    let mx = gl_out.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let scaled: Vec<f64> = gl_out.iter().map(|&g| g - mx).collect();
    let mut pl = genotype::to_pls(&scaled);
    let best = (1..scaled.len()).fold(0, |b, i| if scaled[i] > scaled[b] { i } else { b });
    let gq_log10 = genotype::gq_log10_from_likelihoods(best, &scaled);
    let best_gt = &gts_out[best];
    let gt = if best_gt.contains(&(n_out - 1)) {
        // A call that includes <NON_REF> becomes hom-ref with zero PLs.
        pl = vec![0; pl.len()];
        vec![0; ploidy]
    } else if best == 0 && gq_log10 > -0.1 {
        Vec::new()
    } else {
        best_gt.clone()
    };
    let gq = genotype::gq_from_log10(gq_log10).min(99);
    // Informative reads among the output concrete alleles.
    let conc: Vec<usize> = kept[..kept.len() - 1].to_vec();
    let mut ad = vec![0u32; n_out];
    let mut sb = [0u32; 4];
    let (mut mq_ref, mut mq_alt, mut bq_ref, mut bq_alt, mut rp_ref, mut rp_alt) = (
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    );
    let mut mq2: u64 = 0;
    for (k, v) in rl.iter().enumerate() {
        let (r, _) = &greads[rsrc[k]];
        mq2 += u64::from(r.mapq) * u64::from(r.mapq);
        // GATK recomputes the <NON_REF> likelihood from the written alleles
        // when some were left out (`updateNonRefAlleleLikelihoods`).
        let top = v[..na].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let non_ref = if kept.len() == na + 1 {
            v[na]
        } else {
            let mut rest: Vec<f64> = conc.iter().map(|&a| v[a]).filter(|&x| x < top).collect();
            let m = median(&mut rest);
            if m.is_nan() { top } else { m }
        };
        // AD looks at the written alleles only.
        if let Some(best) = informative_allele(conc.iter().map(|&a| v[a]), non_ref) {
            ad[best] += 1;
        }
        // The strand table and the rank sums look at every allele of the
        // site, and pass over a read whose best one is not written.
        let Some(best) = informative_allele(v[..na].iter().copied(), non_ref) else {
            continue;
        };
        if !conc.contains(&best) {
            continue;
        }
        let is_ref = best == 0;
        let strand = usize::from(r.is_reverse());
        sb[if is_ref { 0 } else { 2 } + strand] += 1;
        let mq = f64::from(r.mapq);
        let bq = read_index_at(r, pos).map(|i| f64::from(r.qual[i]));
        let rpos = read_position(r, pos, pos + untrimmed[0].len() as i64 - 1);
        if is_ref {
            mq_ref.push(mq);
            bq_ref.extend(bq);
            rp_ref.extend(rpos);
        } else {
            mq_alt.push(mq);
            bq_alt.extend(bq);
            rp_alt.extend(rpos);
        }
    }
    // GATK `prepareReadAlleleLikelihoodsForAnnotation` adds the reads set
    // aside, with equal likelihoods: depth and mapping quality only.
    let mut dp_info = rl.len() as u32;
    for r in aside.iter().filter(|r| r.end() > lo && r.start < hi) {
        dp_info += 1;
        mq2 += u64::from(r.mapq) * u64::from(r.mapq);
    }
    let fmt_dp: u32 = ad.iter().sum();
    let mut info: Vec<(String, String)> = Vec::new();
    if let Some(z) = mann_whitney_z(&bq_alt, &bq_ref) {
        info.push(("BaseQRankSum".into(), fmt_rank(z)));
    }
    // GATK leaves out DP and RAW_MQandDP without reads, and ExcessHet without a call.
    if dp_info > 0 {
        info.push(("DP".into(), dp_info.to_string()));
    }
    let (het, hom_ref, hom_var) = if gt.is_empty() {
        (0, 0, 0)
    } else if gt.iter().all(|&a| a == 0) {
        (0, 1, 0)
    } else if gt.iter().all(|&a| a == gt[0]) {
        (0, 0, 1)
    } else {
        (1, 0, 0)
    };
    if ploidy == 2 && !gt.is_empty() {
        info.push((
            "ExcessHet".into(),
            format!("{:.4}", genotype::excess_het(het, hom_ref, hom_var)),
        ));
    }
    // MLEAF divides by the called chromosome count, 0 for a no-call.
    let an_called = if gt.is_empty() { 0.0 } else { ploidy as f64 };
    // <NON_REF> comes last.
    let mleac: Vec<usize> = mle.into_iter().chain([0]).collect();
    info.push((
        "MLEAC".into(),
        mleac
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(","),
    ));
    info.push((
        "MLEAF".into(),
        mleac
            .iter()
            .map(|&x| format_vcf_double(x as f64 / an_called))
            .collect::<Vec<_>>()
            .join(","),
    ));
    if let Some(z) = mann_whitney_z(&mq_alt, &mq_ref) {
        info.push(("MQRankSum".into(), fmt_rank(z)));
    }
    if dp_info > 0 {
        info.push(("RAW_MQandDP".into(), format!("{mq2},{dp_info}")));
    }
    if let Some(z) = mann_whitney_z(&rp_alt, &rp_ref) {
        info.push(("ReadPosRankSum".into(), fmt_rank(z)));
    }
    // Haplotype sets for physical phasing.
    let called: Vec<usize> = (0..haps.len())
        .filter(|&h| hap_allele[h].is_some_and(|a| kept.contains(&a)))
        .collect();
    let site_alts: Vec<&Vec<u8>> = out_alleles[1..].iter().filter(|a| *a != b"*").collect();
    let with_alt: Vec<usize> = if site_alts.len() == 1 {
        called
            .iter()
            .copied()
            .filter(|&h| {
                haps[h]
                    .events
                    .iter()
                    .any(|e| e.pos == p && e.alt_allele == *site_alts[0])
            })
            .collect()
    } else {
        Vec::new()
    };
    let rec = VarRecord {
        pos,
        ref_allele: out_alleles[0].clone(),
        alts: out_alleles[1..].to_vec(),
        qual: af.qual(),
        info,
        gt,
        ad,
        dp: fmt_dp,
        gq,
        pl,
        sb,
        phase: None,
    };
    Some((rec, PhaseHaps { called, with_alt }))
}

/// The index of the best likelihood when the read is informative: more than
/// 0.2 (log10) above every other one, `non_ref` included.
fn informative_allele(v: impl Iterator<Item = f64>, non_ref: f64) -> Option<usize> {
    let (mut best, mut top, mut second) = (0, f64::NEG_INFINITY, non_ref);
    for (i, x) in v.enumerate() {
        if i == 0 || x > top {
            second = second.max(top);
            (best, top) = (i, x);
        } else {
            second = second.max(x);
        }
    }
    (top - second > 0.2).then_some(best)
}

/// The likelihoods of the genotypes made of alleles `kept` (indices, in
/// increasing order) out of those over `n` alleles.
fn subset_likelihoods(gl: &[f64], n: usize, kept: &[usize], ploidy: usize) -> Vec<f64> {
    let all = genotype::genotypes(ploidy, n);
    genotype::genotypes(ploidy, kept.len())
        .iter()
        .map(|g| {
            let mut full: Vec<usize> = g.iter().map(|&i| kept[i]).collect();
            full.sort_unstable();
            gl[all.iter().position(|x| *x == full).unwrap()]
        })
        .collect()
}

/// GATK `AlleleSubsettingUtils.calculateMostLikelyAlleles` for one sample:
/// the reference and the `max` alternate alleles, out of `na` alleles without
/// <NON_REF>, with the highest scores. An allele of the most likely genotype
/// scores its distance from hom-ref, any other allele 0.
fn most_likely_alleles(gl_full: &[f64], na: usize, ploidy: usize, max: usize) -> Vec<usize> {
    if na - 1 <= max {
        return (0..na).collect();
    }
    let best = (1..gl_full.len()).fold(0, |b, i| if gl_full[i] > gl_full[b] { i } else { b });
    let score = (gl_full[best] - gl_full[0]).abs();
    let called = &genotype::genotypes(ploidy, na + 1)[best];
    let mut alts: Vec<usize> = (1..na).collect();
    // Stable, so equal scores keep the allele order.
    alts.sort_by_key(|a| score == 0.0 || !called.contains(a));
    alts.truncate(max);
    alts.push(0);
    alts.sort_unstable();
    alts
}

/// GATK `removeAltAllelesIfTooManyGenotypes`: with more than 1,024 genotypes
/// the alleles of the haplotypes with the best assembly scores stay, and the
/// haplotypes of the others no longer count at this site.
fn prune_alleles(
    alleles: &mut Vec<Vec<u8>>,
    hap_allele: &mut [Option<usize>],
    haps: &[Hap],
    ploidy: usize,
) {
    const MAX_GENOTYPE_COUNT: u64 = 1024;
    let genotypes = |n: usize| {
        (1..n as u64).fold(1u64, |c, i| {
            (c * (ploidy as u64 + i) / i).min(MAX_GENOTYPE_COUNT * 1024)
        })
    };
    let mut most = alleles.len();
    while genotypes(most) > MAX_GENOTYPE_COUNT {
        most -= 1;
    }
    if most == alleles.len() {
        return;
    }
    // Best and second best haplotype score of each allele, in Java's order of
    // doubles (NaN last, so greatest).
    let mut order: Vec<(usize, f64, f64)> = (0..alleles.len())
        .map(|a| {
            let mut scores: Vec<f64> = (0..haps.len())
                .filter(|&h| hap_allele[h] == Some(a))
                .map(|h| haps[h].score)
                .collect();
            scores.sort_by(f64::total_cmp);
            let nth = |k: usize| {
                scores
                    .len()
                    .checked_sub(k)
                    .map_or(f64::NEG_INFINITY, |i| scores[i])
            };
            (a, nth(1), nth(2))
        })
        .collect();
    order.sort_by(|x, y| {
        (x.0 != 0)
            .cmp(&(y.0 != 0))
            .then_with(|| y.1.partial_cmp(&x.1).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| y.2.total_cmp(&x.2))
            .then_with(|| alleles[x.0].cmp(&alleles[y.0]))
    });
    let mut keep: Vec<usize> = order[..most].iter().map(|x| x.0).collect();
    keep.sort_unstable();
    for a in hap_allele.iter_mut() {
        *a = a.and_then(|a| keep.iter().position(|&k| k == a));
    }
    *alleles = keep
        .iter()
        .map(|&a| std::mem::take(&mut alleles[a]))
        .collect();
}

/// GATK `GATKVariantContextUtils.reverseTrimAlleles` (`*` left as it is).
fn reverse_trim(alleles: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let bases: Vec<&Vec<u8>> = alleles.iter().filter(|a| *a != b"*").collect();
    let shortest = bases.iter().map(|a| a.len()).min().unwrap_or(0);
    if shortest <= 1 {
        return alleles.to_vec();
    }
    let common = (0..shortest)
        .take_while(|&i| {
            bases
                .iter()
                .all(|a| a[a.len() - 1 - i] == bases[0][bases[0].len() - 1 - i])
        })
        .count()
        .min(shortest - 1);
    alleles
        .iter()
        .map(|a| {
            if a == b"*" {
                a.clone()
            } else {
                a[..a.len() - common].to_vec()
            }
        })
        .collect()
}

/// GATK `AssemblyBasedCallerUtils.phaseCalls`: connect calls whose alternate
/// alleles are always together, or always apart, on the called haplotypes.
fn phase_calls(calls: &mut [VarRecord], ph: &[PhaseHaps]) {
    use std::collections::BTreeSet;
    let called: BTreeSet<usize> = ph.iter().flat_map(|x| x.called.iter().copied()).collect();
    let with: Vec<BTreeSet<usize>> = ph
        .iter()
        .map(|x| {
            x.with_alt
                .iter()
                .copied()
                .filter(|h| called.contains(h))
                .collect()
        })
        .collect();
    let total = with.iter().flatten().collect::<BTreeSet<_>>().len();
    // Phase group per call: (group id, alt on second haplotype).
    let mut map: Vec<Option<(usize, bool)>> = vec![None; calls.len()];
    let mut counter = 0usize;
    let n = calls.len();
    'outer: for i in 0..n.saturating_sub(1) {
        let hc = &with[i];
        if hc.is_empty() {
            continue;
        }
        let call_all = hc.len() == total;
        let mut avail = hc.clone();
        for j in i + 1..n {
            let hp = &with[j];
            if hp.is_empty() {
                continue;
            }
            let comp_all = hp.len() == total;
            if hc == hp || (call_all && avail.is_superset(hp)) || comp_all {
                if map[i].is_none() {
                    if map[j].is_some() {
                        map.iter_mut().for_each(|m| *m = None);
                        counter = 0;
                        break 'outer;
                    }
                    map[i] = Some((counter, true));
                    map[j] = Some((counter, true));
                    avail.retain(|h| hp.contains(h));
                    counter += 1;
                } else if map[j].is_none() {
                    map[j] = map[i];
                }
            } else if hc.len() + hp.len() == total && hc.is_disjoint(hp) {
                if map[i].is_none() {
                    if map[j].is_some() {
                        map.iter_mut().for_each(|m| *m = None);
                        counter = 0;
                        break 'outer;
                    }
                    map[i] = Some((counter, true));
                    map[j] = Some((counter, false));
                    counter += 1;
                } else if map[j].is_none() {
                    let (g, second) = map[i].unwrap();
                    map[j] = Some((g, !second));
                }
            }
        }
    }
    for g in 0..counter {
        let idx: Vec<usize> = (0..n)
            .filter(|&k| map[k].is_some_and(|m| m.0 == g))
            .collect();
        let first = &calls[idx[0]];
        let pid = format!(
            "{}_{}_{}",
            first.pos + 1,
            String::from_utf8_lossy(&first.ref_allele),
            String::from_utf8_lossy(&first.alts[0])
        );
        let ps = first.pos + 1;
        for &k in &idx {
            let second = map[k].unwrap().1;
            let c = &mut calls[k];
            // The phased alt sits at genotype index 1 for 0|1, 0 for 1|0;
            // a het genotype is reversed when that slot is not a
            // site-specific alternate allele.
            let alt_slot = usize::from(second);
            let is_site_alt = |a: usize| a != 0 && a <= c.alts.len() && c.alts[a - 1] != b"*";
            let het = c.gt.iter().any(|&a| a != c.gt[0]);
            if het && !is_site_alt(c.gt[alt_slot]) {
                c.gt.reverse();
            }
            c.phase = Some(Phase {
                pgt: if second { "0|1" } else { "1|0" },
                pid: pid.clone(),
                ps,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_site_without_reads_has_neither_depth_nor_excess_het() {
        let event = Event {
            pos: 4,
            ref_allele: b"A".to_vec(),
            alt_allele: b"G".to_vec(),
        };
        let haps = [("ACGTACGTA", vec![]), ("ACGTGCGTA", vec![event])].map(|(seq, events)| Hap {
            seq: seq.into(),
            events,
            cigar: align::Cigar::new(),
            score: 0.0,
        });
        let config = CallConfig::default();
        let site = genotype_site(
            4,
            0,
            b"ACGTACGTA",
            &haps,
            &[],
            &[],
            &[],
            &[],
            &config,
            &mut vec![],
        );
        let (rec, _) = site.unwrap();
        assert!(rec.gt.is_empty());
        let keys: Vec<&str> = rec.info.iter().map(|x| x.0.as_str()).collect();
        assert_eq!(keys, ["MLEAC", "MLEAF"]);
    }

    #[test]
    fn informative_reads_stand_out_from_every_other_allele() {
        let best = |v: &[f64], non_ref| informative_allele(v.iter().copied(), non_ref);
        assert_eq!(best(&[-5.0, -1.0, -3.0], -3.0), Some(1));
        assert_eq!(best(&[-1.0, -1.1], -4.0), None);
        // <NON_REF> counts too.
        assert_eq!(best(&[-5.0, -1.0], -1.1), None);
    }

    #[test]
    fn alleles_of_the_best_genotype_stay() {
        // Diploid, 4 alleles and <NON_REF>: genotypes 0/0, 0/1, 1/1, 0/2 ...
        let mut gl = vec![-30.0; 15];
        let of = |g: [usize; 2]| {
            genotype::genotypes(2, 5)
                .iter()
                .position(|x| x[..] == g)
                .unwrap()
        };
        gl[of([1, 3])] = 0.0;
        assert_eq!(most_likely_alleles(&gl, 4, 2, 6), [0, 1, 2, 3]);
        assert_eq!(most_likely_alleles(&gl, 4, 2, 2), [0, 1, 3]);
        assert_eq!(subset_likelihoods(&gl, 5, &[1, 3], 2), [-30.0, 0.0, -30.0]);
    }

    #[test]
    fn too_many_genotypes_drop_the_alleles_of_weak_haplotypes() {
        let hap = |score| Hap {
            seq: Vec::new(),
            events: Vec::new(),
            cigar: align::Cigar::new(),
            score,
        };
        // 6 copies of 6 alleles make 462 genotypes, of 8 alleles 1,716.
        let scores = [-9.0, -1.0, -8.0, -2.0, -3.0, -4.0, -5.0, -6.0];
        let haps: Vec<Hap> = scores.iter().map(|&s| hap(s)).collect();
        let names: Vec<Vec<u8>> = (1..=8).map(|n| vec![b'A'; n]).collect();
        let mut alleles = names.clone();
        let mut of: Vec<Option<usize>> = (0..8).map(Some).collect();
        prune_alleles(&mut alleles, &mut of, &haps, 2);
        assert_eq!(alleles, names);
        prune_alleles(&mut alleles, &mut of, &haps, 6);
        // The reference always stays, the weakest other one goes.
        assert_eq!(alleles.len(), 7);
        assert_eq!(alleles[0], names[0]);
        assert!(!alleles.contains(&names[2]));
        assert_eq!(of[..4], [Some(0), Some(1), None, Some(2)]);
    }

    #[test]
    fn shared_last_bases_are_trimmed_but_for_one() {
        let v = |a: &[&str]| -> Vec<Vec<u8>> { a.iter().map(|x| x.as_bytes().to_vec()).collect() };
        assert_eq!(
            reverse_trim(&v(&["CATAT", "CAT", "*"])),
            v(&["CAT", "C", "*"])
        );
        assert_eq!(reverse_trim(&v(&["CAT", "GAT"])), v(&["C", "G"]));
        assert_eq!(reverse_trim(&v(&["CAT", "C"])), v(&["CAT", "C"]));
    }

    #[test]
    fn java_fixed_rounds_half_up_on_shortest_form() {
        // 0.125 is exact in binary; Java %.2f gives 0.13 (half-up), Rust's {:.2} gives 0.12.
        assert_eq!(java_fixed(0.125, 2), "0.13");
        // 2.675 is stored as 2.67499999...; Java rounds the shortest repr "2.675" up.
        assert_eq!(java_fixed(2.675, 2), "2.68");
        assert_eq!(java_fixed(-0.0004, 3), "-0.000");
        assert_eq!(format_vcf_double(-0.0), "0.00");
        assert_eq!(format_vcf_double(-1e-25), "0.00");
        assert_eq!(format_vcf_double(-0.0004), "-4.000e-04");
        assert_eq!(format_vcf_double(0.005), "5.000e-03");
        assert_eq!(java_sci(9.9995e-5, 3), "1.000e-04");
        assert_eq!(java_fixed(-1.9995, 3), "-2.000");
        assert_eq!(java_fixed(99.996, 2), "100.00");
        assert_eq!(java_fixed(3.0, 0), "3");
    }
}

/// GATK `AlleleLikelihoods.searchBestAllele` with tie-breaking priorities
/// (canBeReference = true).
fn search_best_allele(row: &[f64], prio: &[f64]) -> usize {
    const THRESH: f64 = 0.2;
    let mut best = 0usize;
    let mut second = 0usize;
    let mut best_lk = row[0];
    let mut second_lk = f64::NEG_INFINITY;
    for (a, &lk) in row.iter().enumerate().skip(1) {
        if lk > best_lk {
            second = best;
            best = a;
            second_lk = best_lk;
            best_lk = lk;
        } else if lk > second_lk {
            second = a;
            second_lk = lk;
        }
    }
    if best_lk - second_lk < THRESH {
        let mut best_p = prio[best];
        let mut second_p = prio[second];
        for (a, &lk) in row.iter().enumerate() {
            if a == best || best_lk - lk > THRESH {
                continue;
            }
            if prio[a] > best_p {
                second = best;
                best = a;
                second_p = best_p;
                best_p = prio[a];
            } else if prio[a] > second_p {
                second = a;
                second_p = prio[a];
            }
        }
    }
    let _ = second;
    best
}
