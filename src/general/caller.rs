//! Calling one active assembly region: assembly, PairHMM likelihoods,
//! per-site allele marginalization, genotyping and GVCF annotations.
use super::align::{self, Event};
use super::assembly;
use super::genotype::{self, AfPriors, AlleleKind};
use super::pairhmm::{HmmRead, PairHmm};
use super::pileup::Region;
use super::read::{Op, Read, flag};
use super::realign;
use super::{gsw, rta};

#[derive(Clone)]
pub struct CallConfig {
    pub ploidy: usize,
    pub priors: AfPriors,
    pub assembly: assembly::Params,
    pub max_alt_alleles: usize,
}
impl Default for CallConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            priors: AfPriors::default(),
            assembly: assembly::Params::default(),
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
}

/// GATK ReadPosRankSum position (`getReadPosition` with
/// `calcAlignmentByteArrayOffset`): hard clips plus aligned bases and deleted
/// reference bases before the base; inserted and soft-clipped bases before it
/// are not counted. Positions past the middle of the original read length are
/// measured from the read end.
fn read_position(r: &Read, pos: i64) -> Option<f64> {
    // GATK locates the base from the soft-clipped start, so a site inside a
    // soft clip still has a position.
    let lead_s = match r.cigar.first() {
        Some(&(Op::S, l)) => l as i64,
        _ => 0,
    };
    let trail_s = match r.cigar.last() {
        Some(&(Op::S, l)) if r.cigar.len() > 1 => l as i64,
        _ => 0,
    };
    let off = if pos >= r.start && pos < r.end() {
        read_index_at(r, pos)?
    } else if pos < r.start && pos >= r.start - lead_s {
        (pos - (r.start - lead_s)) as usize
    } else if pos >= r.end() && pos < r.end() + trail_s {
        r.seq.len() - trail_s as usize + (pos - r.end()) as usize
    } else {
        return None;
    };
    let (mut q, mut ap) = (0usize, 0usize);
    let mut found = None;
    for &(o, l) in &r.cigar {
        let l = l as usize;
        match o {
            Op::I | Op::S => {
                q += l;
                if q >= off {
                    found = Some(ap);
                    break;
                }
            }
            Op::D => ap += l,
            Op::M | Op::Eq | Op::X => {
                if q + l > off {
                    found = Some(ap + off - q);
                    break;
                }
                q += l;
                ap += l;
            }
            _ => {}
        }
    }
    let p = r.hard_left as usize + found.unwrap_or(ap);
    // All read bases of the original read (inserted bases included).
    let total = r.seq.len() + r.hard_left as usize + r.hard_right as usize;
    let p = if p > total / 2 { total - (p + 1) } else { p };
    Some(p as f64)
}

fn mann_whitney_z(alt: &[f64], refs: &[f64]) -> Option<f64> {
    let (n1, n2) = (alt.len(), refs.len());
    if n1 == 0 || n2 == 0 {
        return None;
    }
    let mut all: Vec<(f64, bool)> = alt
        .iter()
        .map(|&x| (x, true))
        .chain(refs.iter().map(|&x| (x, false)))
        .collect();
    all.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let n = all.len();
    let mut ranks = vec![0.0; n];
    let mut ties = Vec::new();
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && all[j + 1].0 == all[i].0 {
            j += 1;
        }
        let r = (i + j) as f64 / 2.0 + 1.0;
        for k in i..=j {
            ranks[k] = r;
        }
        ties.push((j - i + 1) as f64);
        i = j + 1;
    }
    if ties.len() == 1 {
        return Some(0.0);
    }
    let r1: f64 = all
        .iter()
        .zip(&ranks)
        .filter(|(a, _)| a.1)
        .map(|(_, r)| r)
        .sum();
    let (f1, f2) = (n1 as f64, n2 as f64);
    let u = r1 - f1 * (f1 + 1.0) / 2.0;
    let m = f1 * f2 / 2.0;
    let nn = f1 + f2;
    let tie: f64 = ties.iter().map(|t| t * t * t - t).sum::<f64>() / (nn * (nn - 1.0));
    let s = (f1 * f2 / 12.0 * ((nn + 1.0) - tie)).sqrt();
    if s == 0.0 {
        return Some(0.0);
    }
    Some((u - m + 0.5) / s)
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
    let v = java_fixed(z, 3);
    if v == "-0.000" { "0.000".into() } else { v }
}

/// Java's `%.Nf`: rounds the shortest decimal form of the double half-up.
pub fn java_fixed(d: f64, prec: usize) -> String {
    let neg = d < 0.0;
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
    let neg = neg && body.bytes().any(|c| c != b'0' && c != b'.');
    if neg { format!("-{body}") } else { body }
}

pub fn format_vcf_double(d: f64) -> String {
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 {
                let s = format!("{d:.3e}");
                // Java style exponent: 1.234e-05 -> 1.234e-05
                if let Some((m, e)) = s.split_once('e') {
                    let ev: i32 = e.parse().unwrap_or(0);
                    return format!("{m}e{}{:02}", if ev < 0 { "-" } else { "+" }, ev.abs());
                }
                s
            } else {
                java_fixed(d, 2)
            }
        } else {
            java_fixed(d, 3)
        }
    } else {
        java_fixed(d, 2)
    }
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
    let (ins, del) = crate::pcr_error::adjust(
        &bases,
        &vec![45; n],
        &vec![45; n],
        crate::pcr_error::Model::Conservative,
    )
    .unwrap_or((vec![45; n], vec![45; n]));
    (bases, quals, ins, del)
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        f64::NAN
    } else if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// CIGARs of `haps` against `refs`, computed in sorted order so shared
/// prefixes are aligned once; returned in the input order.
fn align_sorted(refs: &[u8], haps: &[Vec<u8>]) -> Vec<Option<align::Cigar>> {
    let mut order: Vec<usize> = (0..haps.len()).collect();
    order.sort_by(|&a, &b| haps[a].cmp(&haps[b]));
    let mut aligner = align::HapAligner::new(refs);
    let mut out = vec![None; haps.len()];
    for k in order {
        out[k] = aligner.cigar(&haps[k]);
    }
    out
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
}

/// Call variants in an active region. `reads` are finalized reads (sorted by
/// start) with their mapping qualities; `refs` holds the reference from `ref_lo`.
pub fn call_region(
    region: &Region,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    cfg: &CallConfig,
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
    let haps = rta::assemble(wref, &asm_in, cfg.assembly.min_base_quality);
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
    let mut trimmed: Vec<(Vec<u8>, align::Cigar, bool)> = Vec::new();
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
                }
            }
            None => trimmed.push((tb, tc, k == ref_k)),
        }
    }
    trimmed.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
    let ref_idx = trimmed.iter().position(|t| t.2).unwrap();
    let thaps: Vec<Hap> = trimmed
        .into_iter()
        .map(|(seq, cigar, _)| Hap {
            events: align::events(&cigar, tref, &seq),
            seq,
            cigar,
        })
        .collect();
    if std::env::var_os("GRS_DEBUG").is_some() {
        for h in &thaps {
            eprintln!(
                "HAP\t{}\t{}\t{}\t{}",
                region.start,
                tw0,
                tw1,
                String::from_utf8_lossy(&h.seq)
            );
        }
    }
    if thaps.len() < 2 {
        return none();
    }
    // Reads clipped to the window.
    let mut greads: Vec<(Read, usize)> = Vec::new();
    for (r, src) in rreads {
        let mut c = r;
        // GATK: drop stubs shorter than 10 bases and reads whose mate maps to another contig.
        let mate_elsewhere = c.flags & flag::PAIRED != 0
            && c.flags & flag::MATE_UNMAPPED == 0
            && c.mate_tid != Some(c.tid);
        if c.clip_to(tw0, tw1) && c.seq.len() >= 10 && !mate_elsewhere {
            greads.push((c, src));
        }
    }
    // Likelihoods. Haplotypes are visited in sorted order so the PairHMM can
    // reuse the columns of a shared prefix.
    let mut hap_order: Vec<usize> = (0..thaps.len()).collect();
    hap_order.sort_by(|&a, &b| thaps[a].seq.cmp(&thaps[b].seq));
    let mut hmm = PairHmm::new();
    let mut lk: Vec<Vec<f64>> = Vec::with_capacity(greads.len());
    let mut keep: Vec<bool> = Vec::with_capacity(greads.len());
    for (r, _) in &greads {
        let (b, q, ins, del) = hmm_inputs(r);
        let gcp = vec![10u8; b.len()];
        let hr = HmmRead {
            bases: &b,
            base_quals: &q,
            ins_gop: &ins,
            del_gop: &del,
            gcp: &gcp,
        };
        hmm.load_read(&hr);
        let mut row = vec![0.0; thaps.len()];
        for &h in &hap_order {
            row[h] = hmm.log10_likelihood(&hr, &thaps[h].seq);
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
    // Realign reads to the reference through their best haplotype; ties go
    // to the reference haplotype, then to fewer CIGAR elements (GATK).
    for (ri, (r, _)) in greads.iter_mut().enumerate() {
        if !keep[ri] {
            continue;
        }
        let row = &lk[ri];
        let prio =
            |h: usize| f64::from(u8::from(h == ref_idx)) + (1.0 - thaps[h].cigar.len() as f64);
        let mut best = 0usize;
        for h in 1..thaps.len() {
            if row[h] > row[best] || (row[h] == row[best] && prio(h) > prio(best)) {
                best = h;
            }
        }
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
        if let Some((rec, ph)) = genotype_site(p, tw0, tref, &thaps, &greads, &lk, &keep, cfg) {
            out.push(rec);
            phase_haps.push(ph);
        }
    }
    if out.is_empty() {
        return none();
    }
    if cfg.ploidy == 2 {
        phase_calls(&mut out, &phase_haps);
    }
    let rc_reads: Vec<Read> = greads
        .into_iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|((r, _), _)| r)
        .collect();
    CallResult {
        records: out,
        span: Some((vs0, vs1)),
        reads: rc_reads,
    }
}

/// GATK ReadCoordinateComparator (single contig).
fn read_coordinate_cmp(a: &Read, b: &Read) -> std::cmp::Ordering {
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
    cfg: &CallConfig,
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
    // GATK visits haplotypes sorted by length, then bases, so alt alleles
    // come in that order.
    let mut order: Vec<usize> = (0..haps.len()).collect();
    order.sort_by(|&a, &b| {
        haps[a]
            .seq
            .len()
            .cmp(&haps[b].seq.len())
            .then_with(|| haps[a].seq.cmp(&haps[b].seq))
    });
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
        }
    }
    // Spanning deletions from upstream events.
    let mut span_idx = None;
    for (h, hap) in haps.iter().enumerate() {
        if hap_allele[h].is_some() {
            continue;
        }
        let spans = hap
            .events
            .iter()
            .any(|e| e.is_deletion() && e.pos < p && e.ref_end() > p);
        if spans {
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
    let pre_alleles = alleles.clone();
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
            let a = a.unwrap();
            v[a] = v[a].max(lk[ri][h]);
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
    // Limit the number of alternate alleles by total likelihood support.
    if na - 1 > cfg.max_alt_alleles {
        let mut score: Vec<(f64, usize)> = (1..na)
            .map(|a| {
                (
                    rl.iter()
                        .map(|v| v[a] - v[0])
                        .filter(|d| *d > 0.0)
                        .sum::<f64>(),
                    a,
                )
            })
            .collect();
        score.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
        let mut kept: Vec<usize> = score[..cfg.max_alt_alleles].iter().map(|x| x.1).collect();
        kept.sort_unstable();
        kept.insert(0, 0);
        alleles = kept.iter().map(|&a| alleles[a].clone()).collect();
        for v in &mut rl {
            *v = kept.iter().map(|&a| v[a]).collect();
        }
    }
    let na = alleles.len();
    // NON_REF likelihood per read.
    for v in &mut rl {
        let best = (0..na)
            .max_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap())
            .unwrap();
        let mut rest: Vec<f64> = (0..na).filter(|&a| a != best).map(|a| v[a]).collect();
        let nr = median(&mut rest);
        v.push(nr);
    }
    let ploidy = cfg.ploidy;
    let gls = |rl: &[Vec<f64>], nall: usize| -> Vec<f64> {
        let gts = genotype::genotypes(ploidy, nall);
        let lp = (ploidy as f64).log10();
        gts.iter()
            .map(|g| {
                let counts = genotype::allele_counts(g);
                rl.iter()
                    .map(|v| {
                        let m = counts
                            .iter()
                            .map(|&(a, _)| v[a])
                            .fold(f64::NEG_INFINITY, f64::max);
                        if m == f64::NEG_INFINITY || m.is_nan() {
                            return f64::NEG_INFINITY;
                        }
                        let s: f64 = counts
                            .iter()
                            .map(|&(a, c)| c as f64 * 10f64.powf(v[a] - m))
                            .sum();
                        m + s.log10() - lp
                    })
                    .sum::<f64>()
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
    let kinds = kinds_of(&alleles);
    let af = genotype::allele_frequency(&kinds, ref_len, &[(ploidy, &gl_full)], cfg.priors);
    // Allele plausibility (GVCF mode: confidence threshold 0).
    let mut kept: Vec<usize> = vec![0];
    for a in 1..na {
        if af.log10_p_ref_by_allele[a] + 1e-10 < 0.0 {
            kept.push(a);
        }
    }
    if !kept.iter().skip(1).any(|&a| alleles[a] != b"*") {
        return None;
    }
    kept.push(na); // NON_REF
    let out_alleles: Vec<Vec<u8>> = kept[..kept.len() - 1]
        .iter()
        .map(|&a| alleles[a].clone())
        .collect();
    // Subset genotype likelihoods.
    let gts_full = genotype::genotypes(ploidy, full_n);
    let n_out = kept.len();
    let gts_out = genotype::genotypes(ploidy, n_out);
    let gl_out: Vec<f64> = gts_out
        .iter()
        .map(|g| {
            let mut full: Vec<usize> = g.iter().map(|&i| kept[i]).collect();
            full.sort_unstable();
            let idx = gts_full.iter().position(|x| *x == full).unwrap();
            gl_full[idx]
        })
        .collect();
    let pl = genotype::to_pls(&gl_out);
    let all_zero = pl.iter().all(|&x| x == 0);
    let gt = if all_zero {
        Vec::new()
    } else {
        gts_out[genotype::argmin(&pl)].clone()
    };
    let gq = genotype::gq_from_pls(&pl);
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
        let mut best = 0usize;
        for (j, &a) in conc.iter().enumerate() {
            if v[a] > v[conc[best]] {
                best = j;
            }
        }
        let second = conc
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != best)
            .map(|(_, &a)| v[a])
            .fold(f64::NEG_INFINITY, f64::max);
        if v[conc[best]] - second <= 0.2 {
            continue;
        }
        ad[best] += 1;
        let is_ref = best == 0;
        let strand = usize::from(r.is_reverse());
        sb[if is_ref { 0 } else { 2 } + strand] += 1;
        let mq = f64::from(r.mapq);
        let bq = read_index_at(r, pos).map(|i| f64::from(r.qual[i]));
        let rpos = read_position(r, pos);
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
    let dp_info = rl.len() as u32;
    let fmt_dp: u32 = ad.iter().sum();
    let mut info: Vec<(String, String)> = Vec::new();
    if let Some(z) = mann_whitney_z(&bq_alt, &bq_ref) {
        info.push(("BaseQRankSum".into(), fmt_rank(z)));
    }
    info.push(("DP".into(), dp_info.to_string()));
    let (het, hom_ref, hom_var) = if gt.is_empty() {
        (0, 0, 0)
    } else if gt.iter().all(|&a| a == 0) {
        (0, 1, 0)
    } else if gt.iter().all(|&a| a == gt[0]) {
        (0, 0, 1)
    } else {
        (1, 0, 0)
    };
    if ploidy == 2 {
        info.push((
            "ExcessHet".into(),
            format!("{:.4}", genotype::excess_het(het, hom_ref, hom_var)),
        ));
    }
    let an = ploidy as f64;
    let mleac: Vec<usize> = kept[1..]
        .iter()
        .map(|&a| if a == na { 0 } else { af.mle_counts[a - 1] })
        .collect();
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
            .map(|&x| format_vcf_double(x as f64 / an))
            .collect::<Vec<_>>()
            .join(","),
    ));
    if let Some(z) = mann_whitney_z(&mq_alt, &mq_ref) {
        info.push(("MQRankSum".into(), fmt_rank(z)));
    }
    info.push(("RAW_MQandDP".into(), format!("{mq2},{dp_info}")));
    if let Some(z) = mann_whitney_z(&rp_alt, &rp_ref) {
        info.push(("ReadPosRankSum".into(), fmt_rank(z)));
    }
    // Haplotype sets for physical phasing.
    let called: Vec<usize> = (0..haps.len())
        .filter(|&h| out_alleles.contains(&pre_alleles[hap_allele[h].unwrap()]))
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
        ref_allele,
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
    use super::java_fixed;

    #[test]
    fn java_fixed_rounds_half_up_on_shortest_form() {
        // 0.125 is exact in binary; Java %.2f gives 0.13 (half-up), Rust's {:.2} gives 0.12.
        assert_eq!(java_fixed(0.125, 2), "0.13");
        // 2.675 is stored as 2.67499999...; Java rounds the shortest repr "2.675" up.
        assert_eq!(java_fixed(2.675, 2), "2.68");
        assert_eq!(java_fixed(-0.0004, 3), "0.000");
        assert_eq!(java_fixed(-1.9995, 3), "-2.000");
        assert_eq!(java_fixed(99.996, 2), "100.00");
        assert_eq!(java_fixed(3.0, 0), "3");
    }
}
