//! Calling one active assembly region: assembly, PairHMM likelihoods, then
//! genotypes and GVCF annotations site by site.
mod phase;
mod rank_sum;
mod site;
mod trim;

use super::align::{self, Event};
use super::genotype::AfPriors;
use super::gkl::GklPairHmm;
use super::pileup::Region;
use super::read::{DEFAULT_INDEL_QUAL, Read, flag};
use super::{pcr_error, realign, rta};
use site::Evidence;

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

/// A candidate haplotype over the padded window, with its differences to the reference.
struct Hap {
    seq: Vec<u8>,
    events: Vec<Event>,
    cigar: align::Cigar,
    /// Path score in the assembly graph ([`rta::AsmHap::score`]).
    score: f64,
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
    try_call(region, reads, refs, ref_lo, cfg, upstream).unwrap_or_default()
}

/// `None` when the region is to be written as reference.
fn try_call(
    region: &Region,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    cfg: &CallConfig,
    upstream: &mut Vec<(i64, i64)>,
) -> Option<CallResult> {
    let bases = |start: i64, end: i64| &refs[(start - ref_lo) as usize..(end - ref_lo) as usize];
    let reads = region_reads(reads, region);
    if reads.is_empty() {
        return None;
    }
    let padded_ref = bases(region.padded_start, region.padded_end);
    let assembled = assemble(padded_ref, &reads, cfg);
    if assembled.len() < 2 {
        return None;
    }
    let window = trim::trim_span(region, padded_ref, &assembled)?;
    let (start, end) = window.padded;
    let window_ref = bases(start, end);
    let (haps, ref_idx) = trimmed_haplotypes(&assembled, region.padded_start, &window, window_ref)?;
    if haps.len() < 2 {
        return None;
    }
    let (reads, aside) = window_reads(reads, start, end);
    // GATK stops here, before it writes any deletion down for later sites.
    if reads.is_empty() {
        return None;
    }
    let (mut reads, likelihoods) = score_reads(reads, &haps);
    // Realign reads to the reference through their best haplotype, breaking
    // near-ties by GATK's HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY.
    let priority: Vec<f64> = (0..haps.len())
        .map(|h| f64::from(u8::from(h == ref_idx)) + (1.0 - haps[h].cigar.len() as f64))
        .collect();
    for (r, row) in reads.iter_mut().zip(&likelihoods) {
        let best = &haps[search_best_allele(row, &priority)];
        *r = realign::realign(r, &best.seq, &best.cigar, window_ref, start);
    }
    let mut sites: Vec<usize> = haps
        .iter()
        .flat_map(|h| h.events.iter().map(|e| e.pos))
        .filter(|&p| (region.start..region.end).contains(&(start + p as i64)))
        .collect();
    sites.sort_unstable();
    sites.dedup();
    let evidence = Evidence {
        start,
        reference: window_ref,
        haps: &haps,
        reads: &reads,
        likelihoods: &likelihoods,
        aside: &aside,
        cfg,
    };
    let (mut records, phase_haps): (Vec<_>, Vec<_>) = sites
        .into_iter()
        .filter_map(|p| evidence.genotype_site(p, upstream))
        .unzip();
    // GATK containsCalls: without a called genotype the region is written as
    // reference, whatever was found.
    if records.iter().all(|r: &VarRecord| r.gt.is_empty()) {
        return None;
    }
    if cfg.ploidy == 2 {
        phase::phase_calls(&mut records, &phase_haps);
    }
    // GATK re-sorts the realigned reads before building pileups.
    reads.sort_by(read_coordinate_cmp);
    Some(CallResult {
        records,
        span: Some(window.variants),
        reads,
        window: window.padded,
    })
}

/// The reads clipped to the padded region, in GATK's coordinate order.
fn region_reads(reads: &[Read], region: &Region) -> Vec<Read> {
    let (start, end) = (region.padded_start, region.padded_end);
    let mut clipped = Vec::new();
    for r in reads.iter().take_while(|r| r.start < end) {
        if r.end() <= start {
            continue;
        }
        let mut r = r.clone();
        if r.clip_to(start, end) {
            clipped.push(r);
        }
    }
    clipped.sort_by(read_coordinate_cmp);
    clipped
}

/// The haplotypes that the reads support, the reference last.
fn assemble(reference: &[u8], reads: &[Read], cfg: &CallConfig) -> Vec<rta::AsmHap> {
    // Assembly sees the reads with soft clips removed.
    let clipped: Vec<(&[u8], &[u8])> = reads
        .iter()
        .map(|r| {
            let a = r.leading_soft_clip();
            let b = r.seq.len() - r.trailing_soft_clip();
            (&r.seq[a..b], &r.qual[a..b])
        })
        .collect();
    rta::assemble(reference, &clipped, cfg.min_base_quality)
}

/// GATK `AssemblyResultSet.trimTo`: cut each haplotype (bases and CIGAR) to the
/// window and merge equal ones. Returned by length, then bases, with the index of
/// the reference. The haplotypes start at `padded_start`.
fn trimmed_haplotypes(
    assembled: &[rta::AsmHap],
    padded_start: i64,
    window: &trim::Window,
    reference: &[u8],
) -> Option<(Vec<Hap>, usize)> {
    let (start, end) = window.padded;
    let first = (start - padded_start) as usize;
    let last = (end - padded_start) as usize - 1;
    let ref_k = assembled.len() - 1;
    let mut trimmed: Vec<(Vec<u8>, align::Cigar, bool, f64)> = Vec::new();
    for (k, h) in assembled.iter().enumerate() {
        let is_ref = k == ref_k;
        let Some((seq, cigar)) = trim::trim_haplotype(&h.seq, &h.cigar, first, last) else {
            if is_ref {
                return None;
            }
            continue;
        };
        match trimmed.iter_mut().find(|t| t.0 == seq) {
            Some(t) if is_ref => (t.1, t.2, t.3) = (cigar, true, h.score),
            Some(_) => {}
            None => trimmed.push((seq, cigar, is_ref, h.score)),
        }
    }
    trimmed.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
    let ref_idx = trimmed.iter().position(|t| t.2)?;
    let haps = trimmed
        .into_iter()
        .map(|(seq, cigar, _, score)| Hap {
            events: align::events(&cigar, reference, &seq),
            seq,
            cigar,
            score,
        })
        .collect();
    Some((haps, ref_idx))
}

/// The reads clipped to the window: those to genotype with, and those that
/// only count for depth.
fn window_reads(reads: Vec<Read>, start: i64, end: i64) -> (Vec<Read>, Vec<Read>) {
    let (mut used, mut aside) = (Vec::new(), Vec::new());
    for mut r in reads {
        // GATK drops stubs shorter than 10 bases, and sets reads whose mate
        // maps to another contig aside: they count in DP and RAW_MQandDP.
        if r.clip_to(start, end)
            && r.seq.len() - r.leading_soft_clip() - r.trailing_soft_clip() >= 10
        {
            if r.mapq >= 20 && !r.mate_elsewhere() {
                used.push(r);
            } else {
                aside.push(r);
            }
        }
    }
    (used, aside)
}

/// The log10 likelihood of each read given each haplotype. Reads that fit none of
/// them are left out. `haps` is sorted, so that the PairHMM can reuse the columns
/// of a shared prefix.
fn score_reads(reads: Vec<Read>, haps: &[Hap]) -> (Vec<Read>, Vec<Vec<f64>>) {
    let mut hmm = GklPairHmm::new();
    let mut kept = Vec::with_capacity(reads.len());
    let mut likelihoods = Vec::with_capacity(reads.len());
    for r in reads {
        let (bases, quals, ins, del) = hmm_inputs(&r);
        let gcp = vec![10u8; bases.len()];
        hmm.load_read(&bases, &quals, &ins, &del, &gcp);
        let mut row: Vec<f64> = haps.iter().map(|h| hmm.log10_likelihood(&h.seq)).collect();
        let best = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // GATK filterPoorlyModeledEvidence: at most 2 expected errors (capped).
        let min_true = (r.seq.len() as f64 * 0.02).ceil().min(2.0) * -4.0;
        if best < min_true || best.is_nan() {
            continue;
        }
        for v in &mut row {
            if *v < best - 4.5 {
                *v = best - 4.5;
            }
        }
        kept.push(r);
        likelihoods.push(row);
    }
    (kept, likelihoods)
}

/// Bases, base qualities and gap penalties as GATK gives them to the PairHMM.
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
    let (ins, del) = match &r.indel_qual {
        Some(q) => (q.insertion.clone(), q.deletion.clone()),
        None => {
            let default = vec![DEFAULT_INDEL_QUAL; bases.len()];
            (default.clone(), default)
        }
    };
    let (mut ins, mut del) =
        pcr_error::adjust(&bases, &ins, &del, pcr_error::Model::Conservative).unwrap_or((ins, del));
    // GATK `capMinimumReadQualities`.
    for q in ins.iter_mut().chain(&mut del) {
        *q = (*q).max(6);
    }
    (bases, quals, ins, del)
}

/// GATK `AlleleLikelihoods.searchBestAllele` with tie-breaking priorities
/// (canBeReference = true).
fn search_best_allele(row: &[f64], prio: &[f64]) -> usize {
    const THRESH: f64 = 0.2;
    let mut best = 0usize;
    let mut best_lk = row[0];
    let mut second_lk = f64::NEG_INFINITY;
    for (a, &lk) in row.iter().enumerate().skip(1) {
        if lk > best_lk {
            best = a;
            second_lk = best_lk;
            best_lk = lk;
        } else if lk > second_lk {
            second_lk = lk;
        }
    }
    if best_lk - second_lk < THRESH {
        let mut best_p = prio[best];
        for (a, &lk) in row.iter().enumerate() {
            if a == best || best_lk - lk > THRESH {
                continue;
            }
            if prio[a] > best_p {
                best = a;
                best_p = prio[a];
            }
        }
    }
    best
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
