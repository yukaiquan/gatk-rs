//! Calling one active assembly region: assembly, PairHMM likelihoods, then
//! genotypes and GVCF annotations site by site.
mod phase;
mod rank_sum;
mod site;
pub mod trim;

use super::align;
use super::genotype::AfPriors;
use super::gkl::GklPairHmm;
use super::gvcf::known::Event;
use super::pileup::Region;
use super::read::{DEFAULT_INDEL_QUAL, Read, flag};
use super::{crew, gsw, jmath, pcr_error, realign, rta};
use site::Evidence;
use std::cell::RefCell;
use std::sync::Arc;

#[derive(Clone)]
pub struct CallConfig {
    pub ploidy: usize,
    pub priors: AfPriors,
    pub max_alt_alleles: usize,
    pub assembly: rta::AssemblyArgs,
    pub likelihood: LikelihoodArgs,
    /// `--mapping-quality-threshold-for-genotyping`: reads below it count
    /// only for depth.
    pub genotyping_mapq: u8,
    /// Physical phasing of diploid calls (`--do-not-run-physical-phasing` off).
    pub phasing: bool,
    /// `--max-genotype-count`.
    pub max_genotype_count: u64,
    /// `--smith-waterman-read-to-haplotype-*`.
    pub read_to_hap: gsw::SwParams,
    pub trim_padding: trim::TrimPadding,
    /// `-ERC NONE`: only variants are wanted, without `<NON_REF>`, from this
    /// confidence on (`-stand-call-conf`).
    pub variants_only: Option<f64>,
    /// The sites that a VCF has beyond those with a variant.
    pub emit: Emit,
}

/// GATK `--output-mode`, which speaks of the sites where an assembled haplotype differs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Emit {
    #[default]
    Variants,
    /// Also those that are like the reference, if that is certain.
    Confident,
    Active,
}

impl Default for CallConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            priors: AfPriors::default(),
            emit: Emit::default(),
            max_alt_alleles: 6,
            assembly: rta::AssemblyArgs::default(),
            likelihood: LikelihoodArgs::default(),
            genotyping_mapq: 20,
            phasing: true,
            max_genotype_count: 1024,
            read_to_hap: gsw::READ_TO_HAP,
            trim_padding: trim::TrimPadding::default(),
            variants_only: None,
        }
    }
}

/// The options of GATK's PairHMM likelihoods, with its defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct LikelihoodArgs {
    /// `--phred-scaled-global-read-mismapping-rate` as a log10 probability:
    /// how far below its best haplotype a read's likelihood may fall.
    /// `None` (a negative rate) leaves the likelihoods as they are.
    pub mismapping: Option<f64>,
    /// `--pair-hmm-gap-continuation-penalty`.
    pub gap_continuation: u8,
    /// `--pcr-indel-model`.
    pub pcr: pcr_error::Model,
    /// `--base-quality-score-threshold`: lower base qualities become 6.
    pub base_quality_threshold: u8,
    /// Base qualities capped at the mapping quality
    /// (`--disable-cap-base-qualities-to-map-quality` off).
    pub cap_to_mapq: bool,
    /// The best haplotype may be the reference one when likelihoods are
    /// capped (`--disable-symmetric-hmm-normalizing` off).
    pub symmetric: bool,
    /// `--expected-mismatch-rate-for-read-disqualification`.
    pub expected_error_rate: f64,
}

impl Default for LikelihoodArgs {
    fn default() -> Self {
        Self {
            mismapping: Some(45.0 * -0.1),
            gap_continuation: 10,
            pcr: pcr_error::Model::Conservative,
            base_quality_threshold: 18,
            cap_to_mapq: true,
            symmetric: true,
            expected_error_rate: 0.02,
        }
    }
}

/// One variant record of a sample, for a GVCF or a VCF.
#[derive(Clone, Debug)]
pub struct VarRecord {
    pub pos: i64,
    pub ref_allele: Vec<u8>,
    /// Alternate alleles excluding <NON_REF>; "*" is the spanning deletion.
    pub alts: Vec<Vec<u8>>,
    pub qual: f64,
    pub info: Vec<(String, String)>,
    pub gt: Vec<usize>,
    /// Allele depths for REF and ALTs, and for <NON_REF> in a GVCF.
    pub ad: Vec<u32>,
    pub dp: u32,
    pub gq: i32,
    pub pl: Vec<i32>,
    pub sb: [u32; 4],
    /// Physical phasing (GATK `phaseCalls`): when set, `gt` is in phased
    /// order and the record carries PGT/PID/PS.
    pub phase: Option<Phase>,
    /// Whether `info` lacks the value of QD, which GATK draws at random.
    pub draws_qd: bool,
    /// Below the confidence asked for: written only for an allele of `--alleles`.
    pub low: bool,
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
    events: Vec<align::Event>,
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
/// The alleles `given` are called in any case.
pub fn call_region(
    region: &Region,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    cfg: &CallConfig,
    given: &[Event],
    upstream: &mut Vec<(i64, i64)>,
) -> CallResult {
    try_call(region, reads, refs, ref_lo, cfg, given, upstream).unwrap_or_default()
}

/// `None` when the region is to be written as reference.
fn try_call(
    region: &Region,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    cfg: &CallConfig,
    given: &[Event],
    upstream: &mut Vec<(i64, i64)>,
) -> Option<CallResult> {
    let bases = |start: i64, end: i64| &refs[(start - ref_lo) as usize..(end - ref_lo) as usize];
    let reads = region_reads(reads, region);
    if reads.is_empty() {
        return None;
    }
    let padded_ref = bases(region.padded_start, region.padded_end);
    let assembled = assemble(padded_ref, &reads, cfg);
    if assembled.len() < 2 && given.is_empty() {
        return None;
    }
    let window = trim::trim_span(region, padded_ref, &assembled, given, &cfg.trim_padding)?;
    let (start, end) = window.padded;
    let window_ref = bases(start, end);
    let (mut haps, ref_idx) =
        trimmed_haplotypes(&assembled, region.padded_start, &window, window_ref)?;
    insert_alleles(&mut haps, ref_idx, given, (start, window_ref), cfg);
    if haps.len() < 2 {
        return None;
    }
    let (reads, aside) = window_reads(reads, start, end, cfg.genotyping_mapq);
    // GATK stops here, before it writes any deletion down for later sites.
    if reads.is_empty() {
        return None;
    }
    let (mut reads, likelihoods) = score_reads(reads, &haps, ref_idx, &cfg.likelihood);
    // Realign reads to the reference through their best haplotype, breaking
    // near-ties by GATK's HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY.
    let priority: Vec<f64> = (0..haps.len())
        .map(|h| f64::from(u8::from(h == ref_idx)) + (1.0 - haps[h].cigar.len() as f64))
        .collect();
    for (r, row) in reads.iter_mut().zip(&likelihoods) {
        let best = &haps[search_best_allele(row, &priority)];
        *r = realign::realign(
            r,
            &best.seq,
            &best.cigar,
            window_ref,
            start,
            cfg.read_to_hap,
        );
    }
    let mut sites: Vec<usize> = haps
        .iter()
        .flat_map(|h| h.events.iter().map(|e| e.pos))
        .filter(|&p| (window.variants.0..window.variants.1).contains(&(start + p as i64)))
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
        given,
        cfg,
    };
    let (mut records, phase_haps): (Vec<_>, Vec<_>) = sites
        .into_iter()
        .filter_map(|p| evidence.genotype_site(p, upstream))
        .unzip();
    // GATK containsCalls: without a called genotype the region is written as
    // reference, whatever was found.
    if cfg.variants_only.is_none() && records.iter().all(|r: &VarRecord| r.gt.is_empty()) {
        return None;
    }
    if cfg.ploidy == 2 && cfg.phasing && cfg.variants_only.is_none() {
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
    rta::assemble(reference, &clipped, &cfg.assembly)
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

/// GATK `AssemblyResultSet.addGivenAlleles`: for each event that no haplotype has, put it
/// into the best ones. `window` is the reference of the haplotypes and where it starts.
fn insert_alleles(
    haps: &mut Vec<Hap>,
    ref_idx: usize,
    given: &[Event],
    (start, reference): (i64, &[u8]),
    cfg: &CallConfig,
) {
    const MOST: usize = 5;
    if given.is_empty() {
        return;
    }
    let is = |a: &align::Event, b: &Event| {
        start + a.pos as i64 == b.start && a.ref_allele == b.reference && a.alt_allele == b.alt
    };
    let missing =
        |x: &&Event| x.alt != b"*" && !haps.iter().any(|h| h.events.iter().any(|e| is(e, x)));
    let missing: Vec<&Event> = given.iter().filter(missing).collect();
    let mut best: Vec<usize> = (0..haps.len()).collect();
    best.sort_by(|&a, &b| {
        let first = (b == ref_idx).cmp(&(a == ref_idx));
        first.then_with(|| jmath::compare(haps[b].score, haps[a].score))
    });
    best.truncate(MOST);
    for x in missing {
        for &base in &best {
            let Some(seq) = with_event(&haps[base], x, start) else {
                continue;
            };
            if haps.iter().any(|h| h.seq == seq) {
                continue;
            }
            let params = cfg.assembly.hap_to_ref;
            let cigar = gsw::calculate_cigar(reference, &seq, params, gsw::Overhang::Indel);
            let Some(cigar) = cigar else { continue };
            haps.push(Hap {
                events: align::events(&cigar, reference, &seq),
                seq,
                cigar,
                score: f64::NAN,
            });
        }
    }
}

/// The bases of a haplotype with an event in them, if it has nothing else there.
fn with_event(hap: &Hap, x: &Event, start: i64) -> Option<Vec<u8>> {
    let at = usize::try_from(x.start - start).ok()?;
    let end = at + x.reference.len();
    if hap.events.iter().any(|e| e.pos < end && at < e.ref_end()) {
        return None;
    }
    let (mut reference, mut read) = (0, 0);
    for &(op, n) in &hap.cigar {
        let n = n as usize;
        if op.consumes_ref() && at < reference + n {
            if !op.consumes_read() {
                return None;
            }
            let at = read + at - reference;
            let rest = hap.seq.get(at + x.reference.len()..)?;
            return Some([&hap.seq[..at], &x.alt, rest].concat());
        }
        reference += if op.consumes_ref() { n } else { 0 };
        read += if op.consumes_read() { n } else { 0 };
    }
    None
}

/// The reads clipped to the window: those to genotype with, and those that
/// only count for depth.
fn window_reads(reads: Vec<Read>, start: i64, end: i64, mapq: u8) -> (Vec<Read>, Vec<Read>) {
    let clipped = reads
        .into_iter()
        .filter_map(|mut r| r.clip_to(start, end).then_some(r));
    // GATK drops stubs shorter than 10 bases, and sets reads whose mate
    // maps to another contig aside: they count in DP and RAW_MQandDP.
    let long = |r: &Read| r.seq.len() - r.leading_soft_clip() - r.trailing_soft_clip() >= 10;
    let counts = |r: &Read| r.mapq >= mapq && !r.mate_elsewhere();
    let (mut used, mut aside): (Vec<_>, Vec<_>) = clipped.filter(long).partition(counts);
    // GATK sorts again here (`AssemblyRegion.trim`), since clipping moves reads to a
    // common start. The likelihoods of a genotype are added up in this order.
    used.sort_by(read_coordinate_cmp);
    // Those aside are a set in GATK: a record that stands in the input twice counts once.
    aside.sort_by(read_coordinate_cmp);
    let mut set: Vec<Read> = Vec::with_capacity(aside.len());
    for read in aside {
        let close = set.iter().rev();
        let mut close = close.take_while(|x| read_coordinate_cmp(x, &read).is_eq());
        if !close.any(|x| same_record(x, &read)) {
            set.push(read);
        }
    }
    (used, set)
}

/// Whether two reads that are equal in rank are equal in all else too.
fn same_record(a: &Read, b: &Read) -> bool {
    a.tags == b.tags && a.cigar[..] == b.cigar[..] && a.seq == b.seq && a.qual == b.qual
}

/// The log10 likelihood of each read given each haplotype. Reads that fit none of
/// them are left out. `haps` is sorted, so that the PairHMM can reuse the columns
/// of a shared prefix.
fn score_reads(
    reads: Vec<Read>,
    haps: &[Hap],
    ref_idx: usize,
    args: &LikelihoodArgs,
) -> (Vec<Read>, Vec<Vec<f64>>) {
    let bases: usize = reads.iter().map(|r| r.seq.len()).sum();
    let cells = bases * haps.iter().map(|h| h.seq.len()).sum::<usize>();
    let (reads, rows) = if cells > SHARED_CELLS && reads.len() > 1 && crew::has_help() {
        // Each thread goes on from one haplotype to the next, so the pieces are reads.
        let pieces = cells.div_ceil(PIECE_CELLS).min(reads.len());
        let reads = Arc::new(reads);
        let piece = {
            let reads = Arc::clone(&reads);
            let haps: Vec<Vec<u8>> = haps.iter().map(|h| h.seq.clone()).collect();
            let args = args.clone();
            move |i: usize| {
                let n = reads.len();
                let own = &reads[i * n / pieces..(i + 1) * n / pieces];
                let haps: Vec<&[u8]> = haps.iter().map(Vec::as_slice).collect();
                score(own, &haps, ref_idx, &args)
            }
        };
        let rows = crew::share(pieces, piece);
        let rows: Vec<_> = rows.into_iter().flatten().collect();
        let reads = Arc::try_unwrap(reads).unwrap_or_else(|reads| (*reads).clone());
        (reads, rows)
    } else {
        let haps: Vec<&[u8]> = haps.iter().map(|h| h.seq.as_slice()).collect();
        let rows = score(&reads, &haps, ref_idx, args);
        (reads, rows)
    };
    let scored = reads.into_iter().zip(rows);
    scored.filter_map(|(read, row)| Some((read, row?))).unzip()
}

/// From this many cells of the PairHMM on, the threads of a run share the reads of a
/// region: about a tenth of a second for one.
const SHARED_CELLS: usize = 50_000_000;

/// The cells of one piece of it.
const PIECE_CELLS: usize = 10_000_000;

/// The likelihoods of each read given each haplotype; `None` for one that fits none.
fn score(
    reads: &[Read],
    haps: &[&[u8]],
    ref_idx: usize,
    args: &LikelihoodArgs,
) -> Vec<Option<Vec<f64>>> {
    thread_local! {
        /// Kept from region to region for its buffers.
        static HMM: RefCell<(GklPairHmm, HmmInput)> = RefCell::default();
    }
    HMM.with(|hmm| {
        let hmm = &mut hmm.borrow_mut();
        let one = |read| score_read(hmm, read, haps, ref_idx, args);
        reads.iter().map(one).collect()
    })
}

fn score_read(
    (hmm, input): &mut (GklPairHmm, HmmInput),
    read: &Read,
    haps: &[&[u8]],
    ref_idx: usize,
    args: &LikelihoodArgs,
) -> Option<Vec<f64>> {
    input.load(read, args);
    hmm.load_read(
        &input.bases,
        &input.quals,
        &input.ins,
        &input.del,
        &input.gcp,
    );
    let mut row: Vec<f64> = haps.iter().map(|h| hmm.log10_likelihood(h)).collect();
    // GATK normalizeLikelihoods: no likelihood more than the mismapping
    // rate below the best one, which may be the reference haplotype
    // unless the normalizing is not symmetric.
    if let Some(cap) = args.mismapping {
        let best = row
            .iter()
            .enumerate()
            .filter(|&(h, _)| args.symmetric || h != ref_idx)
            .map(|(_, &v)| v)
            .fold(f64::NEG_INFINITY, f64::max);
        let floor = best + cap;
        for v in &mut row {
            if *v < floor {
                *v = floor;
            }
        }
    }
    let best = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // GATK filterPoorlyModeledEvidence: at most 2 expected errors (capped).
    let errors = (read.seq.len() as f64 * args.expected_error_rate)
        .ceil()
        .min(2.0);
    let min_true = errors * -4.0;
    (best >= min_true).then_some(row)
}

/// Bases, base qualities and gap penalties as GATK gives them to the PairHMM.
#[derive(Default)]
struct HmmInput {
    bases: Vec<u8>,
    quals: Vec<u8>,
    ins: Vec<u8>,
    del: Vec<u8>,
    gcp: Vec<u8>,
}

impl HmmInput {
    fn load(&mut self, r: &Read, args: &LikelihoodArgs) {
        let Self {
            bases,
            quals,
            ins,
            del,
            gcp,
        } = self;
        for v in [&mut *bases, quals, ins, del, gcp] {
            v.clear();
        }
        let n = r.seq.len();
        bases.extend(r.seq.iter().map(|&b| match b.to_ascii_uppercase() {
            x @ (b'A' | b'C' | b'G' | b'T') => x,
            _ => b'N',
        }));
        let cap = if args.cap_to_mapq { r.mapq } else { u8::MAX };
        quals.extend(r.qual.iter().map(|&q| match q.min(cap) {
            q if q < args.base_quality_threshold => 6,
            q => q,
        }));
        match &r.indel_qual {
            Some(q) => {
                ins.extend_from_slice(&q.insertion);
                del.extend_from_slice(&q.deletion);
            }
            None => {
                ins.resize(n, DEFAULT_INDEL_QUAL);
                del.resize(n, DEFAULT_INDEL_QUAL);
            }
        }
        gcp.resize(n, args.gap_continuation);
        // A read that the model does not take keeps its qualities.
        let _ = pcr_error::adjust_in_place(bases, ins, del, args.pcr);
        // GATK `capMinimumReadQualities`.
        for q in ins.iter_mut().chain(del) {
            *q = (*q).max(6);
        }
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_clipped_to_one_start_are_sorted_by_name() {
        let read = |name: &str, start: i64| Read {
            name: name.as_bytes().to_vec().into(),
            start,
            mapq: 60,
            cigar: vec![(crate::calling::read::Op::M, 40)].into(),
            seq: vec![b'A'; 40].into(),
            qual: vec![30; 40].into(),
            ..Read::default()
        };
        let reads = vec![read("c", 80), read("a", 90), read("b", 95), read("0", 101)];
        let (used, aside) = window_reads(reads, 100, 130, 20);
        let names: Vec<&[u8]> = used.iter().map(|r| &r.name[..]).collect();
        assert_eq!(names, [&b"a"[..], b"b", b"c", b"0"]);
        assert!(aside.is_empty());
    }

    #[test]
    fn a_given_allele_goes_into_the_best_haplotypes() {
        // Long enough for the realignment to find the change again.
        let mut bases: Vec<u8> = (0..60u32)
            .map(|i| b"ACGT"[(i * i / 3 % 4) as usize])
            .collect();
        (bases[20], bases[30], bases[31]) = (b'A', b'C', b'G');
        let whole = |seq: &[u8], score| Hap {
            seq: seq.to_vec(),
            events: Vec::new(),
            cigar: vec![(crate::calling::read::Op::M, 60)],
            score,
        };
        let mut haps = vec![whole(&bases, 0.0)];
        let event = |start, reference: &[u8], alt: &[u8]| Event {
            start,
            reference: reference.to_vec(),
            alt: alt.to_vec(),
        };
        let mut insert = |given: &[Event]| -> Vec<Vec<u8>> {
            let window = (1_000, &bases[..]);
            insert_alleles(&mut haps, 0, given, window, &CallConfig::default());
            haps.iter().map(|h| h.seq.clone()).collect()
        };
        let (snp, deletion) = (event(1_020, b"A", b"T"), event(1_030, b"CG", b"C"));
        let found = insert(&[snp.clone(), event(1_040, b"A", b"*")]);
        assert_eq!(found.len(), 2);
        assert_eq!(found[1][20], b'T');
        // The one that is there is not put in again, and the other into both.
        let found = insert(&[snp, deletion]);
        assert_eq!(found.len(), 4);
        assert!(found[2].len() == 59 && found[3].len() == 59);
        assert!(found[2][20] == b'A' && found[3][20] == b'T');
        // Nothing fits where the haplotype has another event.
        let last = haps.last().unwrap();
        assert!(with_event(last, &event(1_020, b"A", b"G"), 1_000).is_none());
    }

    #[test]
    fn a_read_set_aside_counts_once() {
        let read = |tags: u64, mapq: u8| Read {
            name: b"a".to_vec().into(),
            start: 100,
            mapq,
            cigar: vec![(crate::calling::read::Op::M, 40)].into(),
            seq: vec![b'A'; 40].into(),
            qual: vec![30; 40].into(),
            tags,
            ..Read::default()
        };
        // A copy, one of another read group, and two that are genotyped with.
        let reads = vec![read(1, 9), read(2, 9), read(1, 9), read(1, 60), read(1, 60)];
        let (used, aside) = window_reads(reads, 90, 150, 20);
        assert_eq!((used.len(), aside.len()), (2, 2));
        // Also where one of the same rank but other qualities is between them.
        let mut other = read(1, 9);
        other.qual = vec![20; 40].into();
        let (_, aside) = window_reads(vec![read(1, 9), other, read(1, 9)], 90, 150, 20);
        assert_eq!(aside.len(), 2);
    }
}
