//! General HaplotypeCaller driver: single sample BAM/CRAM -> GVCF.
//!
//! Work is split per contig into two passes that both run on a worker pool:
//! 1. raw activity per position in fixed windows, smoothed and partitioned
//!    into assembly regions sequentially;
//! 2. regions grouped into chunks, each chunk called independently, results
//!    written in order through the GVCF block writer.

use super::caller::{self, CallConfig, VarRecord};
use super::io::{Alignments, Error, Reference};
use super::jmath::{GATK_SEED, JavaRandom};
use super::pileup::{self, Pileup, RefSite, Region};
use super::read::{self, Op, Read, flag};
use super::vcfout::{GvcfWriter, VcfWriter};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::sync::{Arc, Mutex, RwLock};

#[derive(Clone)]
pub struct HcConfig {
    pub ploidy: usize,
    pub min_mapq: u8,
    pub max_reads_per_start: usize,
    pub min_tail_qual: u8,
    pub min_activity_bq: u8,
    pub threads: usize,
    pub window: i64,
    pub call: CallConfig,
    /// Optional [start, end) intervals per contig index.
    pub intervals: Option<Vec<(usize, i64, i64)>>,
    /// Write one record per reference position (-ERC BP_RESOLUTION).
    pub bp_resolution: bool,
}

impl Default for HcConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            min_mapq: 20,
            max_reads_per_start: 50,
            min_tail_qual: 9,
            min_activity_bq: 10,
            threads: 1,
            window: 200_000,
            call: CallConfig::default(),
            intervals: None,
            bp_resolution: false,
        }
    }
}

const READ_MARGIN: i64 = 1000;

/// Smallest window when a small input is cut finer for several threads.
const MIN_WINDOW: i64 = 10_000;

/// A chunk rebuilds the upstream deletions from the previous chunk's active
/// regions that end within this distance of it.
const WARM_UP: i64 = 500;

/// How far beyond its intervals GATK reads (`--assembly-region-padding`).
const PADDING: i64 = 100;

/// The reads that stay at each (contig, start) where more than
/// `max_reads_per_start` reads start.
type Kept = HashMap<(usize, i64), Vec<u32>>;

/// Sorted, separate stretches [start, end) of each contig.
type Shards = Vec<Vec<(i64, i64)>>;

/// What every worker needs of the reads as a whole.
#[derive(Clone)]
struct Shared {
    /// Filled position by position in reference order: GATK draws from one
    /// random generator for the whole run.
    kept: Arc<RwLock<Kept>>,
    /// Padded intervals by contig, sorted and joined; `None` for all reads.
    shards: Option<Arc<Shards>>,
}

impl Shared {
    fn new(cfg: &HcConfig, contigs: usize) -> Self {
        let shards = cfg.intervals.as_ref().map(|intervals| {
            let mut by_contig: Shards = vec![Vec::new(); contigs];
            for &(tid, s, e) in intervals {
                let (s, e) = (s - PADDING, e + PADDING);
                match by_contig[tid].last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => by_contig[tid].push((s, e)),
                }
            }
            Arc::new(by_contig)
        });
        Self {
            kept: Arc::default(),
            shards,
        }
    }

    /// Whether GATK, reading only its padded intervals, sees the read.
    fn sees(&self, r: &Read) -> bool {
        let Some(shards) = &self.shards else {
            return true;
        };
        let v = &shards[r.tid];
        let i = v.partition_point(|&(_, e)| e <= r.start);
        v.get(i).is_some_and(|&(s, _)| s < r.end())
    }
}

struct Ctx {
    reference: Reference,
    alignments: Alignments,
    shared: Shared,
}

impl Ctx {
    /// Reads overlapping [lo, hi) that pass the filters, in file order.
    fn fetch(&mut self, cfg: &HcConfig, tid: usize, lo: i64, hi: i64) -> Result<Vec<Read>, Error> {
        let mut reads = self.alignments.fetch(&self.reference, tid, lo, hi)?;
        reads.retain(|r| r.passes_default_filters(cfg.min_mapq) && self.shared.sees(r));
        Ok(reads)
    }
}

/// The reads for [lo, hi), and every start (with its number of reads) where
/// more reads start than may stay. Those are thinned out as `Shared::kept`
/// says; `undecided` is set when that does not hold one of them yet.
struct Loaded {
    reads: Vec<Read>,
    crowded: Vec<(i64, u32)>,
    undecided: bool,
}

/// `last` is the end of the starts to look at for `crowded`, `hi` or more.
fn load_reads(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    (lo, hi): (i64, i64),
    last: i64,
) -> Result<Loaded, Error> {
    let from = lo - READ_MARGIN;
    let mut raw = ctx.fetch(cfg, tid, from, last)?;
    let max = cfg.max_reads_per_start;
    let mut out = Loaded {
        reads: Vec::new(),
        crowded: Vec::new(),
        undecided: false,
    };
    if max > 0 && raw.first().is_some_and(|r| r.start < from) {
        // Of the reads that start before `from` only the long ones are here;
        // counting the starts needs them all.
        let mut starts: Vec<i64> = raw.iter().map(|r| r.start).collect();
        starts.dedup();
        starts.retain(|&s| s < from);
        let rest = raw.split_off(raw.partition_point(|r| r.start < from));
        raw = ctx.fetch(cfg, tid, starts[0], from)?;
        raw.retain(|r| starts.binary_search(&r.start).is_ok());
        raw.extend(rest);
    }
    let kept = ctx.shared.kept.read().unwrap();
    let mut i = 0;
    while i < raw.len() {
        let start = raw[i].start;
        let n = raw[i..].iter().take_while(|r| r.start == start).count();
        let wanted = |r: &Read| r.end() > lo && r.start < hi;
        if max == 0 || n <= max {
            for r in &mut raw[i..i + n] {
                if wanted(r) {
                    out.reads.push(std::mem::take(r));
                }
            }
        } else {
            out.crowded.push((start, n as u32));
            match kept.get(&(tid, start)) {
                Some(slots) => {
                    let group = &raw[i..i + n];
                    out.reads.extend(
                        slots
                            .iter()
                            .map(|&k| &group[k as usize])
                            .filter(|r| wanted(r))
                            .cloned(),
                    );
                }
                None => out.undecided = true,
            }
        }
        i += n;
    }
    Ok(out)
}

/// A read clipped as GATK's `finalizeRegion` does before it cuts reads to
/// the region, with the alignment span it was read with: a region takes the
/// reads whose original alignment overlaps its padded span, so bases that
/// come back from a soft clip do not bring a read into a region.
struct Finalized {
    start: i64,
    end: i64,
    read: Read,
}

/// GATK `finalizeRegion` without the region clip, in GATK's order: soft
/// clips (reverted when the fragment is well defined, else removed),
/// low-quality ends, then adaptor sequence.
fn finalize(reads: Vec<Read>, cfg: &HcConfig) -> Vec<Finalized> {
    let mut out = Vec::with_capacity(reads.len());
    for mut r in reads {
        let (start, end) = (r.start, r.end());
        let ok = if r.well_defined_fragment() {
            r.revert_soft_clips()
        } else {
            r.hard_clip_soft_clips()
        };
        if ok
            && r.clip_low_qual_ends(cfg.min_tail_qual)
            && r.ref_len() > 0
            && r.clip_adaptor()
            && !r.seq.is_empty()
        {
            out.push(Finalized {
                start,
                end,
                read: r,
            });
        }
    }
    out
}

/// GATK `cleanOverlappingReadPairs`: `FragmentCollection.create` pairs
/// reads by name in coordinate order (a read whose mate starts past its end
/// is a singleton), then `FragmentUtils.adjustQualsOfOverlappingPairedFragments`
/// with half the PCR SNV quality (20): agreeing overlap bases are capped at
/// 20, disagreeing bases are set to 0 in both mates.
fn correct_overlaps(reads: &mut [Read]) {
    let mut open: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        if r.flags & flag::PAIRED == 0 || r.mate_unmapped() || r.mate_start >= r.end() {
            continue;
        }
        match open.remove(&r.name) {
            Some(j) => pairs.push((j, i)),
            None => {
                open.insert(r.name.clone(), i);
            }
        }
    }
    for (a, b) in pairs {
        let soft = |r: &Read| r.start - r.leading_soft_clip() as i64;
        let (f, s) = if soft(&reads[a]) < soft(&reads[b]) {
            (a, b)
        } else {
            (b, a)
        };
        if reads[f].end() <= reads[s].start || reads[f].tid != reads[s].tid {
            continue;
        }
        let Some((fi, op)) = index_for_ref(&reads[f], reads[s].start) else {
            continue;
        };
        if op == Op::S {
            continue;
        }
        let fe = index_for_ref(&reads[f], reads[f].end() - 1).map_or(0, |x| x.0);
        let se = index_for_ref(&reads[s], reads[s].end() - 1).map_or(0, |x| x.0);
        let si = index_for_ref(&reads[s], reads[s].start).map_or(0, |x| x.0);
        let n = (fe as i64 - fi as i64).min(se as i64 - si as i64) + 1;
        for k in 0..n.max(0) as usize {
            let (x, y) = (reads[f].seq[fi + k], reads[s].seq[si + k]);
            if x == y {
                reads[f].qual[fi + k] = reads[f].qual[fi + k].min(20);
                reads[s].qual[si + k] = reads[s].qual[si + k].min(20);
            } else {
                reads[f].qual[fi + k] = 0;
                reads[s].qual[si + k] = 0;
            }
        }
    }
}

/// GATK `ReadUtils.getReadIndexForReferenceCoordinate` (from the soft start;
/// soft clips consume reference positions).
fn index_for_ref(r: &Read, coord: i64) -> Option<(usize, Op)> {
    let mut rf = r.start - r.leading_soft_clip() as i64;
    if coord < rf {
        return None;
    }
    let mut rd = 0usize;
    for &(o, l) in &r.cigar {
        let (frd, frf) = (rd, rf);
        if o.consumes_read() {
            rd += l as usize;
        }
        if o.consumes_ref() || o == Op::S {
            rf += i64::from(l);
        }
        if frf <= coord && coord < rf {
            return Some((
                frd + if o.consumes_read() {
                    (coord - frf) as usize
                } else {
                    0
                },
                o,
            ));
        }
    }
    None
}

#[derive(Clone)]
enum Job {
    Activity {
        tid: usize,
        lo: i64,
        hi: i64,
        /// Look for crowded starts up to here (`hi`, or the end of the
        /// padded interval for its last window).
        last: i64,
    },
    /// Call `regions[warm..]`. The `warm` regions before them (the end of
    /// the previous chunk) are called only to rebuild the upstream deletions;
    /// `upstream` is the exact state to start from when it is known.
    Call {
        tid: usize,
        regions: Vec<Region>,
        warm: usize,
        upstream: Vec<(i64, i64)>,
    },
}

/// Upstream deletions (GATK keeps them from one region to the next).
type Upstream = Vec<(i64, i64)>;

/// What a chunk produced, with the upstream deletions it assumed at its
/// first region and the ones it leaves behind.
struct Called {
    items: Vec<Item>,
    assumed: Upstream,
    after: Upstream,
}

/// One window of pass 1.
struct Activity {
    /// Position, probability and copies of the loci that are not all zero;
    /// `None` when a crowded start in reach was not thinned out yet.
    loci: Option<Vec<(i64, f64, u32)>>,
    crowded: Vec<(i64, u32)>,
}

enum Out {
    Activity(Activity),
    Call(Called),
}

pub enum Item {
    Ref(RefSite, u8),
    Var(VarRecord),
}

fn activity_job(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    (lo, hi): (i64, i64),
    last: i64,
) -> Result<Activity, Error> {
    let Loaded {
        reads,
        crowded,
        undecided,
    } = load_reads(ctx, cfg, tid, (lo, hi), last)?;
    if undecided {
        return Ok(Activity {
            loci: None,
            crowded,
        });
    }
    let refs = ctx.reference.fetch(tid, lo, hi)?;
    let pile = Pileup::build(&reads, lo, hi);
    let mut out = Vec::new();
    for pos in lo..hi {
        let e = pile.at(pos);
        if e.is_empty() {
            continue;
        }
        let p = pileup::activity_at(
            e,
            &reads,
            refs[(pos - lo) as usize],
            cfg.ploidy,
            cfg.min_activity_bq,
            cfg.call.priors,
        );
        if p.0 > 0.0 || p.1 > 1 {
            out.push((pos, p.0, p.1));
        }
    }
    Ok(Activity {
        loci: Some(out),
        crowded,
    })
}

/// GATK `ReferenceConfidenceModel.calculateRefConfidence` over [from, to)
/// with the reference haplotype spanning [h0, h1); the indel
/// informativeness cache lives for one call, as in GATK.
#[allow(clippy::too_many_arguments)]
fn ref_model(
    out: &mut Vec<Item>,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    (from, to): (i64, i64),
    (h0, h1): (i64, i64),
    skip: &[i64],
    ploidy: usize,
) {
    if from >= to {
        return;
    }
    let hap = &refs[(h0 - ref_lo) as usize..(h1 - ref_lo) as usize];
    let pile = Pileup::build(reads, from, to);
    let mut cache: Vec<Option<Vec<bool>>> = vec![None; reads.len()];
    for pos in from..to {
        if skip.contains(&pos) {
            continue;
        }
        let site = pileup::ref_confidence(pile.at(pos), reads, hap, h0, pos, ploidy, &mut cache);
        out.push(Item::Ref(site, refs[(pos - ref_lo) as usize]));
    }
}

/// GATK `filterNonPassingReads`: drop reads shorter than 10 bases without
/// soft clips, below mapping quality 20, or whose mate maps to another contig.
fn passing(reads: Vec<Read>) -> Vec<Read> {
    reads
        .into_iter()
        .filter(|c| {
            c.seq.len() - c.leading_soft_clip() - c.trailing_soft_clip() >= 10
                && c.mapq >= 20
                && !c.mate_elsewhere()
        })
        .collect()
}

/// GATK `referenceModelForNoVariation` on a flank [s, e) of region `r`
/// (`AssemblyRegion.trim(span, 100)`: reads clipped to the flank padded by
/// 100 within the region's padded span).
#[allow(clippy::too_many_arguments)]
fn flank_model(
    out: &mut Vec<Item>,
    rr: &[Read],
    refs: &[u8],
    ref_lo: i64,
    r: &Region,
    (s, e): (i64, i64),
    clen: i64,
    ploidy: usize,
) {
    if s >= e {
        return;
    }
    let p0 = (s - 100).max(0).max(r.padded_start);
    let p1 = (e + 100).min(clen).min(r.padded_end);
    let mut v = Vec::new();
    for x in rr {
        let mut c = x.clone();
        if c.clip_to(p0, p1) && !c.seq.is_empty() {
            v.push(c);
        }
    }
    v.sort_by(caller::read_coordinate_cmp);
    let v = passing(v);
    ref_model(out, &v, refs, ref_lo, (s, e), (p0, p1), &[], ploidy);
}

fn region_reads(reads: &[Finalized], r: &Region) -> Vec<Read> {
    let mut v = Vec::new();
    for x in reads {
        if x.start >= r.padded_end {
            break;
        }
        if x.end <= r.padded_start {
            continue;
        }
        let mut c = x.read.clone();
        if c.clip_to(r.padded_start, r.padded_end) && !c.seq.is_empty() && c.ref_len() > 0 {
            v.push(c);
        }
    }
    // GATK corrects overlapping mates after clipping them to the region.
    v.sort_by(caller::read_coordinate_cmp);
    correct_overlaps(&mut v);
    v
}

fn call_job(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    regions: &[Region],
    warm: usize,
    upstream: Upstream,
) -> Result<Called, Error> {
    let lo = regions.iter().map(|r| r.padded_start).min().unwrap();
    let hi = regions.iter().map(|r| r.padded_end).max().unwrap();
    let loaded = load_reads(ctx, cfg, tid, (lo, hi), hi)?;
    if loaded.undecided {
        return Err("reads were called before they were downsampled".into());
    }
    let reads = finalize(loaded.reads, cfg);
    let clen = ctx.reference.contigs[tid].len;
    let ref_lo = (lo - READ_MARGIN).max(0);
    let ref_hi = (hi + READ_MARGIN).min(clen);
    let refs = ctx.reference.fetch(tid, ref_lo, ref_hi)?;
    let mut out = Vec::new();
    let mut upstream = upstream;
    let mut assumed = upstream.clone();
    for (i, r) in regions.iter().enumerate() {
        if i < warm {
            // Warm-up: only the upstream deletions matter.
            if r.active {
                let rr = region_reads(&reads, r);
                caller::call_region(r, &rr, &refs, ref_lo, &cfg.call, &mut upstream);
            }
            if i + 1 == warm {
                assumed = upstream.clone();
            }
            continue;
        }
        let rr = region_reads(&reads, r);
        let whole = (r.padded_start, r.padded_end);
        if !r.active {
            let v = passing(rr);
            ref_model(
                &mut out,
                &v,
                &refs,
                ref_lo,
                (r.start, r.end),
                whole,
                &[],
                cfg.ploidy,
            );
            continue;
        }
        let res = caller::call_region(r, &rr, &refs, ref_lo, &cfg.call, &mut upstream);
        let Some((vs0, vs1)) = res.span else {
            let v = passing(rr);
            ref_model(
                &mut out,
                &v,
                &refs,
                ref_lo,
                (r.start, r.end),
                whole,
                &[],
                cfg.ploidy,
            );
            continue;
        };
        flank_model(
            &mut out,
            &rr,
            &refs,
            ref_lo,
            r,
            (r.start, vs0),
            clen,
            cfg.ploidy,
        );
        // Callable span: records replace the reference model at their starts.
        let starts: Vec<i64> = res.records.iter().map(|v| v.pos).collect();
        let mut rc = Vec::new();
        ref_model(
            &mut rc,
            &res.reads,
            &refs,
            ref_lo,
            (vs0, vs1),
            res.window,
            &starts,
            cfg.ploidy,
        );
        let mut recs = res.records.into_iter().peekable();
        for item in rc {
            let Item::Ref(ref site, _) = item else {
                unreachable!()
            };
            while recs.peek().is_some_and(|v| v.pos < site.pos) {
                out.push(Item::Var(recs.next().unwrap()));
            }
            out.push(item);
        }
        out.extend(recs.map(Item::Var));
        flank_model(
            &mut out,
            &rr,
            &refs,
            ref_lo,
            r,
            (vs1, r.end),
            clen,
            cfg.ploidy,
        );
    }
    Ok(Called {
        items: out,
        assumed,
        after: upstream,
    })
}

/// Run `jobs` on the pool and hand results to `sink` in job order.
fn run_ordered(
    pool: &Pool,
    jobs: Vec<Job>,
    mut sink: impl FnMut(Out, Job) -> Result<(), Error>,
) -> Result<(), Error> {
    let n = jobs.len();
    let mut kept: Vec<Option<Job>> = jobs.iter().map(|j| Some(j.clone())).collect();
    let (rtx, rrx) = mpsc::channel::<(usize, Result<Out, Error>)>();
    let mut pending: BTreeMap<usize, Out> = BTreeMap::new();
    let mut next = 0usize;
    let mut sent = 0usize;
    let mut it = jobs.into_iter().enumerate();
    let max_in_flight = pool.size * 3;
    while next < n {
        while sent < n && sent - next < max_in_flight {
            let (i, j) = it.next().unwrap();
            pool.tx
                .send((i, j, rtx.clone()))
                .map_err(|_| "worker pool stopped")?;
            sent += 1;
        }
        let (i, r) = rrx.recv().map_err(|_| "worker pool stopped")?;
        pending.insert(i, r?);
        while let Some(o) = pending.remove(&next) {
            sink(o, kept[next].take().unwrap())?;
            next += 1;
        }
    }
    Ok(())
}

type Task = (usize, Job, mpsc::Sender<(usize, Result<Out, Error>)>);

struct Pool {
    tx: mpsc::Sender<Task>,
    size: usize,
}

pub fn run(
    reference: &Path,
    input: &Path,
    output: &Path,
    cfg: &HcConfig,
    command: &str,
) -> Result<(), Error> {
    let reference0 = Reference::open(reference)?;
    let probe = Alignments::open(input, &reference0)?;
    let sample = probe.sample.clone();
    drop(probe);
    let contigs: Vec<(String, i64)> = reference0
        .contigs
        .iter()
        .map(|c| (c.name.clone(), c.len))
        .collect();
    let header = super::header::haplotype_caller(&contigs, &sample, command, cfg.ploidy == 2);
    let writer = VcfWriter::create(output, &header, &contigs)?;
    let mut gw = GvcfWriter::new(
        writer,
        contigs.iter().map(|c| c.0.clone()).collect(),
        cfg.ploidy,
    );
    gw.bp_resolution = cfg.bp_resolution;

    let shared = Shared::new(cfg, contigs.len());
    let threads = cfg.threads.max(1);
    let (tx, rx) = mpsc::channel::<Task>();
    let rx = Arc::new(Mutex::new(rx));
    let ref_path: PathBuf = reference.to_path_buf();
    let in_path: PathBuf = input.to_path_buf();
    let mut handles = Vec::new();
    for _ in 0..threads {
        let rx = Arc::clone(&rx);
        let cfg = cfg.clone();
        let shared = shared.clone();
        let (rp, ip) = (ref_path.clone(), in_path.clone());
        handles.push(std::thread::spawn(move || -> Result<(), Error> {
            let reference = Reference::open(&rp)?;
            let alignments = Alignments::open(&ip, &reference)?;
            let mut ctx = Ctx {
                reference,
                alignments,
                shared,
            };
            loop {
                let task = rx.lock().unwrap().recv();
                let Ok((i, job, back)) = task else {
                    return Ok(());
                };
                let r = match job {
                    Job::Activity { tid, lo, hi, last } => {
                        activity_job(&mut ctx, &cfg, tid, (lo, hi), last).map(Out::Activity)
                    }
                    Job::Call {
                        tid,
                        regions,
                        warm,
                        upstream,
                    } => call_job(&mut ctx, &cfg, tid, &regions, warm, upstream).map(Out::Call),
                };
                let _ = back.send((i, r));
            }
        }));
    }
    let pool = Pool { tx, size: threads };

    let spans: Vec<(usize, i64, i64)> = match &cfg.intervals {
        Some(v) => v.clone(),
        None => contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (i, 0, c.1))
            .collect(),
    };
    // One window per job. With several threads, a small genome or interval
    // list is cut finer so that every thread gets work; the output does not
    // depend on the window.
    let total: i64 = spans.iter().map(|&(_, a, b)| b - a).sum();
    let window = if threads > 1 {
        (total / (threads as i64 * 16)).clamp(MIN_WINDOW.min(cfg.window), cfg.window)
    } else {
        cfg.window
    };
    // Opened when a chunk has to be called again from the exact state.
    let mut serial: Option<Ctx> = None;
    // GATK draws the reads that stay at a crowded start from one generator,
    // start by start in the order it reads them.
    let mut rng = JavaRandom::new(GATK_SEED);
    let mut decided: Option<(usize, i64)> = None;
    // The upstream deletions, and the contig they are on.
    let mut state: (usize, Upstream) = (usize::MAX, Vec::new());
    let result = (|| -> Result<(), Error> {
        for &(tid, s0, s1) in &spans {
            if state.0 != tid {
                state = (tid, Vec::new());
            }
            let clen = contigs[tid].1;
            // Pass 1: raw activity of every locus in the interval.
            let a0 = s0;
            let a1 = s1;
            let mut jobs = Vec::new();
            let mut w = a0;
            while w < a1 {
                let e = (w + window).min(a1);
                jobs.push(Job::Activity {
                    tid,
                    lo: w,
                    hi: e,
                    last: if e == a1 { e + PADDING } else { e },
                });
                w = e;
            }
            // Windows are partitioned in order, a few at a time, so only
            // those are held in memory. A window with crowded starts comes
            // back empty; it is done again once the starts of its batch are
            // decided, in reference order.
            let mut part = pileup::Partitioner::new(clen);
            let (mut raw, mut mult) = (Vec::new(), Vec::new());
            for batch in jobs.chunks(threads * 4) {
                let mut loci: Vec<Option<Vec<(i64, f64, u32)>>> = Vec::with_capacity(batch.len());
                run_ordered(&pool, batch.to_vec(), |o, _| {
                    if let Out::Activity(a) = o {
                        for (start, n) in a.crowded {
                            if decided.is_none_or(|d| d < (tid, start)) {
                                decided = Some((tid, start));
                                let slots =
                                    read::reservoir(&mut rng, n, cfg.max_reads_per_start as u32);
                                shared.kept.write().unwrap().insert((tid, start), slots);
                            }
                        }
                        loci.push(a.loci);
                    }
                    Ok(())
                })?;
                let again: Vec<usize> = (0..loci.len()).filter(|&i| loci[i].is_none()).collect();
                let mut next = again.iter();
                let jobs = again.iter().map(|&i| batch[i].clone()).collect();
                run_ordered(&pool, jobs, |o, _| {
                    if let (Out::Activity(a), Some(&i)) = (o, next.next()) {
                        loci[i] = a.loci;
                    }
                    Ok(())
                })?;
                for (v, job) in loci.into_iter().zip(batch) {
                    let (Some(v), &Job::Activity { lo, hi, .. }) = (v, job) else {
                        return Err("a window's reads were not downsampled".into());
                    };
                    let n = (hi - lo) as usize;
                    raw.clear();
                    raw.resize(n, 0.0f64);
                    mult.clear();
                    mult.resize(n, 1u32);
                    for (p, x, m) in v {
                        raw[(p - lo) as usize] = x;
                        mult[(p - lo) as usize] = m;
                    }
                    part.feed(&raw, &mult, lo);
                }
            }
            let regions: Vec<Region> = part.finish();
            // Pass 2: chunks of consecutive regions. A chunk starts with the
            // active regions of the previous one that end near it, so that it
            // rebuilds the upstream deletions; the writer checks that guess
            // against the previous chunk and calls the chunk again from the
            // exact state when they differ, so the output does not depend on
            // the chunks.
            let mut jobs = Vec::new();
            let mut cur: Vec<Region> = Vec::new();
            let mut warm = 0;
            for r in regions {
                if cur.len() > warm && r.end - cur[warm].start > window {
                    let done = std::mem::take(&mut cur);
                    let lead: Vec<Region> = done[warm..]
                        .iter()
                        .filter(|p| p.active && p.padded_end + WARM_UP >= r.padded_start)
                        .copied()
                        .collect();
                    jobs.push(Job::Call {
                        tid,
                        regions: done,
                        warm,
                        upstream: Vec::new(),
                    });
                    warm = lead.len();
                    cur = lead;
                }
                cur.push(r);
            }
            if cur.len() > warm {
                jobs.push(Job::Call {
                    tid,
                    regions: cur,
                    warm,
                    upstream: Vec::new(),
                });
            }
            run_ordered(&pool, jobs, |o, job| {
                let Out::Call(mut c) = o else {
                    return Ok(());
                };
                let Job::Call { regions, warm, .. } = job else {
                    return Ok(());
                };
                // Only deletions reaching the chunk's first region matter.
                let from = regions[warm].padded_start;
                let reach = |u: &Upstream| {
                    let mut v: Upstream = u.iter().copied().filter(|&(_, e)| e > from).collect();
                    v.sort_unstable();
                    v
                };
                if reach(&c.assumed) != reach(&state.1) {
                    let ctx = match &mut serial {
                        Some(x) => x,
                        None => serial.insert(Ctx {
                            reference: Reference::open(reference)?,
                            alignments: Alignments::open(input, &reference0)?,
                            shared: shared.clone(),
                        }),
                    };
                    c = call_job(
                        ctx,
                        cfg,
                        tid,
                        &regions[warm..],
                        0,
                        std::mem::take(&mut state.1),
                    )?;
                }
                state.1 = c.after;
                for it in c.items {
                    match it {
                        Item::Ref(site, b) => gw.add_ref(tid, &site, b)?,
                        Item::Var(v) => gw.add_var(tid, &v)?,
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    })();
    drop(pool);
    for h in handles {
        match h.join() {
            Ok(Err(e)) if result.is_ok() => return Err(e),
            Err(_) if result.is_ok() => return Err("worker thread panicked".into()),
            _ => {}
        }
    }
    result?;
    gw.finish()
}
