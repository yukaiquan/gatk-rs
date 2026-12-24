//! General HaplotypeCaller driver: single sample BAM/CRAM -> GVCF.
//!
//! Work is split per contig into two passes that both run on a worker pool:
//! 1. raw activity per position in fixed windows, smoothed and partitioned
//!    into assembly regions sequentially;
//! 2. regions grouped into chunks, each chunk called independently, results
//!    written in order through the GVCF block writer.

use super::caller::{self, CallConfig, VarRecord};
use super::io::{Alignments, Error, Reference};
use super::pileup::{self, Pileup, RefSite, Region};
use super::read::{self, Op, Read, flag};
use super::vcfout::{self, GvcfWriter, VcfWriter};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::sync::{Arc, Mutex};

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

struct Ctx {
    reference: Reference,
    alignments: Alignments,
}

fn load_reads(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    lo: i64,
    hi: i64,
) -> Result<Vec<Read>, Error> {
    let raw = ctx
        .alignments
        .fetch(&ctx.reference, tid, lo - READ_MARGIN, hi)?;
    let raw: Vec<Read> = raw
        .into_iter()
        .filter(|r| r.passes_default_filters(cfg.min_mapq))
        .collect();
    let ds = read::downsample_per_start(raw, cfg.max_reads_per_start);
    Ok(ds
        .into_iter()
        .filter(|r| r.end() > lo && r.start < hi)
        .collect())
}

fn well_defined_fragment(r: &Read) -> bool {
    if r.tlen == 0
        || r.flags & flag::PAIRED == 0
        || r.flags & (flag::UNMAPPED | flag::MATE_UNMAPPED) != 0
    {
        return false;
    }
    let mate_rev = r.flags & flag::MATE_REVERSE != 0;
    if r.is_reverse() == mate_rev {
        return false;
    }
    if r.is_reverse() {
        r.end() > r.mate_start + 1
    } else {
        r.start <= r.start + r.tlen.abs()
    }
}

/// GATK finalizeRegion without the region clip: low-quality tails, soft
/// clips, adaptor clipping, then overlapping-mate base quality correction.
fn finalize(reads: Vec<Read>, cfg: &HcConfig) -> Vec<Read> {
    let mut out = Vec::with_capacity(reads.len());
    for mut r in reads {
        if !r.clip_low_qual_ends(cfg.min_tail_qual) {
            continue;
        }
        let wd = well_defined_fragment(&r);
        if wd {
            r.revert_soft_clips();
        } else {
            let a = r.leading_soft_clip();
            let b = r.seq.len() - r.trailing_soft_clip();
            if a >= b || !r.clip_read_bases(a, b) {
                continue;
            }
        }
        if wd {
            let ok = if r.is_reverse() {
                r.clip_to(r.mate_start, i64::MAX / 4)
            } else {
                let b = r.start + r.tlen.abs();
                r.clip_to(i64::MIN / 4, b)
            };
            if !ok {
                continue;
            }
        }
        if r.seq.is_empty() {
            continue;
        }
        out.push(r);
    }
    out.sort_by_key(|r| r.start);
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
        if r.flags & flag::PAIRED == 0
            || r.flags & flag::MATE_UNMAPPED != 0
            || r.mate_start < 0
            || r.mate_start >= r.end()
        {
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

enum Out {
    Activity(Vec<(i64, f64, u32)>),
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
    lo: i64,
    hi: i64,
) -> Result<Vec<(i64, f64, u32)>, Error> {
    let reads = load_reads(ctx, cfg, tid, lo, hi)?;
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
        );
        if p.0 > 0.0 || p.1 > 1 {
            out.push((pos, p.0, p.1));
        }
    }
    Ok(out)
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
            let mate_elsewhere = c.flags & flag::PAIRED != 0
                && c.flags & flag::MATE_UNMAPPED == 0
                && c.mate_tid != Some(c.tid);
            c.seq.len() - c.leading_soft_clip() - c.trailing_soft_clip() >= 10
                && c.mapq >= 20
                && !mate_elsewhere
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

fn region_reads(reads: &[Read], r: &Region) -> Vec<Read> {
    let mut v = Vec::new();
    for x in reads {
        if x.start >= r.padded_end {
            break;
        }
        if x.end() <= r.padded_start {
            continue;
        }
        let mut c = x.clone();
        if c.clip_to(r.padded_start, r.padded_end) && !c.seq.is_empty() {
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
    let reads = finalize(load_reads(ctx, cfg, tid, lo, hi)?, cfg);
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
    let header = vcfout::gvcf_header(&contigs, &sample, command, cfg.ploidy == 2);
    let writer = VcfWriter::create(output, &header, &contigs)?;
    let mut gw = GvcfWriter::new(
        writer,
        contigs.iter().map(|c| c.0.clone()).collect(),
        cfg.ploidy,
    );
    gw.bp_resolution = cfg.bp_resolution;

    let threads = cfg.threads.max(1);
    let (tx, rx) = mpsc::channel::<Task>();
    let rx = Arc::new(Mutex::new(rx));
    let ref_path: PathBuf = reference.to_path_buf();
    let in_path: PathBuf = input.to_path_buf();
    let mut handles = Vec::new();
    for _ in 0..threads {
        let rx = Arc::clone(&rx);
        let cfg = cfg.clone();
        let (rp, ip) = (ref_path.clone(), in_path.clone());
        handles.push(std::thread::spawn(move || -> Result<(), Error> {
            let reference = Reference::open(&rp)?;
            let alignments = Alignments::open(&ip, &reference)?;
            let mut ctx = Ctx {
                reference,
                alignments,
            };
            loop {
                let task = rx.lock().unwrap().recv();
                let Ok((i, job, back)) = task else {
                    return Ok(());
                };
                let r = match job {
                    Job::Activity { tid, lo, hi } => {
                        activity_job(&mut ctx, &cfg, tid, lo, hi).map(Out::Activity)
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
    let result = (|| -> Result<(), Error> {
        for &(tid, s0, s1) in &spans {
            let clen = contigs[tid].1;
            // Pass 1: raw activity of every locus in the interval.
            let a0 = s0;
            let a1 = s1;
            let mut jobs = Vec::new();
            let mut w = a0;
            while w < a1 {
                let e = (w + window).min(a1);
                jobs.push(Job::Activity { tid, lo: w, hi: e });
                w = e;
            }
            // Windows arrive in order and are partitioned as they come, so
            // only one window of activity is held at a time.
            let mut part = pileup::Partitioner::new(clen);
            let (mut raw, mut mult) = (Vec::new(), Vec::new());
            run_ordered(&pool, jobs, |o, job| {
                if let (Out::Activity(v), Job::Activity { lo, hi, .. }) = (o, job) {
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
                Ok(())
            })?;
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
            let mut state: Upstream = Vec::new();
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
                if reach(&c.assumed) != reach(&state) {
                    let ctx = match &mut serial {
                        Some(x) => x,
                        None => serial.insert(Ctx {
                            reference: Reference::open(reference)?,
                            alignments: Alignments::open(input, &reference0)?,
                        }),
                    };
                    c = call_job(
                        ctx,
                        cfg,
                        tid,
                        &regions[warm..],
                        0,
                        std::mem::take(&mut state),
                    )?;
                }
                state = c.after;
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
