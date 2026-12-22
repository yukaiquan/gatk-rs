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
use super::read::{self, Read, flag};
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
    correct_overlaps(&mut out);
    out
}

/// FragmentUtils.adjustQualsOfOverlappingPairedFragments with half the PCR
/// SNV quality (20): agreeing overlap bases are capped at 20, disagreeing
/// bases are set to 0 in both mates.
fn correct_overlaps(reads: &mut [Read]) {
    let mut by_name: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for (i, r) in reads.iter().enumerate() {
        if r.flags & flag::PAIRED != 0 && !r.name.is_empty() {
            by_name.entry(&r.name[..]).or_default().push(i);
        }
    }
    let pairs: Vec<(usize, usize)> = by_name
        .values()
        .filter(|v| v.len() == 2)
        .map(|v| (v[0], v[1]))
        .collect();
    for (a, b) in pairs {
        let (f, s) = if reads[a].start <= reads[b].start {
            (a, b)
        } else {
            (b, a)
        };
        if reads[s].start >= reads[f].end() {
            continue;
        }
        let Some(fi) = caller::read_index_at(&reads[f], reads[s].start) else {
            continue;
        };
        let si = reads[s].leading_soft_clip();
        let n = (reads[f].seq.len() - fi).min(reads[s].seq.len() - si);
        for k in 0..n {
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

enum Job {
    Activity { tid: usize, lo: i64, hi: i64 },
    Call { tid: usize, regions: Vec<Region> },
}

enum Out {
    Activity(Vec<(i64, f64)>),
    Call(Vec<Item>),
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
) -> Result<Vec<(i64, f64)>, Error> {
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
            refs[(pos - lo) as usize],
            cfg.ploidy,
            cfg.min_activity_bq,
        );
        if p > 1e-12 {
            out.push((pos, p));
        }
    }
    Ok(out)
}

fn ref_model(
    out: &mut Vec<Item>,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    from: i64,
    to: i64,
    skip: &[i64],
    ploidy: usize,
    realigned: bool,
) {
    if from >= to {
        return;
    }
    let pile = Pileup::build(reads, from, to);
    for pos in from..to {
        if skip.contains(&pos) {
            continue;
        }
        let site =
            pileup::ref_confidence(pile.at(pos), reads, refs, ref_lo, pos, ploidy, realigned);
        out.push(Item::Ref(site, refs[(pos - ref_lo) as usize]));
    }
}

fn ref_model_from(
    out: &mut Vec<Item>,
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    from: i64,
    to: i64,
    ploidy: usize,
) {
    if from >= to {
        return;
    }
    let mut pile = Pileup::build(reads, from, to);
    pileup::clear_after_indel(&mut pile, from);
    for pos in from..to {
        let site = pileup::ref_confidence(pile.at(pos), reads, refs, ref_lo, pos, ploidy, false);
        out.push(Item::Ref(site, refs[(pos - ref_lo) as usize]));
    }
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
    v
}

fn call_job(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    regions: &[Region],
) -> Result<Vec<Item>, Error> {
    let lo = regions.iter().map(|r| r.padded_start).min().unwrap();
    let hi = regions.iter().map(|r| r.padded_end).max().unwrap();
    let reads = finalize(load_reads(ctx, cfg, tid, lo, hi)?, cfg);
    let clen = ctx.reference.contigs[tid].len;
    let ref_lo = (lo - READ_MARGIN).max(0);
    let ref_hi = (hi + READ_MARGIN).min(clen);
    let refs = ctx.reference.fetch(tid, ref_lo, ref_hi)?;
    let mut out = Vec::new();
    for r in regions {
        let rr = region_reads(&reads, r);
        if !r.active {
            ref_model(
                &mut out,
                &rr,
                &refs,
                ref_lo,
                r.start,
                r.end,
                &[],
                cfg.ploidy,
                false,
            );
            continue;
        }
        let res = caller::call_region(r, &rr, &refs, ref_lo, &cfg.call);
        let Some((vs0, vs1)) = res.span else {
            ref_model(
                &mut out,
                &rr,
                &refs,
                ref_lo,
                r.start,
                r.end,
                &[],
                cfg.ploidy,
                false,
            );
            continue;
        };
        ref_model(
            &mut out,
            &rr,
            &refs,
            ref_lo,
            r.start,
            vs0,
            &[],
            cfg.ploidy,
            false,
        );
        // Callable span: records replace the reference model at their starts.
        let starts: Vec<i64> = res.records.iter().map(|v| v.pos).collect();
        let mut rc = Vec::new();
        ref_model(
            &mut rc, &res.reads, &refs, ref_lo, vs0, vs1, &starts, cfg.ploidy, true,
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
        // GATK clips the right flank's reads at its start, so the first base
        // there is not treated as next to the variant's indel.
        ref_model_from(&mut out, &rr, &refs, ref_lo, vs1, r.end, cfg.ploidy);
    }
    Ok(out)
}

/// Run `jobs` on the pool and hand results to `sink` in job order.
fn run_ordered(
    pool: &Pool,
    jobs: Vec<Job>,
    mut sink: impl FnMut(Out) -> Result<(), Error>,
) -> Result<(), Error> {
    let n = jobs.len();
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
            sink(o)?;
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
                    Job::Call { tid, regions } => {
                        call_job(&mut ctx, &cfg, tid, &regions).map(Out::Call)
                    }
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
    let result = (|| -> Result<(), Error> {
        for &(tid, s0, s1) in &spans {
            let clen = contigs[tid].1;
            // Pass 1: raw activity with smoothing context on both sides.
            let a0 = (s0 - 60).max(0);
            let a1 = (s1 + 400).min(clen);
            let mut jobs = Vec::new();
            let mut w = a0;
            while w < a1 {
                let e = (w + cfg.window).min(a1);
                jobs.push(Job::Activity { tid, lo: w, hi: e });
                w = e;
            }
            let mut raw = vec![0.0f64; (a1 - a0) as usize];
            run_ordered(&pool, jobs, |o| {
                if let Out::Activity(v) = o {
                    for (p, x) in v {
                        raw[(p - a0) as usize] = x;
                    }
                }
                Ok(())
            })?;
            let smooth = pileup::smooth(&raw);
            drop(raw);
            let off = (s0 - a0) as usize;
            let regions: Vec<Region> = pileup::partition(&smooth[off..], s0, clen)
                .into_iter()
                .filter(|r| r.start < s1)
                .map(|mut r| {
                    if r.end > s1 {
                        r.end = s1;
                    }
                    r
                })
                .collect();
            drop(smooth);
            // Pass 2: chunks of consecutive regions.
            let mut jobs = Vec::new();
            let mut cur: Vec<Region> = Vec::new();
            for r in regions {
                if let Some(f) = cur.first()
                    && r.end - f.start > cfg.window
                {
                    jobs.push(Job::Call {
                        tid,
                        regions: std::mem::take(&mut cur),
                    });
                }
                cur.push(r);
            }
            if !cur.is_empty() {
                jobs.push(Job::Call { tid, regions: cur });
            }
            run_ordered(&pool, jobs, |o| {
                if let Out::Call(items) = o {
                    for it in items {
                        match it {
                            Item::Ref(site, b) => gw.add_ref(tid, &site, b)?,
                            Item::Var(v) => gw.add_var(tid, &v)?,
                        }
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
