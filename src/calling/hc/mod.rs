//! General HaplotypeCaller driver: single sample BAM/CRAM -> GVCF.
//!
//! Work is split per contig into two passes that both run on a worker pool:
//! 1. raw activity per position in fixed windows, smoothed and partitioned
//!    into assembly regions sequentially;
//! 2. regions grouped into chunks, each chunk called independently, results
//!    written in order through the GVCF block writer.

mod activity;
mod chunk;
mod clip;
mod input;
mod pool;

use super::caller::CallConfig;
use super::io::{Error, Interval};
use super::pileup::{Partitioner, RefModelArgs, Region, RegionArgs};
use super::vcfout::{GvcfWriter, VcfWriter};
use activity::Loci;
use chunk::{Called, Item, Upstream, call_chunk};
use input::{Ctx, Shared, Thinner, open_reads};
use pool::{Job, Out, Pool};
use std::path::Path;

#[derive(Clone)]
pub struct HcConfig {
    pub ploidy: usize,
    pub min_mapq: u8,
    pub max_reads_per_start: usize,
    /// Read ends at or below this base quality are cut off (GATK: one below
    /// `--min-base-quality-score`); negative cuts nothing.
    pub min_tail_qual: i16,
    /// `--min-base-quality-score` for the activity of a locus.
    pub min_activity_bq: u8,
    pub region: RegionArgs,
    /// Soft clips of reads with a well-defined fragment are used
    /// (`--dont-use-soft-clipped-bases` off).
    pub use_soft_clips: bool,
    /// Overlapping mates get their base qualities corrected
    /// (`--do-not-correct-overlapping-quality` off).
    pub correct_overlaps: bool,
    /// `--sample-name`: the name written in place of the read group's.
    pub sample_name: Option<String>,
    /// `--add-output-vcf-command-line`.
    pub command_line: bool,
    /// `--gvcf-gq-bands`, in increasing order.
    pub gq_bands: Vec<i32>,
    /// `--floor-blocks`.
    pub floor_blocks: bool,
    pub ref_model: RefModelArgs,
    pub threads: usize,
    pub window: i64,
    pub call: CallConfig,
    /// Optional [start, end) intervals per contig index.
    pub intervals: Option<Vec<Interval>>,
    /// Write one record per reference position (-ERC BP_RESOLUTION).
    pub bp_resolution: bool,
    /// Write an index beside a compressed output.
    pub index: bool,
}

impl Default for HcConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            min_mapq: 20,
            max_reads_per_start: 50,
            min_tail_qual: 9,
            min_activity_bq: 10,
            region: RegionArgs::default(),
            use_soft_clips: true,
            correct_overlaps: true,
            sample_name: None,
            command_line: true,
            gq_bands: default_gq_bands(),
            floor_blocks: false,
            ref_model: RefModelArgs::default(),
            threads: 1,
            window: 200_000,
            call: CallConfig::default(),
            intervals: None,
            bp_resolution: false,
            index: true,
        }
    }
}

/// GATK's `--gvcf-gq-bands`: 1 to 60, then 70, 80, 90 and 99.
pub fn default_gq_bands() -> Vec<i32> {
    (1..=60).chain([70, 80, 90, 99]).collect()
}

/// Smallest window when a small input is cut finer for several threads.
const MIN_WINDOW: i64 = 10_000;

/// A chunk rebuilds the upstream deletions from the previous chunk's active
/// regions that end within this distance of it.
const WARM_UP: i64 = 500;

pub fn run(
    reference: &Path,
    input: &Path,
    output: &Path,
    cfg: &HcConfig,
    command: &str,
) -> Result<(), Error> {
    let given = cfg.intervals.as_deref();
    let (opened, reads, intervals) = open_reads(reference, input, given.unwrap_or_default())?;
    let contigs = opened.contigs.clone();
    if given.is_none()
        && let Some(contig) = opened.absent()
    {
        let (name, input) = (&contig.name, input.display());
        return Err(format!("contig {name} of {input} is not in the reference").into());
    }
    if let Some(name) = &cfg.sample_name
        && *name != reads.sample
    {
        return Err(format!(
            "--sample-name {name}: specified name does not exist in input bam files, which have {}",
            reads.sample
        )
        .into());
    }
    let phasing = cfg.ploidy == 2 && cfg.call.phasing;
    let command = cfg.command_line.then_some(command);
    let bands = super::vcfout::gq_bands(&cfg.gq_bands);
    let header = super::header::haplotype_caller(&contigs, &reads.sample, command, phasing, &bands);
    let writer = VcfWriter::create(output, &header, &contigs, cfg.index)?;
    let names = contigs.iter().map(|c| c.name.clone()).collect();
    let mut gvcf = GvcfWriter::new(writer, names, cfg.ploidy);
    gvcf.bp_resolution = cfg.bp_resolution;
    gvcf.floor_blocks = cfg.floor_blocks;
    gvcf.set_bands(&cfg.gq_bands);

    let intervals = given.map(|_| intervals);
    let shared = Shared::new(intervals.as_deref(), contigs.len(), cfg.region.padding);
    let whole = || (0..contigs.len()).map(|i| (i, 0, contigs[i].len)).collect();
    let spans: Vec<Interval> = intervals.unwrap_or_else(whole);
    let threads = cfg.threads.max(1);
    let mut driver = Driver {
        pool: Pool::start(reference, input, cfg, &shared, threads),
        batch: threads * 4,
        window: window(cfg, threads, &spans),
        padding: cfg.region.padding,
        region: cfg.region,
        thinner: Thinner::new(shared.clone(), cfg),
        chunks: ChunkWriter {
            reopen: Box::new(|| Ctx::open(reference, input, shared.clone())),
            cfg,
            serial: None,
            tid: usize::MAX,
            upstream: Vec::new(),
            gvcf,
        },
    };
    let result = spans.iter().try_for_each(|&(tid, start, end)| {
        let regions = driver.regions(tid, (start, end), contigs[tid].len)?;
        driver.call(tid, regions)
    });
    let ended = driver.pool.finish();
    result?;
    ended?;
    driver.chunks.gvcf.finish()
}

/// The window of one job. With several threads, a small genome or interval
/// list is cut finer so that every thread gets work; the output does not
/// depend on the window.
fn window(cfg: &HcConfig, threads: usize, spans: &[(usize, i64, i64)]) -> i64 {
    if threads == 1 {
        return cfg.window;
    }
    let total: i64 = spans.iter().map(|&(_, a, b)| b - a).sum();
    (total / (threads as i64 * 16)).clamp(MIN_WINDOW.min(cfg.window), cfg.window)
}

/// Runs both passes over one span after the other.
struct Driver<'a> {
    pool: Pool,
    /// Windows partitioned at a time.
    batch: usize,
    window: i64,
    /// `--assembly-region-padding`: how far reads are read beyond the end.
    padding: i64,
    region: RegionArgs,
    thinner: Thinner,
    chunks: ChunkWriter<'a>,
}

impl Driver<'_> {
    /// Pass 1: the regions of [start, end), from the activity of every locus.
    fn regions(
        &mut self,
        tid: usize,
        (start, end): (i64, i64),
        contig_len: i64,
    ) -> Result<Vec<Region>, Error> {
        let mut windows = Vec::new();
        let mut lo = start;
        while lo < end {
            let hi = (lo + self.window).min(end);
            windows.push(Job::Activity {
                tid,
                lo,
                hi,
                last: if hi == end { hi + self.padding } else { hi },
            });
            lo = hi;
        }
        // Windows are partitioned in order, a few at a time, so only those are
        // held in memory.
        let mut part = Partitioner::new(contig_len, self.region);
        let (mut raw, mut copies) = (Vec::new(), Vec::new());
        for batch in windows.chunks(self.batch) {
            for (loci, job) in self.activity(batch)?.into_iter().zip(batch) {
                let (Some(loci), &Job::Activity { lo, hi, .. }) = (loci, job) else {
                    return Err("a window's reads were not downsampled".into());
                };
                let n = (hi - lo) as usize;
                raw.clear();
                raw.resize(n, 0.0f64);
                copies.clear();
                copies.resize(n, 1u32);
                for (pos, p, m) in loci {
                    raw[(pos - lo) as usize] = p;
                    copies[(pos - lo) as usize] = m;
                }
                part.feed(&raw, &copies, lo);
            }
        }
        Ok(part.finish())
    }

    /// The active loci of these windows. A window with crowded starts comes back
    /// empty; it is done again once the starts of its batch are decided, in
    /// reference order.
    fn activity(&mut self, windows: &[Job]) -> Result<Vec<Option<Loci>>, Error> {
        let mut loci = Vec::with_capacity(windows.len());
        let Self { pool, thinner, .. } = self;
        pool.run_ordered(windows.to_vec(), |out, job| {
            if let (Out::Activity(a), Job::Activity { tid, .. }) = (out, job) {
                thinner.decide(tid, a.crowded);
                loci.push(a.loci);
            }
            Ok(())
        })?;
        let again: Vec<usize> = (0..loci.len()).filter(|&i| loci[i].is_none()).collect();
        let mut next = again.iter();
        let jobs = again.iter().map(|&i| windows[i].clone()).collect();
        pool.run_ordered(jobs, |out, _| {
            if let (Out::Activity(a), Some(&i)) = (out, next.next()) {
                loci[i] = a.loci;
            }
            Ok(())
        })?;
        Ok(loci)
    }

    /// Pass 2: call the regions, in chunks of consecutive ones. A chunk starts
    /// with the active regions of the previous one that end near it, so that it
    /// rebuilds the upstream deletions.
    fn call(&mut self, tid: usize, regions: Vec<Region>) -> Result<(), Error> {
        let mut jobs = Vec::new();
        let chunk = |regions, warm| Job::Call { tid, regions, warm };
        let mut current: Vec<Region> = Vec::new();
        let mut warm = 0;
        for r in regions {
            if current.len() > warm && r.end - current[warm].start > self.window {
                let near = |p: &&Region| p.active && p.padded_end + WARM_UP >= r.padded_start;
                let lead: Vec<Region> = current[warm..].iter().filter(near).copied().collect();
                let next_warm = lead.len();
                jobs.push(chunk(std::mem::replace(&mut current, lead), warm));
                warm = next_warm;
            }
            current.push(r);
        }
        if current.len() > warm {
            jobs.push(chunk(current, warm));
        }
        let chunks = &mut self.chunks;
        self.pool.run_ordered(jobs, |out, job| match (out, job) {
            (Out::Call(called), Job::Call { regions, warm, .. }) => {
                chunks.write(tid, called, &regions[warm..])
            }
            _ => Ok(()),
        })
    }
}

/// Writes the chunks in order and carries the upstream deletions along.
struct ChunkWriter<'a> {
    cfg: &'a HcConfig,
    reopen: Box<dyn Fn() -> Result<Ctx, Error> + 'a>,
    /// Opened when a chunk has to be called again.
    serial: Option<Ctx>,
    /// The upstream deletions, and the contig they are on.
    tid: usize,
    upstream: Upstream,
    gvcf: GvcfWriter,
}

impl ChunkWriter<'_> {
    /// Write a chunk over `regions`. The upstream deletions it assumed are
    /// checked against those the previous chunk left, and it is called again from
    /// the exact ones when they differ, so the output does not depend on the chunks.
    fn write(&mut self, tid: usize, mut called: Called, regions: &[Region]) -> Result<(), Error> {
        if self.tid != tid {
            self.tid = tid;
            self.upstream.clear();
        }
        // Only deletions reaching the first region matter.
        let from = regions[0].padded_start;
        let reach = |u: &Upstream| {
            let mut v: Upstream = u.iter().copied().filter(|&(_, e)| e > from).collect();
            v.sort_unstable();
            v
        };
        if reach(&called.assumed) != reach(&self.upstream) {
            let ctx = match &mut self.serial {
                Some(x) => x,
                None => self.serial.insert((self.reopen)()?),
            };
            let upstream = std::mem::take(&mut self.upstream);
            called = call_chunk(ctx, self.cfg, tid, regions, 0, upstream)?;
        }
        self.upstream = called.after;
        for item in called.items {
            match item {
                Item::Ref(site, base) => self.gvcf.add_ref(tid, &site, base)?,
                Item::Bare(pos, bases) => self.gvcf.add_bare(tid, pos, &bases)?,
                Item::Var(v) => self.gvcf.add_var(tid, &v)?,
            }
        }
        Ok(())
    }
}
