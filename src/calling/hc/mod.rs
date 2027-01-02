//! General HaplotypeCaller driver: single sample BAM/CRAM -> GVCF or VCF.
//!
//! Work is split per contig into two passes that both run on a worker pool:
//! 1. raw activity per position in fixed windows, smoothed and partitioned
//!    into assembly regions sequentially;
//! 2. regions grouped into chunks, each chunk called independently, results
//!    written in order through the GVCF block writer.
//!
//! The second pass follows close behind the first, so that both use the same
//! decoded reads and only the stretch between them is held in memory.

mod activity;
mod blocks;
mod chunk;
mod clip;
mod input;
mod order;
mod pool;
mod variants;

use super::caller::CallConfig;
use super::files::{again, check_output, check_whole};
use super::filters::Filters;
use super::gvcf::known::GivenAlleles;
use super::io::{Contig, Error, Interval};
use super::pileup::{Partitioner, RefModelArgs, Region, RegionArgs};
use super::progress::Progress;
use super::vcfout::{Shape, VcfWriter};
use activity::Activity;
use blocks::Gvcf;
use chunk::{Before, Called, Made, call_chunk};
use input::{Ctx, Shared, Thinner, open_reads};
use order::Order;
use pool::{Chunk, Job, Out, Pool, Queue, Window};
use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;
use variants::Variants;

#[derive(Clone)]
pub struct HcConfig {
    pub ploidy: usize,
    pub filters: Filters,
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
    /// `--alleles`, and whether its filtered records count
    /// (`--force-call-filtered-alleles`).
    pub alleles: Option<PathBuf>,
    pub filtered_alleles: bool,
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
    /// What is left out of the output.
    pub shape: Shape,
    /// Tell on standard error how far the run is, this often.
    pub progress: Option<Duration>,
}

impl Default for HcConfig {
    fn default() -> Self {
        Self {
            ploidy: 2,
            filters: Filters::default(),
            alleles: None,
            filtered_alleles: false,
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
            window: 50_000,
            call: CallConfig::default(),
            intervals: None,
            bp_resolution: false,
            index: true,
            shape: Shape::default(),
            progress: None,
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

/// Reads this far before a chunk may still be asked for: its warm-up regions,
/// [`READ_MARGIN`](input::READ_MARGIN) and the length of a read. Only speed depends on it.
const REACH: i64 = 4_000;

pub fn run(
    reference: &Path,
    input: &[PathBuf],
    output: &Path,
    cfg: &HcConfig,
    command: &str,
) -> Result<(), Error> {
    check_output(output, input.iter().map(|x| x.as_path()).chain([reference]))?;
    input.iter().try_for_each(|x| check_whole(x))?;
    if let Some(path) = again(input) {
        eprintln!(
            "warning: {} is given more than once, so its reads count more than once",
            path.display()
        );
    }
    let given = cfg.intervals.as_deref();
    let (opened, reads, intervals) = open_reads(reference, input, given.unwrap_or_default())?;
    let contigs = opened.contigs.clone();
    if given.is_none()
        && let Some(contig) = opened.absent()
    {
        let (name, input) = (&contig.name, input[0].display());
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
    let read = |path| GivenAlleles::read(path, &contigs, cfg.filtered_alleles).map(Arc::new);
    let given_alleles = cfg.alleles.as_deref().map(read).transpose()?;
    let command = cfg.command_line.then_some(command);
    let gvcf = cfg.call.variants_only.is_none().then(|| {
        let phasing = cfg.ploidy == 2 && cfg.call.phasing;
        let bands = match cfg.bp_resolution {
            true => Vec::new(),
            false => blocks::gq_bands(&cfg.gq_bands),
        };
        (phasing, bands)
    });
    let header = super::header::haplotype_caller(&contigs, &reads.sample, command, gvcf);
    let writer = VcfWriter::create(output, &header, &contigs, cfg.index, &cfg.shape)?;
    let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let intervals = given.map(|_| intervals);
    let whole = || (0..contigs.len()).map(|i| (i, 0, contigs[i].len)).collect();
    let spans: Vec<Interval> = intervals.clone().unwrap_or_else(whole);
    let progress = |every| Arc::new(Progress::start(every, &contigs, &spans));
    let progress = cfg.progress.map(progress);
    let shared = Shared::new(
        input.len(),
        intervals.as_deref(),
        &spans,
        &contigs,
        cfg,
        progress.clone(),
        given_alleles,
    );
    let threads = cfg.threads.max(1);
    let writer = writer.helped(threads).tracked(progress);
    let parts = Parts {
        pool: Pool::start(reference, input, cfg, &shared, threads),
        ahead: threads * 4,
        window: window(cfg, threads, &spans),
        region: cfg.region,
        ploidy: cfg.ploidy,
        shared: shared.clone(),
    };
    let thinner = Thinner::new(shared.clone(), cfg);
    let calls = Calls {
        reopen: Box::new(|| Ctx::open(reference, input, shared.clone())),
        cfg,
        serial: None,
        tid: usize::MAX,
        before: Before::default(),
    };
    if cfg.call.variants_only.is_some() {
        let mut driver = Variants {
            parts,
            order: Order::new(thinner),
            calls,
            out: writer,
            names,
        };
        let result = spans
            .chunk_by(|a, b| a.0 == b.0)
            .try_for_each(|own| driver.contig(own[0].0, own, contigs[own[0].0].len));
        let ended = driver.parts.pool.finish();
        ended?;
        result?;
        return driver.out.finish();
    }
    let mut driver = Driver {
        batch: batch(cfg, threads, &spans),
        parts,
        thinner,
        calls,
        gvcf: Gvcf::new(writer, names, cfg),
    };
    let result = driver.spans(&spans, &contigs);
    let ended = driver.parts.pool.finish();
    ended?;
    result?;
    driver.gvcf.finish()
}

/// The window of one job. With several threads, a small genome or interval
/// list is cut finer so that every thread gets work; the output does not
/// depend on the window.
fn window(cfg: &HcConfig, threads: usize, spans: &[Interval]) -> i64 {
    if threads == 1 {
        return cfg.window;
    }
    let total: i64 = spans.iter().map(|&(_, a, b)| b - a).sum();
    (total / (threads as i64 * 16)).clamp(MIN_WINDOW.min(cfg.window), cfg.window)
}

/// What opening another stretch costs, in the bases that could be looked at instead.
const STRETCH: i64 = 1_000;

/// How many bases go to a thread at once, where the spans are smaller than that.
fn batch(cfg: &HcConfig, threads: usize, spans: &[Interval]) -> i64 {
    if threads == 1 {
        return cfg.window;
    }
    let total: i64 = spans.iter().map(|&(_, a, b)| b - a + STRETCH).sum();
    (total / (threads as i64 * 16)).clamp(2 * STRETCH, cfg.window.max(2 * STRETCH))
}

/// Puts consecutive items together until they are worth `size`.
fn batches<T>(
    mut items: impl Iterator<Item = T>,
    size: i64,
    worth: impl Fn(&T) -> i64,
) -> impl Iterator<Item = Vec<T>> {
    std::iter::from_fn(move || {
        let (mut batch, mut sum) = (Vec::new(), 0);
        while sum < size
            && let Some(item) = items.next()
        {
            sum += worth(&item) + STRETCH;
            batch.push(item);
        }
        (!batch.is_empty()).then_some(batch)
    })
}

/// What a GVCF and a VCF both need.
struct Parts {
    pool: Pool,
    /// Chunks that may wait for an earlier one before no more windows start.
    ahead: usize,
    window: i64,
    /// Its padding is also how far reads are read beyond the end.
    region: RegionArgs,
    ploidy: usize,
    shared: Shared,
}

/// Runs both passes over the spans, one after the other, and each in order.
struct Driver<'a> {
    parts: Parts,
    /// See [`batch`].
    batch: i64,
    thinner: Thinner,
    calls: Calls<'a>,
    gvcf: Gvcf,
}

impl Driver<'_> {
    fn spans(&mut self, spans: &[Interval], contigs: &[Contig]) -> Result<(), Error> {
        let (step, padding) = (self.parts.window, self.parts.region.padding);
        let windows = spans.iter().flat_map(|&(tid, start, end)| {
            (start..end).step_by(step as usize).map(move |lo| {
                let hi = (lo + step).min(end);
                let last = if hi == end { hi + padding } else { hi };
                Window { tid, lo, hi, last }
            })
        });
        let mut windows = batches(windows, self.batch, |w| w.hi - w.lo);
        // The span whose windows come next from the first pass.
        let mut coming = spans.iter();
        let mut finder: Option<RegionFinder> = None;
        let mut chunks = Chunks::new(step);
        let mut waiting: VecDeque<Vec<Chunk>> = VecDeque::new();
        let mut active: Queue<Vec<Window>, Vec<Activity>> = Queue::new();
        let mut called: Queue<Vec<Chunk>, Vec<Called>> = Queue::new();
        loop {
            // Calls first: writing them frees the reads that are held.
            let pool = &mut self.parts.pool;
            while !pool.busy() {
                if let Some(job) = waiting.pop_front() {
                    called.push(pool.send(Job::Call(job.clone())), job);
                } else if called.len() < self.parts.ahead
                    && let Some(job) = windows.next()
                {
                    active.push(pool.send(Job::Activity(job.clone())), job);
                } else {
                    break;
                }
            }
            if active.len() + called.len() == 0 {
                return Ok(());
            }
            match pool.receive()? {
                (i, Out::Activity(x)) => active.put(i, x),
                (i, Out::Call(x)) => called.put(i, x),
            }
            while let Some((job, found)) = active.next() {
                let mut undecided = false;
                let mut loci = Vec::with_capacity(found.len());
                for (w, found) in job.iter().zip(found) {
                    self.thinner.decide(w.tid, found.crowded);
                    undecided |= found.loci.is_none();
                    loci.extend(found.loci);
                }
                if undecided {
                    // Its crowded starts are decided only now, in reference order.
                    active.again(pool.send(Job::Activity(job.clone())), job);
                    break;
                }
                for (w, loci) in job.iter().zip(loci) {
                    let own = finder.get_or_insert_with(|| {
                        let &(tid, _, end) = coming.next().expect("a span for its windows");
                        RegionFinder::new(contigs[tid].len, self.parts.region, end)
                    });
                    let ends = w.hi == own.end;
                    chunks.add(w.tid, own.feed(&loci, (w.lo, w.hi)));
                    if ends {
                        chunks.close();
                        finder = None;
                    }
                }
                let size = |c: &Chunk| c.regions.last().map_or(0, |r| r.end - c.regions[0].start);
                waiting.extend(batches(chunks.ready.drain(..), self.batch, size));
            }
            while let Some((job, out)) = called.next() {
                for (chunk, out) in job.into_iter().zip(out) {
                    let Chunk { tid, regions, warm } = chunk;
                    if let Made::Gvcf(piece) = self.calls.settle(tid, out, &regions[warm..])? {
                        self.gvcf.append(tid, *piece)?;
                    }
                    let done = regions.last().map_or(0, |r| r.end);
                    self.parts.shared.release(tid, done - REACH);
                }
            }
        }
    }
}

/// Pass 1 after its windows: the regions of a span, from the activity of every
/// locus.
struct RegionFinder {
    /// `None` once the span has ended.
    partitioner: Option<Partitioner>,
    end: i64,
    raw: Vec<f64>,
    copies: Vec<u32>,
}

impl RegionFinder {
    /// For a span that ends at `end`.
    fn new(contig_len: i64, args: RegionArgs, end: i64) -> Self {
        Self {
            partitioner: Some(Partitioner::new(contig_len, args)),
            end,
            raw: Vec::new(),
            copies: Vec::new(),
        }
    }

    /// Add the window [lo, hi). Returns the regions that can be called: every
    /// start in their reach is decided.
    fn feed(&mut self, loci: &activity::Loci, (lo, hi): (i64, i64)) -> Vec<Region> {
        let Some(mut partitioner) = self.partitioner.take() else {
            return Vec::new();
        };
        let n = (hi - lo) as usize;
        self.raw.clear();
        self.raw.resize(n, 0.0f64);
        self.copies.clear();
        self.copies.resize(n, 1u32);
        for &(pos, p, m) in loci {
            self.raw[(pos - lo) as usize] = p;
            self.copies[(pos - lo) as usize] = m;
        }
        partitioner.feed(&self.raw, &self.copies, lo);
        if hi == self.end {
            return partitioner.finish();
        }
        let regions = partitioner.take(hi);
        self.partitioner = Some(partitioner);
        regions
    }
}

/// Groups consecutive regions into the jobs of pass 2. A chunk starts with the
/// active regions of the previous one that end near it, so that it rebuilds the
/// upstream deletions.
struct Chunks {
    /// The contig of `current`.
    tid: usize,
    window: i64,
    current: Vec<Region>,
    warm: usize,
    ready: VecDeque<Chunk>,
}

impl Chunks {
    fn new(window: i64) -> Self {
        Self {
            tid: 0,
            window,
            current: Vec::new(),
            warm: 0,
            ready: VecDeque::new(),
        }
    }

    /// Add regions of the contig `tid`. Those before are of the same, or closed.
    fn add(&mut self, tid: usize, regions: Vec<Region>) {
        self.tid = tid;
        for r in regions {
            let own = &self.current[self.warm..];
            if own.first().is_some_and(|x| r.end - x.start > self.window) {
                let near = |p: &&Region| p.active && p.padded_end + WARM_UP >= r.padded_start;
                let lead: Vec<Region> = own.iter().filter(near).copied().collect();
                self.close();
                self.warm = lead.len();
                self.current = lead;
            }
            self.current.push(r);
        }
    }

    /// Make a chunk of the regions so far.
    fn close(&mut self) {
        let regions = std::mem::take(&mut self.current);
        let (tid, warm) = (self.tid, std::mem::take(&mut self.warm));
        if regions.len() > warm {
            self.ready.push_back(Chunk { tid, regions, warm });
        }
    }
}

/// Takes the chunks in order, and carries along what one leaves to the next.
struct Calls<'a> {
    cfg: &'a HcConfig,
    reopen: Box<dyn Fn() -> Result<Ctx, Error> + 'a>,
    /// Opened when a chunk has to be called again.
    serial: Option<Ctx>,
    /// What the next chunk goes on from, and the contig it is on.
    tid: usize,
    before: Before,
}

impl Calls<'_> {
    /// What a chunk over `regions` comes to. What it assumed of those before it is
    /// checked against what they left, and it is called again from that when they
    /// differ, so the output does not depend on the chunks.
    fn settle(
        &mut self,
        tid: usize,
        mut called: Called,
        regions: &[Region],
    ) -> Result<Made, Error> {
        if self.tid != tid {
            self.tid = tid;
            self.before = Before::default();
        }
        if called.assumed.reaching(&regions[0]) != self.before.reaching(&regions[0]) {
            let ctx = match &mut self.serial {
                Some(x) => x,
                None => self.serial.insert((self.reopen)()?),
            };
            let before = std::mem::take(&mut self.before);
            called = call_chunk(ctx, self.cfg, tid, regions, 0, before)?;
        }
        self.before = called.after;
        Ok(called.made)
    }
}

#[cfg(test)]
mod run_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_windows_go_together_and_large_ones_alone() {
        let sizes = [200, 200, 50_000, 50_000, 300, 4_000, 4_000, 4_000];
        let cut = |size| -> Vec<Vec<i64>> { batches(sizes.into_iter(), size, |x| *x).collect() };
        assert_eq!(
            cut(10_000),
            [
                &[200, 200, 50_000][..],
                &[50_000],
                &[300, 4_000, 4_000],
                &[4_000]
            ]
        );
        assert_eq!(cut(1), sizes.map(|x| vec![x]));
    }

    #[test]
    fn crowded_starts_are_decided_once() {
        let cfg = HcConfig::default();
        let contigs = [Contig::new("a", 1_000), Contig::new("b", 1_000)];
        let run = |order: &[(usize, i64)]| {
            let shared = Shared::new(1, None, &[], &contigs, &cfg, None, None);
            let mut thinner = Thinner::new(shared.clone(), &cfg);
            for &(tid, start) in order {
                thinner.decide(tid, vec![(start, 60)]);
            }
            let kept = shared.kept.read().unwrap();
            let mut kept: Vec<_> = kept.iter().map(|(k, v)| (*k, v.clone())).collect();
            kept.sort();
            kept
        };
        // A window of one contig that comes again after one of the next.
        let twice = run(&[(0, 5), (0, 9), (1, 5), (0, 5), (0, 9), (1, 5), (1, 7)]);
        assert_eq!(twice, run(&[(0, 5), (0, 9), (1, 5), (1, 7)]));
        assert_eq!(twice.len(), 4);
    }
}
