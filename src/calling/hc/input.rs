//! Reading the input: filters, crowded starts and what every worker knows of them.
use super::HcConfig;
use crate::calling::gvcf::known::GivenAlleles;
use crate::calling::inputs::{Fetched, Inputs, Known};
use crate::calling::io::{Contig, Error, Interval, Keep, ReadCache, Reference, Seen};
use crate::calling::jmath::{GATK_SEED, JavaRandom};
use crate::calling::progress::Progress;
use crate::calling::read::{self, Op, Read};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, RwLock};

pub(super) const READ_MARGIN: i64 = 1000;

/// The reads that stay at each (contig, start) where more than
/// `max_reads_per_start` reads start.
pub(super) type Kept = HashMap<(usize, i64), Vec<u32>>;

/// What every worker needs of the reads as a whole.
#[derive(Clone)]
pub(super) struct Shared {
    /// Filled position by position in reference order: GATK draws from one
    /// random generator for the whole run.
    pub kept: Arc<RwLock<Kept>>,
    /// The reads that GATK sees and its filters let through.
    keep: Keep,
    /// One for each file.
    caches: Arc<[ReadCache]>,
    /// The order of reads that are equal in several files.
    known: Arc<Known>,
    pub progress: Option<Arc<Progress>>,
    /// Alleles to call in any case.
    pub given: Option<Arc<GivenAlleles>>,
}

impl Shared {
    /// `spans` are what is worked on: the `intervals`, or all there is. The reads are
    /// in so many `files`.
    pub fn new(
        files: usize,
        intervals: Option<&[Interval]>,
        spans: &[Interval],
        contigs: &[Contig],
        cfg: &HcConfig,
        progress: Option<Arc<Progress>>,
        given: Option<Arc<GivenAlleles>>,
    ) -> Self {
        let padding = cfg.region.padding;
        let mut stretches: Vec<Vec<(i64, i64)>> = match intervals {
            Some(_) => vec![Vec::new(); contigs.len()],
            None => contigs.iter().map(|c| vec![(0, c.len)]).collect(),
        };
        for &(tid, s, e) in intervals.unwrap_or_default() {
            let (s, e) = ((s - padding).max(0), (e + padding).min(contigs[tid].len));
            match stretches[tid].last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => stretches[tid].push((s, e)),
            }
        }
        let filters = Arc::new(cfg.filters.clone());
        let passes = Arc::clone(&filters);
        // What is read for each span. Reads longer than most need more, which is then
        // read without the cache.
        let near = padding + READ_MARGIN + 500;
        let reads = |&(tid, start, end): &Interval| {
            let (from, to) = (start - near, end + padding);
            (tid, from.max(0), to.min(contigs[tid].len))
        };
        let seen = Arc::new(Seen(stretches));
        let sees = Arc::clone(&seen);
        Self {
            kept: Arc::default(),
            keep: Keep {
                filters,
                read: Arc::new(move |r| passes.pass(r) && sees.sees((r.tid, r.start, r.end()))),
                seen: (files > 1).then_some(seen),
            },
            caches: (0..files)
                .map(|_| ReadCache::new(spans.iter().map(reads)))
                .collect(),
            known: Arc::default(),
            progress,
            given,
        }
    }

    /// Forget the reads that end before `pos`.
    pub fn release(&self, tid: usize, pos: i64) {
        self.caches.iter().for_each(|x| x.release(tid, pos));
    }
}

/// Decides which reads stay at the crowded starts. GATK draws them from one
/// generator, start by start in the order it reads them.
pub(super) struct Thinner {
    shared: Shared,
    max: u32,
    rng: JavaRandom,
    /// The last start decided.
    last: Option<(usize, i64)>,
}

impl Thinner {
    pub fn new(shared: Shared, cfg: &HcConfig) -> Self {
        Self {
            shared,
            max: cfg.max_reads_per_start as u32,
            rng: JavaRandom::new(GATK_SEED),
            last: None,
        }
    }

    /// The random generator of the whole run.
    pub fn rng(&mut self) -> &mut JavaRandom {
        &mut self.rng
    }

    /// Decide these starts, with their numbers of reads, unless they have been.
    pub fn decide(&mut self, tid: usize, crowded: Vec<(i64, u32)>) {
        for (start, n) in crowded {
            let past = (self.last).is_some_and(|(on, last)| on == tid && last >= start);
            // A window can come again after one of the next contig.
            if past || self.shared.kept.read().unwrap().contains_key(&(tid, start)) {
                continue;
            }
            self.last = Some((tid, start));
            let slots = read::reservoir(&mut self.rng, n, self.max);
            let mut kept = self.shared.kept.write().unwrap();
            kept.insert((tid, start), slots);
        }
    }
}

/// Open the input files, with the contigs as the reads list them. Also returns
/// `intervals` for these contigs.
pub(super) fn open_reads(
    reference: &Path,
    input: &[PathBuf],
    intervals: &[Interval],
) -> Result<(Reference, Inputs, Vec<Interval>), Error> {
    let mut reference = Reference::open(reference)?;
    let inputs = Inputs::open(input, &reference)?;
    let names = reference.contigs.clone();
    let found = reference.follow(inputs.contigs(), &input[0], intervals)?;
    let missing = |&(tid, ..): &Interval| {
        let (name, input) = (&names[tid].name, input[0].display());
        format!("-L: contig {name} is not in the header of {input}")
    };
    let found = found.into_iter().zip(intervals);
    let intervals = found.map(|(x, given)| x.ok_or_else(|| missing(given)));
    let intervals = intervals.collect::<Result<_, _>>()?;
    Ok((reference, inputs, intervals))
}

/// The reads of a stretch, as far as the order of GATK's random draws depends on them.
#[derive(Default)]
pub(super) struct Marks {
    /// Where reads start, and whether just one stays there.
    pub starts: Vec<(i64, bool)>,
    /// The stretches [start, end) that they cover.
    pub covered: Vec<(i64, i64)>,
    /// Every start before this position is known.
    pub until: i64,
}

impl Marks {
    /// `reads` are all that start before `until` and may matter, by their starts. At
    /// most `max` stay at each.
    fn of(reads: &[Arc<Read>], max: usize, until: i64) -> Self {
        let starts = reads.chunk_by(|a, b| a.start == b.start);
        let starts = starts.map(|x| (x[0].start, x.len().min(max) == 1));
        let mut shown: Vec<(i64, i64)> = Vec::with_capacity(reads.len());
        for r in reads {
            let (lo, hi) = r.pileup_span();
            let mut at = r.start;
            let mut from = at;
            // Skipped reference (N) is not covered.
            let mut add = |from: i64, to: i64| {
                let (from, to) = (from.max(lo), to.min(hi));
                if from < to {
                    shown.push((from, to));
                }
            };
            for &(op, n) in &r.cigar {
                if op == Op::N {
                    add(from, at);
                    from = at + i64::from(n);
                }
                if op.consumes_ref() {
                    at += i64::from(n);
                }
            }
            add(from, at);
        }
        shown.sort_unstable();
        let mut covered: Vec<(i64, i64)> = Vec::new();
        for (from, to) in shown {
            match covered.last_mut() {
                Some(last) if from <= last.1 => last.1 = last.1.max(to),
                _ => covered.push((from, to)),
            }
        }
        Self {
            starts: starts.collect(),
            covered,
            until,
        }
    }
}

/// The open files of a worker.
pub(super) struct Ctx {
    pub reference: Reference,
    inputs: Inputs,
    pub shared: Shared,
}

impl Ctx {
    pub fn open(reference: &Path, input: &[PathBuf], shared: Shared) -> Result<Self, Error> {
        let (reference, inputs, _) = open_reads(reference, input, &[])?;
        Ok(Self {
            reference,
            inputs,
            shared,
        })
    }

    /// Reads overlapping [lo, hi) that pass the filters, in the order of GATK.
    fn fetch(&mut self, tid: usize, lo: i64, hi: i64) -> Result<Fetched, Error> {
        let Shared { keep, caches, .. } = &self.shared;
        self.inputs.fetch((tid, lo, hi), keep, caches)
    }

    /// Puts the reads that are equal in rank in the order of GATK. They start at `tied`.
    fn untie(&mut self, tid: usize, reads: &mut [Arc<Read>], tied: &[i64]) -> Result<(), Error> {
        let (Some(&first), Some(&last)) = (tied.iter().min(), tied.iter().max()) else {
            return Ok(());
        };
        let stretch = (tid, first, last + 1);
        let Shared { keep, known, .. } = &self.shared;
        let untied = self.inputs.untied(stretch, keep, known)?;
        let mut groups: HashMap<i64, &mut [Arc<Read>]> = HashMap::new();
        for group in reads.chunk_by_mut(|a, b| a.start == b.start) {
            groups.insert(group[0].start, group);
        }
        for group in untied.chunk_by(|a, b| a.start == b.start) {
            if let Some(own) = groups.get_mut(&group[0].start)
                && own.len() == group.len()
            {
                own.clone_from_slice(group);
            }
        }
        Ok(())
    }
}

/// The reads for [lo, hi), and every start (with its number of reads) where
/// more reads start than may stay. Those are thinned out as `Shared::kept`
/// says; `undecided` is set when that does not hold one yet that reads here start at.
pub(super) struct Loaded {
    pub reads: Vec<Arc<Read>>,
    pub crowded: Vec<(i64, u32)>,
    pub undecided: bool,
    /// Only for a VCF.
    pub marks: Marks,
}

/// `last` is the end of the starts to look at for `crowded`, `hi` or more.
pub(super) fn load_reads(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    (lo, hi): (i64, i64),
    last: i64,
) -> Result<Loaded, Error> {
    let from = lo - READ_MARGIN;
    let Fetched {
        reads: mut raw,
        mut tied,
    } = ctx.fetch(tid, from, last)?;
    let max = cfg.max_reads_per_start;
    let mut out = Loaded {
        reads: Vec::new(),
        crowded: Vec::new(),
        undecided: false,
        marks: Marks::default(),
    };
    let whole = max > 0 || ctx.shared.caches.len() > 1;
    if whole && raw.first().is_some_and(|r| r.start < from) {
        // Of the reads that start before `from` only the long ones are here;
        // counting the starts needs them all, and so does the order of several files.
        let mut starts: Vec<i64> = raw.iter().map(|r| r.start).collect();
        starts.dedup();
        starts.retain(|&s| s < from);
        let rest = raw.split_off(raw.partition_point(|r| r.start < from));
        let before = ctx.fetch(tid, starts[0], from)?;
        raw = before.reads;
        raw.retain(|r| starts.binary_search(&r.start).is_ok());
        raw.extend(rest);
        tied.extend(before.tied);
    }
    if cfg.call.variants_only.is_some() {
        out.marks = Marks::of(&raw, max, last);
    }
    ctx.untie(tid, &mut raw, &tied)?;
    let kept = ctx.shared.kept.read().unwrap();
    let mut i = 0;
    while i < raw.len() {
        let start = raw[i].start;
        let n = raw[i..].iter().take_while(|r| r.start == start).count();
        let wanted = |r: &Read| r.end() > lo && r.start < hi;
        if max == 0 || n <= max {
            let group = raw[i..i + n].iter().filter(|r| wanted(r));
            out.reads.extend(group.cloned());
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
                None => out.undecided |= raw[i..i + n].iter().any(|r| wanted(r)),
            }
        }
        i += n;
    }
    Ok(out)
}
