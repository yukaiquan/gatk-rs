//! Reading the input: filters, crowded starts and what every worker knows of them.
use super::HcConfig;
use crate::calling::io::{Alignments, Error, Interval, Keep, ReadCache, Reference};
use crate::calling::jmath::{GATK_SEED, JavaRandom};
use crate::calling::read::{self, Read};
use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, RwLock};

pub(super) const READ_MARGIN: i64 = 1000;

/// The reads that stay at each (contig, start) where more than
/// `max_reads_per_start` reads start.
pub(super) type Kept = HashMap<(usize, i64), Vec<u32>>;

/// Sorted, separate stretches [start, end) of each contig.
type Shards = Vec<Vec<(i64, i64)>>;

/// What every worker needs of the reads as a whole.
#[derive(Clone)]
pub(super) struct Shared {
    /// Filled position by position in reference order: GATK draws from one
    /// random generator for the whole run.
    pub kept: Arc<RwLock<Kept>>,
    /// The reads that GATK sees and its filters let through.
    keep: Keep,
    pub cache: Arc<ReadCache>,
}

impl Shared {
    pub fn new(intervals: Option<&[Interval]>, contigs: usize, cfg: &HcConfig) -> Self {
        let padding = cfg.region.padding;
        // Padded intervals by contig, sorted and joined; `None` for all reads.
        let shards = intervals.map(|intervals| {
            let mut by_contig: Shards = vec![Vec::new(); contigs];
            for &(tid, s, e) in intervals {
                let (s, e) = (s - padding, e + padding);
                match by_contig[tid].last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => by_contig[tid].push((s, e)),
                }
            }
            by_contig
        });
        let min_mapq = cfg.min_mapq;
        Self {
            kept: Arc::default(),
            keep: Keep {
                min_mapq,
                read: Arc::new(move |r| r.passes_default_filters(min_mapq) && sees(&shards, r)),
            },
            cache: Arc::default(),
        }
    }
}

/// Whether GATK, reading only its padded intervals, sees the read.
fn sees(shards: &Option<Shards>, r: &Read) -> bool {
    let Some(shards) = shards else {
        return true;
    };
    let v = &shards[r.tid];
    let i = v.partition_point(|&(_, e)| e <= r.start);
    v.get(i).is_some_and(|&(s, _)| s < r.end())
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

    /// Decide these starts, with their numbers of reads, unless they have been.
    pub fn decide(&mut self, tid: usize, crowded: Vec<(i64, u32)>) {
        for (start, n) in crowded {
            if (self.last).is_none_or(|(on, last)| on != tid || last < start) {
                self.last = Some((tid, start));
                let slots = read::reservoir(&mut self.rng, n, self.max);
                let mut kept = self.shared.kept.write().unwrap();
                kept.insert((tid, start), slots);
            }
        }
    }
}

/// Open the input files, with the contigs as the reads list them. Also returns
/// `intervals` for these contigs.
pub(super) fn open_reads(
    reference: &Path,
    input: &Path,
    intervals: &[Interval],
) -> Result<(Reference, Alignments, Vec<Interval>), Error> {
    let mut reference = Reference::open(reference)?;
    let alignments = Alignments::open(input, &reference)?;
    let names = reference.contigs.clone();
    let found = reference.follow(alignments.contigs(), input, intervals)?;
    let missing = |&(tid, ..): &Interval| {
        let (name, input) = (&names[tid].name, input.display());
        format!("-L: contig {name} is not in the header of {input}")
    };
    let found = found.into_iter().zip(intervals);
    let intervals = found.map(|(x, given)| x.ok_or_else(|| missing(given)));
    let intervals = intervals.collect::<Result<_, _>>()?;
    Ok((reference, alignments, intervals))
}

/// The open files of a worker.
pub(super) struct Ctx {
    pub reference: Reference,
    alignments: Alignments,
    shared: Shared,
}

impl Ctx {
    pub fn open(reference: &Path, input: &Path, shared: Shared) -> Result<Self, Error> {
        let (reference, alignments, _) = open_reads(reference, input, &[])?;
        Ok(Self {
            reference,
            alignments,
            shared,
        })
    }

    /// Reads overlapping [lo, hi) that pass the filters, in file order.
    fn fetch(&mut self, tid: usize, lo: i64, hi: i64) -> Result<Vec<Arc<Read>>, Error> {
        let Shared { keep, cache, .. } = &self.shared;
        self.alignments.fetch((tid, lo, hi), keep, cache)
    }
}

/// The reads for [lo, hi), and every start (with its number of reads) where
/// more reads start than may stay. Those are thinned out as `Shared::kept`
/// says; `undecided` is set when that does not hold one of them yet.
pub(super) struct Loaded {
    pub reads: Vec<Arc<Read>>,
    pub crowded: Vec<(i64, u32)>,
    pub undecided: bool,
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
    let mut raw = ctx.fetch(tid, from, last)?;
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
        raw = ctx.fetch(tid, starts[0], from)?;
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
                None => out.undecided = true,
            }
        }
        i += n;
    }
    Ok(out)
}
