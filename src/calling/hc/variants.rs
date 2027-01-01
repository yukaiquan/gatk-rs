//! Both passes for a VCF. The reads that stay at a crowded start can depend on the
//! records written before it (see [`super::order`]), so it waits for the regions
//! before it, and a window with such a start is cut there.
use super::activity::Activity;
use super::chunk::{Called, Made};
use super::order::Order;
use super::pool::{Chunk, Job, Out, Queue, Window};
use super::{Calls, Chunks, Parts, REACH, RegionFinder};
use crate::calling::io::{Error, Interval};
use crate::calling::vcfout::{VcfWriter, variant_line};
use std::collections::VecDeque;

/// A stretch of a span for the first pass.
struct Ahead {
    lo: i64,
    hi: i64,
    last: i64,
    /// Where its span ends.
    end: i64,
    /// The number of its job, if it has one.
    job: Option<usize>,
    found: Option<Activity>,
    /// Whether [`Order`] knows its reads.
    seen: bool,
}

pub(super) struct Variants<'a> {
    pub parts: Parts,
    pub order: Order,
    pub calls: Calls<'a>,
    pub out: VcfWriter,
    pub names: Vec<String>,
}

impl Variants<'_> {
    /// Call the spans of one contig. They go together: a region near the end of one can
    /// wait for a crowded start that only the next one decides.
    pub fn contig(&mut self, tid: usize, spans: &[Interval], len: i64) -> Result<(), Error> {
        self.order
            .begin(tid, spans.iter().map(|x| (x.1, x.2)).collect());
        let shared = self.parts.shared.clone();
        let step = self.parts.window;
        let padding = self.parts.region.padding;
        let ahead = spans.iter().flat_map(|&(_, start, end)| {
            (start..end).step_by(step as usize).map(move |lo| {
                let hi = (lo + step).min(end);
                let last = if hi == end { hi + padding } else { hi };
                Ahead {
                    lo,
                    hi,
                    last,
                    end,
                    job: None,
                    found: None,
                    seen: false,
                }
            })
        });
        let mut ahead = ahead.peekable();
        let mut finder: Option<RegionFinder> = None;
        let mut chunks = Chunks::new(step);
        let mut windows: VecDeque<Ahead> = VecDeque::new();
        let mut called: Queue<Chunk, Called> = Queue::new();
        loop {
            let pool = &mut self.parts.pool;
            while !pool.busy() {
                let first = self.order.undecided();
                let decided = |chunk: &Chunk| {
                    let before = |start| chunk.regions.iter().all(|r| r.padded_end <= start);
                    first.is_none_or(before)
                };
                if chunks.ready.front().is_some_and(decided)
                    && let Some(chunk) = chunks.ready.pop_front()
                {
                    called.push(pool.send(Job::Call(vec![chunk.clone()])), chunk);
                    continue;
                }
                // One whose reads are known waits until they are decided.
                let ready = |w: &Ahead| {
                    w.job.is_none() && (!w.seen || first.is_none_or(|start| start >= w.hi))
                };
                let next = match windows.iter().position(ready) {
                    Some(i) => i,
                    None => {
                        let few = called.len() + windows.len() < self.parts.ahead;
                        let Some(next) = ahead.next_if(|_| few || pool.idle()) else {
                            break;
                        };
                        windows.push_back(next);
                        windows.len() - 1
                    }
                };
                let window = &mut windows[next];
                let &mut Ahead { lo, hi, last, .. } = window;
                let job = Job::Activity(vec![Window { tid, lo, hi, last }]);
                window.job = Some(pool.send(job));
            }
            if pool.idle() {
                if called.len() + windows.len() + chunks.ready.len() == 0 && ahead.peek().is_none()
                {
                    break;
                }
                return Err("the calls of a VCF do not go on".into());
            }
            match pool.receive()? {
                (i, Out::Activity(x)) => {
                    let window = windows.iter_mut().find(|w| w.job == Some(i));
                    window.expect("a window for its result").found = x.into_iter().next();
                }
                (i, Out::Call(x)) => x.into_iter().for_each(|x| called.put(i, x)),
            }
            loop {
                let mut moved = false;
                for w in &mut windows {
                    if w.seen {
                        continue;
                    }
                    let Some(found) = &w.found else { break };
                    self.order.see(&found.marks, &found.crowded);
                    (w.seen, moved) = (true, true);
                }
                while let Some((chunk, out)) = called.next() {
                    let regions = &chunk.regions;
                    let out = self.calls.settle(tid, out, &regions[chunk.warm..])?;
                    if let Made::Vcf(records) = out {
                        records.into_iter().for_each(|x| self.order.records(x));
                    }
                    let past = regions.last().map_or(0, |r| r.end);
                    shared.cache.release(tid, past - REACH);
                    moved = true;
                }
                let write = writer(&mut self.out, &self.names, self.parts.ploidy, tid);
                moved |= self.order.advance(write)?;
                if let Some(w) = windows.front_mut()
                    && w.seen
                    && let Some(found) = w.found.take()
                {
                    moved = true;
                    if let Some(loci) = found.loci {
                        let region = self.parts.region;
                        let own =
                            finder.get_or_insert_with(|| RegionFinder::new(len, region, w.end));
                        let regions = own.feed(&loci, (w.lo, w.hi));
                        self.order.regions(&regions, w.hi);
                        let done = w.hi == w.end;
                        windows.pop_front();
                        match self.order.undecided() {
                            None => chunks.add(tid, regions),
                            // A crowded start waits for the regions before it. The last
                            // regions can reach over one, and wait for it in turn.
                            Some(start) => {
                                let i = regions.partition_point(|r| r.padded_end <= start);
                                chunks.add(tid, regions[..i].to_vec());
                                chunks.close();
                                for &r in &regions[i..] {
                                    chunks.add(tid, vec![r]);
                                    chunks.close();
                                }
                            }
                        }
                        if done {
                            chunks.close();
                            finder = None;
                        }
                        if windows.is_empty() && ahead.peek().is_none() {
                            self.order.complete();
                        }
                    } else {
                        w.job = None;
                    }
                }
                // What comes before a crowded start does not need its reads.
                let first = self.order.undecided();
                if let Some(w) = windows.front_mut()
                    && w.seen
                    && w.job.is_none()
                    && let Some(at) = first.filter(|&x| w.lo < x && x < w.hi)
                {
                    let rest = Ahead {
                        lo: at,
                        found: None,
                        ..*w
                    };
                    (w.hi, w.last) = (at, at);
                    windows.insert(1, rest);
                    moved = true;
                }
                if !moved {
                    break;
                }
            }
        }
        self.order.end()
    }
}

/// Writes the records of a contig.
fn writer<'a>(
    out: &'a mut VcfWriter,
    names: &'a [String],
    ploidy: usize,
    tid: usize,
) -> impl FnMut(&crate::calling::caller::VarRecord) -> Result<(), Error> + 'a {
    move |r| {
        let line = variant_line(&names[tid], r, ploidy, false);
        let end = r.pos + r.ref_allele.len() as i64;
        out.record(tid, r.pos, end, line.as_bytes())
    }
}
