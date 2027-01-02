//! What GATK draws from its random generator, in order, when it writes a VCF.
//!
//! Two things take numbers from one generator: the choice of the reads that stay at a
//! crowded start, when the reads there are read, and the QD of a record that would be
//! 35 or more, when its region is called. Which comes first depends on how far GATK has
//! read by then:
//!
//! - It calls a region once the next one is ready, which is at the first locus past the
//!   next region's padded span (`AssemblyRegionIterator`).
//! - At a locus it has read up to the next covered position C (`LocusIteratorByState`),
//!   looked at the first read after C, and for that one has chosen the reads of its start,
//!   and of the start after it if only one read is there (`PushToPullIterator`).
use super::input::{Marks, Thinner};
use crate::calling::annotation::draw_qd;
use crate::calling::caller::VarRecord;
use crate::calling::io::Error;
use crate::calling::pileup::Region;
use std::collections::VecDeque;

/// The end of a contig.
const END: i64 = i64::MAX;

/// Puts the draws of a run in order, contig by contig.
pub(super) struct Order {
    thinner: Thinner,
    tid: usize,
    /// The stretches [start, end) of the contig that are called.
    spans: Vec<(i64, i64)>,
    /// What is known of the reads (see [`Marks`]) before position `until`.
    starts: VecDeque<(i64, bool)>,
    covered: VecDeque<(i64, i64)>,
    until: i64,
    /// Crowded starts not decided yet, with their numbers of reads.
    crowded: VecDeque<(i64, u32)>,
    /// The locus where each region was ready, from the first one not written.
    ready: VecDeque<i64>,
    last_ready: i64,
    /// The records of the same regions, as far as they have been called.
    called: VecDeque<Vec<VarRecord>>,
    /// The regions of the loci before this one are known.
    reached: i64,
}

impl Order {
    pub fn new(thinner: Thinner) -> Self {
        Self {
            thinner,
            tid: 0,
            spans: Vec::new(),
            starts: VecDeque::new(),
            covered: VecDeque::new(),
            until: 0,
            crowded: VecDeque::new(),
            ready: VecDeque::new(),
            last_ready: -1,
            called: VecDeque::new(),
            reached: 0,
        }
    }

    /// Go on to a contig of which `spans` are called.
    pub fn begin(&mut self, tid: usize, spans: Vec<(i64, i64)>) {
        self.tid = tid;
        self.spans = spans;
        self.starts.clear();
        self.covered.clear();
        (self.until, self.last_ready, self.reached) = (0, -1, 0);
    }

    /// Take in the next stretch of reads and its crowded starts.
    pub fn see(&mut self, marks: &Marks, crowded: &[(i64, u32)]) {
        let until = self.until;
        let new = marks.starts.iter().filter(|x| x.0 >= until);
        self.starts.extend(new.copied());
        for &(start, end) in &marks.covered {
            // The left end of a read can be left out as adaptor, so what reads cover from
            // here on can change with reads that start later.
            let (start, end) = (start.max(until), end.min(marks.until));
            if start >= end {
                continue;
            }
            match self.covered.back_mut() {
                Some(last) if start <= last.1 => last.1 = last.1.max(end),
                _ => self.covered.push_back((start, end)),
            }
        }
        let new = crowded.iter().filter(|x| x.0 >= until);
        self.crowded.extend(new.copied());
        self.until = until.max(marks.until);
    }

    /// The next regions, and up to where all are known.
    pub fn regions(&mut self, regions: &[Region], reached: i64) {
        for r in regions {
            let from = (self.last_ready.saturating_add(1))
                .max(r.found_at)
                .max(r.padded_end);
            self.last_ready = self.locus(from);
            self.ready.push_back(self.last_ready);
        }
        self.reached = reached;
    }

    /// The records of the next region.
    pub fn records(&mut self, records: Vec<VarRecord>) {
        self.called.push_back(records);
    }

    /// The first crowded start that is not decided.
    pub fn undecided(&self) -> Option<i64> {
        self.crowded.front().map(|x| x.0)
    }

    /// Draw what can be drawn, and `write` the records that have all they need.
    /// Returns whether anything was done.
    pub fn advance(
        &mut self,
        mut write: impl FnMut(&VarRecord) -> Result<(), Error>,
    ) -> Result<bool, Error> {
        let mut done = false;
        loop {
            // Up to where reads have been chosen when the first region is called.
            let (limit, known) = match self.ready.get(1) {
                Some(&at) => self.chosen(at),
                None => (self.chosen(self.locus(self.reached)).0, self.until == END),
            };
            let first = self.crowded.front().map(|x| x.0);
            if let Some(records) = self.called.front_mut()
                && (!records.iter().any(|r| r.draws_qd)
                    || (known && first.is_none_or(|start| start > limit)))
            {
                for r in records {
                    if r.draws_qd {
                        let qd = r.info.iter_mut().find(|x| x.0 == "QD");
                        qd.expect("a QD to draw").1 = draw_qd(self.thinner.rng());
                    }
                    write(r)?;
                }
                self.called.pop_front();
                self.ready.pop_front();
                self.forget();
            } else if first.is_some_and(|start| start <= limit) {
                let next = self.crowded.pop_front();
                self.thinner.decide(self.tid, next.into_iter().collect());
            } else {
                return Ok(done);
            }
            done = true;
        }
    }

    /// All reads and regions of the contig are known.
    pub fn complete(&mut self) {
        (self.until, self.reached) = (END, END);
    }

    /// The contig has ended.
    pub fn end(&self) -> Result<(), Error> {
        match self.called.is_empty() && self.ready.is_empty() && self.crowded.is_empty() {
            true => Ok(()),
            false => Err("regions of a contig are left over".into()),
        }
    }

    /// The first locus from `from` on, or [`END`].
    fn locus(&self, from: i64) -> i64 {
        let i = self.spans.partition_point(|x| x.1 <= from);
        self.spans.get(i).map_or(END, |x| x.0.max(from))
    }

    /// Up to which start the reads have been chosen when GATK is at the locus `at`,
    /// and whether that is certain: it can be more than what is known so far.
    fn chosen(&self, at: i64) -> (i64, bool) {
        let all = match self.until {
            END => (END, true),
            until => (until - 1, false),
        };
        // At the last locus it goes on to the last read.
        let next = self.locus(at.saturating_add(1));
        if next == END {
            return all;
        }
        let i = self.covered.partition_point(|x| x.1 <= next);
        let Some(covered) = self.covered.get(i).map(|x| x.0.max(next)) else {
            return all;
        };
        let i = self.starts.partition_point(|x| x.0 <= covered);
        let last = match self.starts.get(i) {
            Some((_, true)) => self.starts.get(i + 1),
            x => x,
        };
        last.map_or(all, |x| (x.0, true))
    }

    /// Drop what is no longer asked for.
    fn forget(&mut self) {
        let from = self.ready.front().copied().unwrap_or(0);
        while self.starts.front().is_some_and(|x| x.0 < from) {
            self.starts.pop_front();
        }
        while self.covered.front().is_some_and(|x| x.1 <= from) {
            self.covered.pop_front();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::hc::HcConfig;
    use crate::calling::hc::input::Shared;
    use crate::calling::io::Contig;

    #[test]
    fn a_later_read_can_cover_what_an_earlier_one_leaves_out() {
        let (cfg, contigs) = (HcConfig::default(), [Contig::new("a", 1_000)]);
        let shared = Shared::new(1, None, &[], &contigs, &cfg, None, None);
        let mut order = Order::new(Thinner::new(shared, &cfg));
        order.begin(0, vec![(0, 1_000)]);
        let marks = |starts: &[i64], covered: &[(i64, i64)], until| Marks {
            starts: starts.iter().map(|&x| (x, false)).collect(),
            covered: covered.to_vec(),
            until,
        };
        // The read at 50 is adaptor up to 90.
        order.see(&marks(&[10, 50], &[(10, 40), (90, 150)], 60), &[]);
        let second = marks(&[10, 50, 70, 80, 120], &[(10, 40), (70, 150)], 130);
        order.see(&second, &[]);
        assert_eq!(order.chosen(45), (80, true));
        assert_eq!(order.chosen(20), (50, true));
    }
}
