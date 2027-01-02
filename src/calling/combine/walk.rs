//! Which lines are written, and which records are in each.
use super::Place;

/// What to do next in a piece.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Step {
    /// The next record joins.
    Join,
    /// Record `seq` of an input leaves.
    Leave { input: usize, seq: u64 },
    /// Write a reference block up to and including `end`. `base` is where its
    /// REF comes from.
    Block { from: Place, end: i64, base: Place },
    /// Write a record with ALT alleles.
    Variant { at: Place, base: Place },
}

/// A record in the merge, as far as [`Walk`] needs it.
#[derive(Clone, Copy)]
pub(super) struct Held {
    pub input: usize,
    pub seq: u64,
    pub tid: usize,
    pub pos: i64,
    pub end: i64,
    pub block: bool,
}

/// Decides which lines are written and which records are in each, step by step
/// as GATK's CombineGVCFs does. Without intervals every record leaves where it
/// ends. With `-L`, a record that ends outside the intervals stays until its
/// samples have a new one, and lines can start before an interval or cover the
/// gap between two.
pub(super) struct Walk {
    /// Records taking part, in merge order.
    pub held: Vec<Held>,
    /// Whether an input's samples are taking part (GATK `samples`).
    present: Vec<bool>,
    /// Which inputs have a record in the group that joins.
    arriving: Vec<bool>,
    /// The end of the last line, and where the REF of a block after it comes from.
    last: Option<Place>,
    after: Place,
    /// Contig of the last records that joined.
    pub tid: usize,
    intervals: Option<Vec<(usize, i64, i64)>>,
    /// A block ends before every multiple of this 1-based position, if it is not 0.
    break_at: i64,
    /// Whether records of one contig were held on the next.
    pub crossed: bool,
    /// Where the last line starts, and whether one started before an earlier one.
    latest: Place,
    pub unsorted: bool,
}

impl Walk {
    pub fn new(
        inputs: usize,
        intervals: Option<Vec<(usize, i64, i64)>>,
        break_at: i64,
    ) -> Self {
        Self {
            held: Vec::new(),
            present: vec![false; inputs],
            arriving: vec![false; inputs],
            last: None,
            after: (0, 0),
            tid: 0,
            intervals,
            break_at,
            crossed: false,
            latest: (0, 0),
            unsorted: false,
        }
    }

    /// All records that start at one place join (GATK `apply`).
    pub fn join(&mut self, (tid, pos): Place, new: &[Held], steps: &mut Vec<Step>) {
        if let Some(first) = self.held.first() {
            let from = match self.last {
                Some(x) if x.0 == first.tid => x,
                _ => (first.tid, first.pos),
            };
            let to = if from.0 == tid {
                pos - 1
            } else {
                self.furthest()
            };
            self.stops(from, to, steps);
        }
        // Nothing to write or replace: the last line ends just before.
        let skip =
            self.last.is_some_and(|x| x.1 + 1 == pos) && new.iter().all(|x| !self.present[x.input]);
        if !skip && pos > 0 {
            self.line((tid, pos - 1), Some(new), (tid, pos), steps);
        }
        self.held.extend_from_slice(new);
        steps.extend(new.iter().map(|_| Step::Join));
        for x in &self.held {
            self.present[x.input] = true;
            self.crossed |= x.tid != tid;
        }
        self.tid = tid;
    }

    /// The inputs have ended (GATK `onTraversalSuccess`).
    pub fn finish(&mut self, steps: &mut Vec<Step>) {
        if let Some(x) = self.held.first() {
            self.stops((x.tid, x.pos), self.furthest(), steps);
        }
    }

    fn furthest(&self) -> i64 {
        self.held.iter().map(|x| x.end).max().unwrap_or(-1)
    }

    /// The lines due before the next record starts: one up to each record's
    /// end, and one for each position of a variant record, but only at
    /// positions inside the intervals (GATK `createIntermediateVariants`).
    fn stops(&mut self, (tid, from): Place, to: i64, steps: &mut Vec<Step>) {
        let mut p = from;
        loop {
            let due = self.held.iter().filter(|x| x.end >= p);
            let next = due.map(|x| if x.block { x.end } else { x.pos.max(p) });
            // GATK `getIntermediateStopSites`: none at the very end.
            let n = self.break_at;
            let broken = (n > 0).then(|| (p + 2 + n - 1) / n * n - 2);
            let broken = broken.filter(|&x| x < to);
            let Some(stop) = next.min().map(|x| broken.map_or(x, |y| x.min(y))) else {
                return;
            };
            if stop > to {
                return;
            }
            let Some(inside) = self.inside(tid, stop) else {
                return;
            };
            if inside > stop {
                p = inside;
                continue;
            }
            self.line((tid, stop), None, (self.tid, stop), steps);
            p = stop + 1;
        }
    }

    fn start(&mut self, at: Place) {
        self.unsorted |= at < self.latest;
        self.latest = at;
    }

    /// The first position from `p` on inside the intervals.
    fn inside(&self, tid: usize, p: i64) -> Option<i64> {
        let Some(v) = &self.intervals else {
            return Some(p);
        };
        let x = v.get(v.partition_point(|x| (x.0, x.2) <= (tid, p)))?;
        (x.0 == tid).then(|| p.max(x.1))
    }

    /// Write the line that ends at `at`, unless one has, and let the records
    /// that end there or give way to `new` leave (GATK `endPreviousStates`).
    /// `base` is where the REF of a position without a record of its own comes
    /// from: before `new`, that is where `new` starts, one past `at`.
    fn line(&mut self, at: Place, new: Option<&[Held]>, base: Place, steps: &mut Vec<Step>) {
        let Some(&first) = self.held.last() else {
            return;
        };
        if self.last.is_none_or(|x| at > x) {
            if self.held.iter().all(|x| x.block) {
                let (from, base) = match self.last {
                    Some((t, p)) if t == first.tid && first.pos <= p => ((t, p + 1), self.after),
                    _ => ((first.tid, first.pos), (first.tid, first.pos)),
                };
                let end = at.1;
                steps.push(Step::Block { from, end, base });
                self.start(from);
            } else {
                let at = (first.tid, at.1);
                steps.push(Step::Variant { at, base });
                self.start(at);
            }
            self.last = Some((first.tid, at.1));
            self.after = match new {
                Some(_) => base,
                None => (base.0, at.1 + 1),
            };
        }
        let new = new.unwrap_or_default();
        new.iter().for_each(|x| self.arriving[x.input] = true);
        let (present, arriving) = (&mut self.present, &self.arriving);
        self.held.retain(|x| {
            let leaves = x.end == at.1 || arriving[x.input];
            if leaves {
                let (input, seq) = (x.input, x.seq);
                steps.push(Step::Leave { input, seq });
                present[input] = false;
            }
            !leaves
        });
        new.iter().for_each(|x| self.arriving[x.input] = false);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The lines a walk over `records` (input, contig, first and last 1-based
    /// position, whether a block) writes, as `contig:start-end`, `*` for a variant.
    fn lines(
        records: &[(usize, usize, i64, i64, bool)],
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> (Vec<String>, Walk) {
        let mut walk = Walk::new(3, intervals, 0);
        let mut steps = Vec::new();
        for g in records.chunk_by(|a, b| (a.1, a.2) == (b.1, b.2)) {
            let new: Vec<Held> = g
                .iter()
                .map(|&(input, tid, first, end, block)| Held {
                    input,
                    seq: 0,
                    tid,
                    pos: first - 1,
                    end: end - 1,
                    block,
                })
                .collect();
            walk.join((g[0].1, g[0].2 - 1), &new, &mut steps);
        }
        walk.finish(&mut steps);
        let text = steps.iter().filter_map(|s| match s {
            Step::Block { from, end, .. } => Some(format!("{}:{}-{}", from.0, from.1 + 1, end + 1)),
            Step::Variant { at, .. } => Some(format!("{}:{}*", at.0, at.1 + 1)),
            _ => None,
        });
        (text.collect(), walk)
    }

    #[test]
    fn lines_follow_gatk_at_interval_edges() {
        // Input 1 starts inside a block of input 0, then a deletion of input 1.
        let records = [
            (0, 0, 1, 10, true),
            (1, 0, 4, 20, true),
            (0, 0, 11, 30, true),
            (1, 0, 21, 23, false),
            (1, 0, 24, 30, true),
        ];
        let (all, _) = lines(&records, None);
        let want = [
            "0:1-3", "0:4-10", "0:11-20", "0:21*", "0:22*", "0:23*", "0:24-30",
        ];
        assert_eq!(all, want);
        // Lines start with the records, before the interval 6-22, and end at
        // the last boundary inside it.
        let (cut, walk) = lines(&records[..4], Some(vec![(0, 5, 22)]));
        assert_eq!(cut, want[..5]);
        assert_eq!(walk.held.len(), 2);
        // Between intervals 6-12 and 27-40, one line covers the gap.
        let two = Some(vec![(0, 5, 12), (0, 26, 40)]);
        let (gap, _) = lines(&[records[0], records[1], records[2], records[4]], two);
        assert_eq!(gap, ["0:1-3", "0:4-10", "0:11-23", "0:24-30"]);
    }

    #[test]
    fn cut_records_go_on_to_the_next_contig_as_in_gatk() {
        let records = [
            (0, 0, 1, 50, true),
            (1, 0, 1, 60, true),
            (0, 1, 20, 40, true),
            (1, 1, 30, 40, true),
        ];
        let intervals = Some(vec![(0, 4, 10), (1, 24, 40)]);
        let (cut, walk) = lines(&records, intervals);
        assert_eq!(cut, ["0:1-19", "1:20-29", "1:30-40"]);
        assert!(walk.crossed && !walk.unsorted);
        // Here a line would go back to the first contig, where GATK stops too.
        let records = [
            (0, 0, 1, 50, true),
            (1, 0, 1, 60, true),
            (0, 1, 1, 3, true),
            (0, 1, 5, 9, true),
        ];
        let (_, walk) = lines(&records, Some(vec![(0, 0, 10), (1, 0, 40)]));
        assert!(walk.unsorted);
    }
}
