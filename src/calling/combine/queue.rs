//! Records from all inputs in the order GATK's merging iterator gives them.
use super::record::{Names, Record};
use crate::calling::gvcf::{GvcfReader, scan::place};
use crate::calling::io::Error;
use std::sync::Mutex;

/// Hands out records from all inputs in coordinate order, breaking ties the
/// way GATK's merging iterator does: with a binary heap keyed on contig and
/// start only. The order of records that start at the same position decides
/// the merged ALT allele order, so ties must leave the heap in the same order
/// as from Java's, rather than by input.
pub(super) struct MergeQueue {
    heap: Heap,
    /// The next record of each input.
    next: Vec<Option<Record>>,
    seq: u64,
}

/// The place of each input's next record, as one number, and the input. The
/// order among equal places is that of Java's `PriorityQueue`.
#[derive(Default)]
pub(super) struct Heap(Vec<(u64, usize)>);

impl Heap {
    /// Add an input: it moves up while it comes strictly before its parent.
    pub fn offer(&mut self, place: u64, input: usize) {
        let new = (place, input);
        let mut at = self.0.len();
        self.0.push(new);
        let heap = self.0.as_mut_slice();
        while at > 0 {
            let above = (at - 1) / 2;
            if new.0 >= heap[above].0 {
                break;
            }
            heap[at] = heap[above];
            at = above;
        }
        heap[at] = new;
    }

    /// Take the first input: the last one takes its place and moves down while
    /// a child comes strictly before it. Of two equal children the left moves up.
    pub fn poll(&mut self) -> Option<usize> {
        let last = self.0.pop()?;
        let heap = self.0.as_mut_slice();
        let Some(&(_, first)) = heap.first() else {
            return Some(last.1);
        };
        let mut at = 0;
        while let Some(left) = heap.get(2 * at + 1) {
            let right = heap.get(2 * at + 2).map_or(u64::MAX, |x| x.0);
            // Without a branch, since nobody can tell which one it will be.
            let below = 2 * at + 1 + usize::from(right < left.0);
            if heap[below].0 >= last.0 {
                break;
            }
            heap[at] = heap[below];
            at = below;
        }
        heap[at] = last;
        Some(first)
    }

    pub fn head(&self) -> Option<u64> {
        Some(self.0.first()?.0)
    }
}

impl MergeQueue {
    pub fn new(readers: &mut [GvcfReader], names: &Mutex<Names>) -> Result<Self, Error> {
        let mut q = MergeQueue {
            heap: Heap::default(),
            next: Vec::with_capacity(readers.len()),
            seq: 0,
        };
        for (i, r) in readers.iter_mut().enumerate() {
            q.next.push(r.next_in_merge(names)?);
            if let Some(x) = &q.next[i] {
                q.heap.offer(place((x.tid(), x.pos())), i);
            }
        }
        Ok(q)
    }

    pub fn head(&self) -> Option<(usize, i64)> {
        let x = self.heap.head()?;
        Some(((x >> 40) as usize, (x & ((1 << 40) - 1)) as i64))
    }

    /// Next record and the input it came from.
    pub fn pop(
        &mut self,
        readers: &mut [GvcfReader],
        names: &Mutex<Names>,
        spare: &mut Vec<Vec<u8>>,
    ) -> Result<Option<(usize, Record)>, Error> {
        let Some(i) = self.heap.poll() else {
            return Ok(None);
        };
        let mut rec = self.next[i].take().expect("a queued input has a record");
        rec.set_seq(self.seq);
        self.seq += 1;
        readers[i].recycle(spare);
        self.next[i] = readers[i].next_in_merge(names)?;
        if let Some(x) = &self.next[i] {
            self.heap.offer(place((x.tid(), x.pos())), i);
        }
        Ok(Some((i, rec)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merge_queue_breaks_ties_like_java_priority_queue() {
        // Four inputs whose next records all start at the same position.
        let mut q = Heap::default();
        (0..4).for_each(|i| q.offer(place((0, 10)), i));
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![0, 3, 2, 1]);

        // Earlier starts always come first.
        let places = [(0, 30), (0, 10), (1, 5), (0, 20)];
        for (i, at) in places.into_iter().enumerate() {
            q.offer(place(at), i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![1, 3, 0, 2]);
    }
}
