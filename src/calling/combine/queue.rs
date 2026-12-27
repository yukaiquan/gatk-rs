//! Records from all inputs in the order GATK's merging iterator gives them.
use crate::calling::gvcf::{GvcfReader, Rec};
use crate::calling::io::Error;

/// Hands out records from all inputs in coordinate order, breaking ties the
/// way GATK's merging iterator does: with a binary heap keyed on contig and
/// start only. The order of records that start at the same position decides
/// the merged ALT allele order, so ties must leave the heap in the same order
/// as from Java's, rather than by input.
pub(super) struct MergeQueue {
    heap: Vec<usize>,
    keys: Vec<(usize, i64)>,
    seq: u64,
}

impl MergeQueue {
    pub fn new(readers: &mut [GvcfReader]) -> Result<Self, Error> {
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 0); readers.len()],
            seq: 0,
        };
        for (i, r) in readers.iter_mut().enumerate() {
            if let Some(x) = r.peek()? {
                q.keys[i] = (x.tid, x.pos);
                q.offer(i);
            }
        }
        Ok(q)
    }

    fn less(&self, a: usize, b: usize) -> bool {
        self.keys[a] < self.keys[b]
    }

    /// Add an input: it moves up while it comes strictly before its parent.
    fn offer(&mut self, input: usize) {
        let mut at = self.heap.len();
        self.heap.push(input);
        while at > 0 {
            let above = (at - 1) / 2;
            if !self.less(self.heap[at], self.heap[above]) {
                return;
            }
            self.heap.swap(at, above);
            at = above;
        }
    }

    /// Take the first input: the last one takes its place and moves down while
    /// a child comes strictly before it. Of two equal children the left moves up.
    fn poll(&mut self) -> Option<usize> {
        if self.heap.is_empty() {
            return None;
        }
        let first = self.heap.swap_remove(0);
        let mut at = 0;
        loop {
            let (left, right) = (2 * at + 1, 2 * at + 2);
            if left >= self.heap.len() {
                return Some(first);
            }
            let right_first =
                right < self.heap.len() && self.less(self.heap[right], self.heap[left]);
            let below = if right_first { right } else { left };
            if !self.less(self.heap[below], self.heap[at]) {
                return Some(first);
            }
            self.heap.swap(at, below);
            at = below;
        }
    }

    pub fn head(&self) -> Option<(usize, i64)> {
        self.heap.first().map(|&i| self.keys[i])
    }

    /// Next record and the input it came from.
    pub fn pop(
        &mut self,
        readers: &mut [GvcfReader],
        spare: &mut Vec<Vec<u8>>,
    ) -> Result<Option<(usize, Rec)>, Error> {
        let Some(i) = self.poll() else {
            return Ok(None);
        };
        let mut rec = readers[i].next_rec()?.expect("queued reader has a record");
        rec.seq = self.seq;
        self.seq += 1;
        readers[i].recycle(spare);
        if let Some(x) = readers[i].peek()? {
            self.keys[i] = (x.tid, x.pos);
            self.offer(i);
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
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 10); 4],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![0, 3, 2, 1]);

        // Earlier starts always come first.
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 30), (0, 10), (1, 5), (0, 20)],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![1, 3, 0, 2]);
    }
}
