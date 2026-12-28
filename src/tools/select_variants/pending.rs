//! Selected records that wait for their turn.
//!
//! Trimming alleles can move a record right, past the next ones. GATK therefore keeps the
//! records in a `java.util.PriorityQueue` by position until the traversal has got there.
//! Records at the same position leave that queue in an order of its own, so [`Pending`]
//! works like it, step by step.
use crate::{Failure, vcf::output::Output};

struct Row {
    start: i32,
    end: i32,
    line: Vec<u8>,
}

#[derive(Default)]
pub struct Pending {
    /// All rows are on this contig.
    contig: String,
    queue: Vec<Row>,
    /// Used buffers.
    spare: Vec<Vec<u8>>,
}

impl Pending {
    /// Write what lies before the record of the input that comes next.
    pub fn arrive(&mut self, contig: &str, start: i32, out: &mut Output) -> Result<(), Failure> {
        let same = self.contig == contig;
        while self
            .queue
            .first()
            .is_some_and(|r| r.start <= start || !same)
        {
            self.emit(out)?;
        }
        if !same {
            contig.clone_into(&mut self.contig);
        }
        Ok(())
    }

    /// An empty buffer for the next line.
    pub fn buffer(&mut self) -> Vec<u8> {
        self.spare.pop().unwrap_or_default()
    }

    pub fn recycle(&mut self, mut buffer: Vec<u8>) {
        buffer.clear();
        self.spare.push(buffer);
    }

    /// Add a record on the contig that arrived last.
    pub fn push(&mut self, start: i32, end: i32, line: Vec<u8>) {
        self.queue.push(Row { start, end, line });
        let mut at = self.queue.len() - 1;
        while at > 0 {
            let parent = (at - 1) / 2;
            if self.queue[at].start >= self.queue[parent].start {
                break;
            }
            self.queue.swap(at, parent);
            at = parent;
        }
    }

    fn pop(&mut self) -> Option<Row> {
        if self.queue.is_empty() {
            return None;
        }
        let row = self.queue.swap_remove(0);
        let (mut at, n) = (0, self.queue.len());
        while 2 * at + 1 < n {
            let left = 2 * at + 1;
            let start = |i: usize| self.queue[i].start;
            let child = left + usize::from(left + 1 < n && start(left) > start(left + 1));
            if start(at) <= start(child) {
                break;
            }
            self.queue.swap(at, child);
            at = child;
        }
        Some(row)
    }

    fn emit(&mut self, out: &mut Output) -> Result<(), Failure> {
        if let Some(row) = self.pop() {
            out.record(&self.contig, row.start, row.end, &row.line)?;
            self.recycle(row.line);
        }
        Ok(())
    }

    pub fn finish(&mut self, out: &mut Output) -> Result<(), Failure> {
        while !self.queue.is_empty() {
            self.emit(out)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn order_of_a_java_queue() {
        let mut pending = Pending::default();
        // What java.util.PriorityQueue makes of these, compared by their number.
        for name in ["5a", "3a", "5b", "3b", "4a", "3c", "5c", "3d"] {
            let start = i32::from(name.as_bytes()[0] - b'0');
            pending.push(start, start, name.into());
        }
        let mut order = Vec::new();
        while let Some(row) = pending.pop() {
            order.push(String::from_utf8(row.line).unwrap());
        }
        assert_eq!(order.join(" "), "3a 3b 3d 3c 4a 5a 5b 5c");
    }
}
