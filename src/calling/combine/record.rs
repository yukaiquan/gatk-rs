//! A record of an input, as the merge hands it on.
use crate::calling::gvcf::{Rec, parse_int};
use std::sync::Arc;

/// The longest sample column kept in place, which leaves a [`Record`] of 64 bytes.
pub const SHORT: usize = 30;

/// Nearly all records are reference blocks of one sample. Of those only the
/// place, the FORMAT column and the sample's own are needed, and they are kept
/// in place: with hundreds of inputs, most of the time goes into fetching
/// memory. The FORMAT column is a number from [`Names`].
#[derive(Clone, Debug)]
pub enum Record {
    Block {
        pos: i64,
        end: i64,
        seq: u64,
        tid: u32,
        format: u32,
        len: u8,
        text: [u8; SHORT],
    },
    Full(Arc<Rec>, u32),
}

impl Record {
    pub fn tid(&self) -> usize {
        match self {
            Self::Block { tid, .. } => *tid as usize,
            Self::Full(r, _) => r.tid,
        }
    }
    pub fn pos(&self) -> i64 {
        match self {
            Self::Block { pos, .. } => *pos,
            Self::Full(r, _) => r.pos,
        }
    }
    pub fn end(&self) -> i64 {
        match self {
            Self::Block { end, .. } => *end,
            Self::Full(r, _) => r.end,
        }
    }
    /// Its place in the order in which records are handed out.
    pub fn seq(&self) -> u64 {
        match self {
            Self::Block { seq, .. } => *seq,
            Self::Full(r, _) => r.seq,
        }
    }
    pub fn set_seq(&mut self, n: u64) {
        match self {
            Self::Block { seq, .. } => *seq = n,
            Self::Full(r, _) => Arc::make_mut(r).seq = n,
        }
    }
    pub fn is_block(&self) -> bool {
        match self {
            Self::Block { .. } => true,
            Self::Full(r, _) => r.is_block(),
        }
    }
    pub fn format(&self) -> usize {
        match self {
            Self::Block { format, .. } | Self::Full(_, format) => *format as usize,
        }
    }
    /// The whole line, which a record with ALT alleles always has.
    pub fn full(&self) -> &Rec {
        match self {
            Self::Full(r, _) => r,
            Self::Block { .. } => unreachable!("a reference block has no alleles"),
        }
    }
    /// The column of sample `s`, if the line has it.
    pub fn sample(&self, s: usize) -> Option<&[u8]> {
        match self {
            Self::Block { len, text, .. } => (s == 0).then(|| &text[..*len as usize]),
            Self::Full(r, _) => r.sample(s),
        }
    }
    pub fn sample_texts(&self) -> impl Iterator<Item = &[u8]> {
        let count = match self {
            Self::Block { .. } => 1,
            Self::Full(r, _) => r.sample_count(),
        };
        (0..count).filter_map(|s| self.sample(s))
    }
    /// The depth of a record without INFO DP: each sample's MIN_DP, or DP
    /// without one. `format` is the FORMAT column.
    pub fn depth(&self, format: &[u8]) -> i64 {
        depth(format, self.sample_texts())
    }
}

/// The sum of the samples' MIN_DP, or DP for one without it.
pub fn depth<'a>(format: &[u8], samples: impl Iterator<Item = &'a [u8]>) -> i64 {
    let find = |key: &[u8]| format.split(|&b| b == b':').position(|k| k == key);
    let (min_dp, dp) = (find(b"MIN_DP"), find(b"DP"));
    let value = |s: &'a [u8], i: Option<usize>| -> Option<&'a [u8]> {
        s.split(|&b| b == b':').nth(i?).filter(|v| *v != b".")
    };
    samples
        .filter_map(|s| {
            value(s, min_dp)
                .or_else(|| value(s, dp))
                .and_then(parse_int)
        })
        .sum()
}

/// The distinct FORMAT columns of the inputs. Their numbers are their places.
#[derive(Clone, Default)]
pub struct Names {
    pub list: Vec<Vec<u8>>,
}

impl Names {
    pub fn number(&mut self, format: &[u8]) -> u32 {
        let i = match self.list.iter().position(|f| f == format) {
            Some(i) => i,
            None => {
                self.list.push(format.to_vec());
                self.list.len() - 1
            }
        };
        i as u32
    }
}

/// The records of one input that take part, in the order they joined. There is
/// nearly always one.
#[derive(Default)]
pub struct Active {
    pub first: Option<Record>,
    more: Vec<Record>,
}

impl Active {
    pub fn iter(&self) -> impl Iterator<Item = &Record> {
        self.first.iter().chain(&self.more)
    }
    pub fn get(&self, i: usize) -> &Record {
        match (i, &self.first) {
            (0, Some(x)) => x,
            _ => &self.more[i - 1],
        }
    }
    pub fn push(&mut self, x: Record) {
        if self.first.is_none() {
            self.first = Some(x);
        } else {
            self.more.push(x);
        }
    }
    /// Take out the record with this `seq`.
    pub fn take(&mut self, seq: u64) -> Option<Record> {
        if self.first.as_ref().is_some_and(|x| x.seq() == seq) {
            let next = (!self.more.is_empty()).then(|| self.more.remove(0));
            return std::mem::replace(&mut self.first, next);
        }
        let i = self.more.iter().position(|x| x.seq() == seq)?;
        Some(self.more.remove(i))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_block_fills_one_cache_line() {
        assert_eq!(std::mem::size_of::<Record>(), 64);
        assert_eq!(std::mem::size_of::<Option<Record>>(), 64);
    }

    #[test]
    fn active_records_keep_their_order() {
        let block = |seq| Record::Block {
            pos: 0,
            end: 0,
            seq,
            tid: 0,
            format: 0,
            len: 0,
            text: [0; SHORT],
        };
        let mut a = Active::default();
        (0..4).for_each(|n| a.push(block(n)));
        assert_eq!(a.take(0).unwrap().seq(), 0);
        assert_eq!(a.take(2).unwrap().seq(), 2);
        assert!(a.take(2).is_none());
        let left: Vec<u64> = a.iter().map(Record::seq).collect();
        assert_eq!(left, [1, 3]);
        assert_eq!((a.get(0).seq(), a.get(1).seq()), (1, 3));
    }

    #[test]
    fn depth_takes_min_dp_before_dp() {
        let sum = |f: &str, s: &[&str]| depth(f.as_bytes(), s.iter().map(|x| x.as_bytes()));
        assert_eq!(sum("GT:DP:MIN_DP", &["0/0:9:7", "0/0:5:.", "0/0:4"]), 16);
        assert_eq!(sum("GT:GQ", &["0/0:9"]), 0);
    }
}
