//! GATK's read filters, as `--read-filter`, `--inverted-read-filter` and
//! `--disable-read-filter` choose them.

use super::io::Interval;
use super::read::{Op, Read, flag};
use std::collections::HashSet;

/// A filter of GATK that looks at one read. What it lets through is kept.
#[derive(Clone, Debug, PartialEq)]
pub enum Filter {
    AllowAll,
    AmbiguousBase(AmbiguousBases),
    FirstOfPair,
    FragmentLength {
        min: i32,
        max: i32,
    },
    /// More clipped bases than this at one end.
    ExcessiveEndClipped(i32),
    IntervalOverlap(Vec<Interval>),
    MappingQuality {
        min: i32,
        max: Option<i32>,
    },
    MappingQualityAvailable,
    MateDifferentStrand,
    MateDistant(i32),
    MateOnSameContigOrNoMappedMate,
    MateUnmappedAndUnmapped,
    NonZeroFragmentLength,
    NotDuplicate,
    NotProperlyPaired,
    NotSecondaryAlignment,
    NotSupplementaryAlignment,
    Overclipped {
        min_aligned: i32,
        one_end: bool,
    },
    Paired,
    PassesVendorQualityCheck,
    PrimaryLine,
    ProperlyPaired,
    ReadLength {
        min: i32,
        max: i32,
    },
    ReadName(HashSet<Vec<u8>>),
    /// Reads of the reverse strand, or of the other.
    ReadStrand(bool),
    SecondOfPair,
    /// At most this share of soft clipped bases.
    SoftClipped {
        ratio: f64,
        only_ends: bool,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AmbiguousBases {
    Share(f64),
    Number(i32),
}

impl Filter {
    pub fn lets_through(&self, r: &Read) -> bool {
        let has = |x: u16| r.flags & x != 0;
        let paired = has(flag::PAIRED);
        let mate_mapped = || paired && !r.mate_unmapped();
        let len = r.seq.len() as i32;
        match self {
            Self::AllowAll => true,
            Self::AmbiguousBase(most) => {
                let most = match most {
                    AmbiguousBases::Share(x) => (f64::from(len) * x) as i32,
                    AmbiguousBases::Number(n) => *n,
                };
                let found = r.seq.iter().filter(|b| **b == b'N').count() as i32;
                found == 0 || found <= most
            }
            Self::FirstOfPair => paired && has(flag::FIRST),
            Self::FragmentLength { min, max } => {
                let size = r.tlen.abs();
                !paired || (size <= i64::from(*max) && size >= i64::from(*min))
            }
            Self::ExcessiveEndClipped(most) => {
                let soft = [r.leading_soft_clip(), r.trailing_soft_clip()];
                let hard = [r.hard_left, r.hard_right];
                let ends = soft.iter().zip(hard).map(|(&s, h)| s as i64 + i64::from(h));
                ends.max() <= Some(i64::from(*most))
            }
            Self::IntervalOverlap(v) => {
                let after = v.partition_point(|x| (x.0, x.2) <= (r.tid, r.start));
                v.get(after).is_some_and(|x| x.0 == r.tid && x.1 < r.end())
            }
            Self::MappingQuality { min, max } => {
                let q = i32::from(r.mapq);
                q >= *min && max.is_none_or(|max| q <= max)
            }
            Self::MappingQualityAvailable => r.mapq != 255,
            Self::MateDifferentStrand => mate_mapped() && r.is_reverse() != has(flag::MATE_REVERSE),
            Self::MateDistant(far) => {
                let apart = (r.start - r.mate_start).abs() >= i64::from(*far);
                mate_mapped() && (apart || r.mate_tid != Some(r.tid))
            }
            Self::MateOnSameContigOrNoMappedMate => !r.mate_elsewhere(),
            Self::MateUnmappedAndUnmapped => !(paired && r.mate_unmapped()),
            Self::NonZeroFragmentLength => r.tlen != 0,
            Self::NotDuplicate => !has(flag::DUPLICATE),
            Self::NotProperlyPaired => paired && !has(flag::PROPER),
            Self::NotSecondaryAlignment => !has(flag::SECONDARY),
            Self::NotSupplementaryAlignment => !has(flag::SUPPLEMENTARY),
            Self::Overclipped {
                min_aligned,
                one_end,
            } => {
                let aligned = r
                    .cigar
                    .iter()
                    .filter(|x| x.0.consumes_read() && x.0 != Op::S);
                let aligned: i64 = aligned.map(|x| i64::from(x.1)).sum();
                let clips = r
                    .cigar
                    .chunk_by(|a, b| a.0 == b.0)
                    .filter(|x| x[0].0 == Op::S);
                let needed = if *one_end { 1 } else { 2 };
                aligned >= i64::from(*min_aligned) || clips.count() < needed
            }
            Self::Paired => paired,
            Self::PassesVendorQualityCheck => !has(flag::QC_FAIL),
            Self::PrimaryLine => !has(flag::SECONDARY | flag::SUPPLEMENTARY),
            Self::ProperlyPaired => paired && has(flag::PROPER),
            Self::ReadLength { min, max } => len >= *min && len <= *max,
            Self::ReadName(names) => names.contains(&r.name[..]),
            Self::ReadStrand(reverse) => r.is_reverse() == *reverse,
            Self::SecondOfPair => paired && has(flag::SECOND),
            Self::SoftClipped { ratio, only_ends } => {
                let all = r.cigar.iter().map(|x| x.1).sum::<u32>() + r.hard_left + r.hard_right;
                let soft = |x: Option<&(Op, u32)>| x.filter(|x| x.0 == Op::S).map_or(0, |x| x.1);
                let clipped: u32 = match only_ends {
                    false => r.cigar.iter().map(|x| soft(Some(x))).sum(),
                    // GATK looks at the outermost element only, which a hard clip may be.
                    true => {
                        let first = soft(r.cigar.first().filter(|_| r.hard_left == 0));
                        let whole = r.cigar.len() == 1 && r.hard_left == 0;
                        let last = r.cigar.last().filter(|_| r.hard_right == 0 && !whole);
                        first + soft(last)
                    }
                };
                let share = match all {
                    0 => 0.0,
                    _ => f64::from(clipped) / f64::from(all),
                };
                share <= *ratio
            }
        }
    }
}

/// The filters of a run. Reads that are not mapped or that do not make sense
/// ([`Read::makes_sense`]) never pass: GATK cannot work on those either.
#[derive(Clone, Debug)]
pub struct Filters {
    /// Reads with one of these flags are out.
    out: u16,
    min_mapq: i32,
    max_mapq: i32,
    /// All others. An inverted filter keeps what it would turn down.
    more: Vec<(Filter, bool)>,
}

impl Filters {
    /// GATK's filters of HaplotypeCaller, without the four that are always there.
    pub fn defaults(min_mapq: i32) -> Vec<Filter> {
        vec![
            Filter::MappingQuality {
                min: min_mapq,
                max: None,
            },
            Filter::MappingQualityAvailable,
            Filter::NotSecondaryAlignment,
            Filter::NotDuplicate,
            Filter::PassesVendorQualityCheck,
        ]
    }

    /// Each with whether it is inverted.
    pub fn new(filters: impl IntoIterator<Item = (Filter, bool)>) -> Self {
        let mut all = Self {
            out: flag::UNMAPPED,
            min_mapq: 0,
            max_mapq: 255,
            more: Vec::new(),
        };
        for (filter, inverted) in filters {
            match (&filter, inverted) {
                (Filter::MappingQuality { min, max }, false) => {
                    all.min_mapq = all.min_mapq.max(*min);
                    all.max_mapq = all.max_mapq.min(max.unwrap_or(255));
                }
                (Filter::MappingQualityAvailable, false) => all.max_mapq = all.max_mapq.min(254),
                (Filter::NotSecondaryAlignment, false) => all.out |= flag::SECONDARY,
                (Filter::NotDuplicate, false) => all.out |= flag::DUPLICATE,
                (Filter::PassesVendorQualityCheck, false) => all.out |= flag::QC_FAIL,
                _ => all.more.push((filter, inverted)),
            }
        }
        all
    }

    /// What the flags and the mapping quality alone decide.
    pub fn pass_flags(&self, flags: u16, mapq: u8) -> bool {
        flags & self.out == 0 && (self.min_mapq..=self.max_mapq).contains(&i32::from(mapq))
    }

    pub fn pass(&self, r: &Read) -> bool {
        self.pass_flags(r.flags, r.mapq)
            && r.makes_sense()
            && (self.more.iter()).all(|(filter, inverted)| filter.lets_through(r) != *inverted)
    }
}

impl Default for Filters {
    fn default() -> Self {
        Self::new(Self::defaults(20).into_iter().map(|x| (x, false)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(cigar: &[(Op, u32)], flags: u16) -> Read {
        let n: u32 = (cigar.iter().filter(|x| x.0.consumes_read()))
            .map(|x| x.1)
            .sum();
        Read {
            name: b"r".to_vec().into(),
            flags,
            start: 100,
            mapq: 30,
            cigar: cigar.into(),
            seq: vec![b'A'; n as usize].into(),
            qual: vec![30; n as usize].into(),
            mate_tid: Some(0),
            mate_start: 150,
            tlen: 90,
            ..Read::default()
        }
    }

    #[test]
    fn filters_keep_what_gatk_keeps() {
        let plain = read(&[(Op::M, 40)], flag::PAIRED | flag::FIRST | flag::PROPER);
        let clipped = read(&[(Op::S, 10), (Op::M, 20), (Op::S, 10)], 0);
        let keeps = |f: Filter| (f.lets_through(&plain), f.lets_through(&clipped));
        assert_eq!(keeps(Filter::FirstOfPair), (true, false));
        assert_eq!(keeps(Filter::SecondOfPair), (false, false));
        assert_eq!(keeps(Filter::NotProperlyPaired), (false, false));
        // A read without a mate has no fragment that could be too long.
        let size = Filter::FragmentLength { min: 0, max: 80 };
        assert_eq!(keeps(size), (false, true));
        assert_eq!(keeps(Filter::ExcessiveEndClipped(9)), (true, false));
        assert_eq!(keeps(Filter::ExcessiveEndClipped(10)), (true, true));
        let over = |min_aligned, one_end| Filter::Overclipped {
            min_aligned,
            one_end,
        };
        assert_eq!(keeps(over(30, false)), (true, false));
        assert_eq!(keeps(over(20, false)), (true, true));
        let soft = |ratio, only_ends| Filter::SoftClipped { ratio, only_ends };
        assert_eq!(keeps(soft(0.5, false)), (true, true));
        assert_eq!(keeps(soft(0.4, true)), (true, false));
        assert_eq!(keeps(Filter::MateDistant(50)), (true, false));
        assert_eq!(keeps(Filter::MateDistant(51)), (false, false));
        let over = Filter::IntervalOverlap(vec![(0, 50, 100), (0, 120, 125)]);
        assert_eq!(keeps(over), (true, false));
        let length = Filter::ReadLength { min: 41, max: 50 };
        assert_eq!(keeps(length), (false, false));
    }

    #[test]
    fn inverted_filters_keep_the_rest() {
        let duplicate = read(&[(Op::M, 40)], flag::DUPLICATE);
        let plain = read(&[(Op::M, 40)], 0);
        let keeps = |f: &Filters| (f.pass(&plain), f.pass(&duplicate));
        assert_eq!(keeps(&Filters::default()), (true, false));
        let without = Filters::defaults(20).into_iter();
        let without = without.filter(|f| *f != Filter::NotDuplicate);
        let mut filters: Vec<(Filter, bool)> = without.map(|f| (f, false)).collect();
        assert_eq!(keeps(&Filters::new(filters.clone())), (true, true));
        filters.push((Filter::NotDuplicate, true));
        assert_eq!(keeps(&Filters::new(filters)), (false, true));
        let high = Filters::new([(Filter::MappingQuality { min: 31, max: None }, false)]);
        assert_eq!(keeps(&high), (false, false));
    }
}
