//! The mates of CRAM records, as htsjdk works them out.
//!
//! Where both reads of a pair lie in one slice, a CRAM can leave out what one says about
//! the other, and link the two instead. Readers then put it back, and TLEN has a sign for
//! which the specification leaves a choice where both reads start at one position: htsjdk
//! makes that of the first read of the pair positive, noodles that of the read that ends
//! first. htsjdk also sets and clears the flags that tell about the mate; noodles only sets
//! them. noodles does not say which records are linked, so that is read from the blocks.
use noodles::core::Position;
use noodles::sam::alignment::record::{
    Cigar, Data, Flags, MappingQuality, QualityScores, QualityScoresRef, Sequence, SequenceRef,
};
use noodles::{cram, fasta, sam};
use std::borrow::Cow;
use std::fmt::Debug;
use std::io;

const DETACHED: i32 = 2;
const MATE_DOWNSTREAM: i32 = 4;

/// Hands over the records of a container, in order, with their mates as htsjdk has them,
/// while `take` wants more. Returns whether it still does.
pub fn each_record<E: From<io::Error>>(
    container: &cram::io::reader::Container,
    references: &fasta::Repository,
    header: &sam::Header,
    mut take: impl FnMut(&Linked<cram::Record>) -> Result<bool, E>,
) -> Result<bool, E> {
    let compression = container.compression_header()?;
    let links = Links::of(&compression);
    for slice in container.slices() {
        let slice = slice?;
        let (core, external) = slice.decode_blocks()?;
        let records = slice.records(references, header, &compression, &core, &external)?;
        let mates = match &links {
            Some(links) => links.mates(records.iter(), header, &external)?,
            None => Vec::new(),
        };
        let mates = mates.into_iter().chain(std::iter::repeat(None));
        for (record, mate) in records.iter().zip(mates) {
            if !take(&Linked { record, mate })? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Where the numbers of a data series are.
#[derive(Debug, PartialEq)]
enum Series {
    /// In a block of their own.
    Block(i32),
    /// Nowhere: they are all the same.
    Always(i32),
}

/// What says which records of a container are linked.
#[derive(Debug, PartialEq)]
struct Links {
    flags: Series,
    distances: Series,
}

/// What a record says about its mate.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Mate {
    flags: Flags,
    contig: Option<usize>,
    start: Option<Position>,
    template_length: i32,
}

/// What the other records of a template need to know of one.
struct Segment {
    flags: Flags,
    contig: Option<usize>,
    start: Option<Position>,
    end: Option<Position>,
}

impl Links {
    /// From a compression header. noodles shows its encodings only when it prints them.
    /// `None` where the two series share a block with others, which neither htslib nor
    /// htsjdk writes; the mates then stay as noodles has them.
    fn of(compression_header: &impl Debug) -> Option<Self> {
        let text = format!("{compression_header:?}");
        let flags = series(&text, "cram_flags")?;
        // Without a link anywhere the distances can be missing.
        let distances = series(&text, "mate_distances").unwrap_or(Series::Always(0));
        Some(Self { flags, distances })
    }

    /// The mates of the linked records among the `records` of a slice, with its external
    /// blocks.
    fn mates<R: sam::alignment::Record>(
        &self,
        records: impl Iterator<Item = R>,
        header: &sam::Header,
        blocks: &[(i32, Cow<'_, [u8]>)],
    ) -> io::Result<Vec<Option<Mate>>> {
        let mut flags = Numbers::new(&self.flags, blocks);
        let mut distances = Numbers::new(&self.distances, blocks);
        let mut segments = Vec::new();
        let mut next = Vec::new();
        for (i, record) in records.enumerate() {
            let own = flags.next()?;
            let linked = own & DETACHED == 0;
            let bam_flags = record.flags()?;
            let after = match linked && own & MATE_DOWNSTREAM != 0 {
                true => Some(i + 1 + distances.next()? as usize),
                false => None,
            };
            next.push((linked, after.filter(|_| bam_flags.is_segmented())));
            segments.push(Segment {
                flags: bam_flags,
                contig: record.reference_sequence_id(header).transpose()?,
                start: record.alignment_start().transpose()?,
                end: record.alignment_end().transpose()?,
            });
        }
        let mut out: Vec<Option<Mate>> = vec![None; segments.len()];
        for first in 0..segments.len() {
            // A template is done from its first record on.
            if next[first].1.is_none() || out[first].is_some() {
                continue;
            }
            let mut last = first;
            while let Some(after) = next[last].1 {
                let mate = segments.get(after).ok_or_else(|| {
                    let text = "a CRAM record has its mate outside of its slice";
                    io::Error::new(io::ErrorKind::InvalidData, text)
                })?;
                out[last] = Some(Mate::new(&segments[last], mate, 0));
                last = after;
            }
            let length = template_length(&segments[first], &segments[last]);
            out[last] = Some(Mate::new(&segments[last], &segments[first], -length));
            if let Some(mate) = &mut out[first] {
                mate.template_length = length;
            }
        }
        Ok(out)
    }
}

impl Mate {
    fn new(own: &Segment, mate: &Segment, template_length: i32) -> Self {
        let mut flags = own.flags;
        flags.set(Flags::MATE_UNMAPPED, mate.flags.is_unmapped());
        let reverse = mate.flags.is_reverse_complemented();
        flags.set(Flags::MATE_REVERSE_COMPLEMENTED, reverse);
        Self {
            flags,
            contig: mate.contig,
            start: mate.start.filter(|_| mate.contig.is_some()),
            template_length,
        }
    }
}

/// htsjdk `CRAMCompressionRecord.computeInsertSize`: of `first`; that of `last` is the
/// negative of it.
fn template_length(first: &Segment, last: &Segment) -> i32 {
    let (Some(start), Some(end), Some(last_start), Some(last_end)) =
        (first.start, first.end, last.start, last.end)
    else {
        return 0;
    };
    if first.flags.is_unmapped() || last.flags.is_unmapped() || first.contig != last.contig {
        return 0;
    }
    let span = usize::from(end.max(last_end)) - usize::from(start.min(last_start)) + 1;
    let positive = match start.cmp(&last_start) {
        std::cmp::Ordering::Less => true,
        std::cmp::Ordering::Equal => first.flags.is_first_segment(),
        std::cmp::Ordering::Greater => false,
    };
    if positive {
        span as i32
    } else {
        -(span as i32)
    }
}

fn series(text: &str, name: &str) -> Option<Series> {
    let (_, rest) = text.split_once(&format!("{name}: Some(Encoding("))?;
    let (kind, rest) = rest.split_once(" { ")?;
    let number = |rest: &str, before: &str, after: char| -> Option<i32> {
        rest.strip_prefix(before)?.split(after).next()?.parse().ok()
    };
    match kind {
        "External" => number(rest, "block_content_id: ", ' ').map(Series::Block),
        // One number that takes no bits.
        "Huffman" => number(rest, "alphabet: [", ']').map(Series::Always),
        _ => None,
    }
}

/// The ITF8 numbers of a series.
struct Numbers<'a> {
    always: Option<i32>,
    bytes: &'a [u8],
}

impl<'a> Numbers<'a> {
    fn new(series: &Series, blocks: &'a [(i32, Cow<'_, [u8]>)]) -> Self {
        match series {
            Series::Always(x) => Self {
                always: Some(*x),
                bytes: &[],
            },
            Series::Block(id) => Self {
                always: None,
                bytes: (blocks.iter().find(|x| x.0 == *id)).map_or(&[], |x| &x.1),
            },
        }
    }

    fn next(&mut self) -> io::Result<i32> {
        if let Some(x) = self.always {
            return Ok(x);
        }
        let ends = || io::Error::new(io::ErrorKind::UnexpectedEof, "a CRAM block is too short");
        let first = *self.bytes.first().ok_or_else(ends)?;
        let more = (first.leading_ones() as usize).min(4);
        let (number, rest) = self.bytes.split_at_checked(1 + more).ok_or_else(ends)?;
        self.bytes = rest;
        let mut x = i32::from(first) & (0xff >> (more + 1).min(4));
        for (i, &byte) in number[1..].iter().enumerate() {
            x = match i {
                3 => x << 4 | i32::from(byte & 15),
                _ => x << 8 | i32::from(byte),
            };
        }
        Ok(x)
    }
}

/// A record with what htsjdk says about its mate.
pub struct Linked<R> {
    record: R,
    mate: Option<Mate>,
}

impl<R: sam::alignment::Record> sam::alignment::Record for Linked<R> {
    fn name(&self) -> Option<&bstr::BStr> {
        self.record.name()
    }

    fn flags(&self) -> io::Result<Flags> {
        self.mate
            .map_or_else(|| self.record.flags(), |x| Ok(x.flags))
    }

    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.record.reference_sequence_id(header)
    }

    fn alignment_start(&self) -> Option<io::Result<Position>> {
        self.record.alignment_start()
    }

    fn mapping_quality(&self) -> Option<io::Result<MappingQuality>> {
        self.record.mapping_quality()
    }

    fn cigar(&self) -> Box<dyn Cigar + '_> {
        self.record.cigar()
    }

    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        match &self.mate {
            Some(mate) => mate.contig.map(Ok),
            None => self.record.mate_reference_sequence_id(header),
        }
    }

    fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        match &self.mate {
            Some(mate) => mate.start.map(Ok),
            None => self.record.mate_alignment_start(),
        }
    }

    fn template_length(&self) -> io::Result<i32> {
        match &self.mate {
            Some(mate) => Ok(mate.template_length),
            None => self.record.template_length(),
        }
    }

    fn sequence(&self) -> Box<dyn Sequence + '_> {
        self.record.sequence()
    }

    fn sequence_ref(&self) -> SequenceRef<'_> {
        self.record.sequence_ref()
    }

    fn quality_scores(&self) -> Box<dyn QualityScores + '_> {
        self.record.quality_scores()
    }

    fn quality_scores_ref(&self) -> QualityScoresRef<'_> {
        self.record.quality_scores_ref()
    }

    fn data(&self) -> Box<dyn Data<'_> + '_> {
        self.record.data()
    }

    fn alignment_span(&self) -> Option<io::Result<usize>> {
        self.record.alignment_span()
    }

    fn alignment_end(&self) -> Option<io::Result<Position>> {
        self.record.alignment_end()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::RecordBuf;

    fn record(flags: u16, start: usize, bases: usize) -> RecordBuf {
        use noodles::sam::alignment::record::cigar::{Op, op::Kind};
        RecordBuf::builder()
            .set_flags(Flags::from(flags))
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::new(start).unwrap())
            .set_cigar([Op::new(Kind::Match, bases)].into_iter().collect())
            .build()
    }

    /// The flags, start and TLEN of the mate of each record.
    fn mates(
        records: &[RecordBuf],
        flags: &[u8],
        distances: &[u8],
    ) -> Vec<Option<(u16, usize, i32)>> {
        let links = Links {
            flags: Series::Block(7),
            distances: Series::Block(9),
        };
        let blocks = [(9, distances.into()), (7, flags.into())];
        let mates = links.mates(records.iter().cloned(), &sam::Header::default(), &blocks);
        let brief = |x: Mate| {
            (
                x.flags.bits(),
                usize::from(x.start.unwrap()),
                x.template_length,
            )
        };
        mates.unwrap().into_iter().map(|x| x.map(brief)).collect()
    }

    #[test]
    fn linked_mates_are_those_of_htsjdk() {
        // Both start at one place: the first read of the pair has the positive TLEN, also
        // where it comes second. The flag of a reverse mate goes where the mate is not.
        let second = record(0x1 | 0x80 | 0x20, 50, 30);
        let alone = record(0, 50, 10);
        let first = record(0x1 | 0x40 | 0x10, 50, 40);
        let found = mates(&[second, alone, first], &[4, 2, 0], &[1]);
        assert_eq!(found, [Some((0xa1, 50, -40)), None, Some((0x51, 50, 40))]);
        // Otherwise it is the read that starts first.
        let (a, b) = (record(0x81, 60, 30), record(0x41 | 0x10, 50, 30));
        let found = mates(&[a, b], &[4, 0], &[0]);
        assert_eq!(found, [Some((0xa1, 50, -40)), Some((0x51, 60, 40))]);
        // With three reads, each points to the next and only the ends have a TLEN.
        let three = [10, 20, 30].map(|x| record(0x1 | 0x40, x, 10));
        let found = mates(&three, &[4, 4, 0], &[0, 0]);
        let starts = [
            Some((0x41, 20, 30)),
            Some((0x41, 30, 0)),
            Some((0x41, 10, -30)),
        ];
        assert_eq!(found, starts);
    }

    #[test]
    fn series_are_found_in_the_header_as_noodles_prints_it() {
        // If this fails after an update of noodles, `series` has to follow it.
        let text = "cram_flags: Some(Encoding(External { block_content_id: 12 })), \
                    mate_distances: Some(Encoding(Huffman { alphabet: [3], bit_lens: [0] })), \
                    names: None";
        assert_eq!(series(text, "cram_flags"), Some(Series::Block(12)));
        assert_eq!(series(text, "mate_distances"), Some(Series::Always(3)));
        assert_eq!(series(text, "names"), None);
        assert_eq!(
            series(&text.replace("[3]", "[3, 4]"), "mate_distances"),
            None
        );
    }

    #[test]
    fn numbers_are_read_as_itf8() {
        let bytes: &[u8] = &[
            0x7f, 0x80, 0xff, 0xc1, 0x02, 0x03, 0xe0, 1, 2, 3, 0xff, 255, 255, 255, 15,
        ];
        let blocks = [(1, bytes.into())];
        let mut numbers = Numbers::new(&Series::Block(1), &blocks);
        let read: Vec<i32> = (0..5).map(|_| numbers.next().unwrap()).collect();
        assert_eq!(read, [127, 255, 0x1_0203, 0x1_0203, -1]);
        assert!(numbers.next().is_err());
    }
}
