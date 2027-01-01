//! Aligned read representation used by the caller, GATK's read
//! clipping, its default HaplotypeCaller read filters and its reservoir for
//! positions where many reads start.

use super::bytes::Bytes;
use super::few::Few;
use super::jmath::JavaRandom;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Op {
    #[default]
    M,
    I,
    D,
    N,
    S,
    H,
    P,
    Eq,
    X,
}

impl Op {
    pub fn consumes_ref(self) -> bool {
        matches!(self, Op::M | Op::D | Op::N | Op::Eq | Op::X)
    }
    pub fn consumes_read(self) -> bool {
        matches!(self, Op::M | Op::I | Op::S | Op::Eq | Op::X)
    }
    pub fn is_match(self) -> bool {
        matches!(self, Op::M | Op::Eq | Op::X)
    }
    pub fn char(self) -> char {
        match self {
            Op::M => 'M',
            Op::I => 'I',
            Op::D => 'D',
            Op::N => 'N',
            Op::S => 'S',
            Op::H => 'H',
            Op::P => 'P',
            Op::Eq => '=',
            Op::X => 'X',
        }
    }
}

pub mod flag {
    pub const PAIRED: u16 = 0x1;
    pub const PROPER: u16 = 0x2;
    pub const UNMAPPED: u16 = 0x4;
    pub const MATE_UNMAPPED: u16 = 0x8;
    pub const REVERSE: u16 = 0x10;
    pub const MATE_REVERSE: u16 = 0x20;
    pub const FIRST: u16 = 0x40;
    pub const SECOND: u16 = 0x80;
    pub const SECONDARY: u16 = 0x100;
    pub const QC_FAIL: u16 = 0x200;
    pub const DUPLICATE: u16 = 0x400;
    pub const SUPPLEMENTARY: u16 = 0x800;
}

#[derive(Clone, Debug, Default)]
pub struct Read {
    pub name: Bytes,
    pub flags: u16,
    pub tid: usize,
    /// 0-based reference position of the first reference-consuming base.
    pub start: i64,
    pub mapq: u8,
    pub cigar: Few<(Op, u32), 4>,
    pub seq: Bytes,
    pub qual: Bytes,
    pub mate_tid: Option<usize>,
    pub mate_start: i64,
    pub tlen: i64,
    /// Bases hard clipped from the start/end of the original read so far
    /// (GATK keeps these as H operators; read-position annotations count them).
    pub hard_left: u32,
    pub hard_right: u32,
    /// Base insertion and deletion qualities (tags BI and BD), which old
    /// base recalibration tools wrote and GATK still uses.
    pub indel_qual: Option<Box<IndelQual>>,
    /// A hash of all tags, to know a record that stands in the input twice.
    pub tags: u64,
}

#[derive(Clone, Debug)]
pub struct IndelQual {
    pub insertion: Vec<u8>,
    pub deletion: Vec<u8>,
}

/// GATK's gap opening quality of a base without a value of its own.
pub const DEFAULT_INDEL_QUAL: u8 = 45;

/// The default read filters that need no more than the flags and the mapping
/// quality of a read.
pub fn passes_flags(flags: u16, mapq: u8, min_mapq: u8) -> bool {
    const OUT: u16 = flag::UNMAPPED | flag::SECONDARY | flag::DUPLICATE | flag::QC_FAIL;
    flags & OUT == 0 && mapq != 255 && mapq >= min_mapq
}

impl Read {
    pub fn is_reverse(&self) -> bool {
        self.flags & flag::REVERSE != 0
    }
    /// GATK `mateIsUnmapped`: flagged so, or without a mate position.
    pub fn mate_unmapped(&self) -> bool {
        self.flags & flag::MATE_UNMAPPED != 0 || self.mate_start < 0
    }
    /// The read's mate is mapped to another contig (GATK keeps such reads
    /// for assembly but not for genotyping).
    pub fn mate_elsewhere(&self) -> bool {
        self.flags & flag::PAIRED != 0 && !self.mate_unmapped() && self.mate_tid != Some(self.tid)
    }
    pub fn ref_len(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|(o, _)| o.consumes_ref())
            .map(|(_, l)| *l as i64)
            .sum()
    }
    /// Exclusive 0-based end.
    pub fn end(&self) -> i64 {
        self.start + self.ref_len()
    }
    pub fn leading_soft_clip(&self) -> usize {
        let mut n = 0;
        for &(o, l) in &self.cigar {
            match o {
                Op::H => continue,
                Op::S => n += l as usize,
                _ => break,
            }
        }
        n
    }
    pub fn trailing_soft_clip(&self) -> usize {
        let mut n = 0;
        for &(o, l) in self.cigar.iter().rev() {
            match o {
                Op::H => continue,
                Op::S => n += l as usize,
                _ => break,
            }
        }
        n
    }

    /// GATK HaplotypeCaller default read filters.
    pub fn passes_default_filters(&self, min_mapq: u8) -> bool {
        if !passes_flags(self.flags, self.mapq, min_mapq) {
            return false;
        }
        if self.cigar.is_empty()
            || self.ref_len() == 0
            || self.cigar.iter().any(|(o, _)| *o == Op::N)
        {
            return false;
        }
        if self.seq.is_empty() || self.seq.len() != self.qual.len() {
            return false;
        }
        let read_len: usize = self
            .cigar
            .iter()
            .filter(|(o, _)| o.consumes_read())
            .map(|(_, l)| *l as usize)
            .sum();
        if read_len != self.seq.len() {
            return false;
        }
        good_cigar(&self.cigar)
    }

    /// GATK `ReadClipper.revertSoftClippedBases`: soft clips become aligned
    /// bases; what would lie before the contig's first base is hard clipped.
    /// Returns false if nothing remains.
    pub fn revert_soft_clips(&mut self) -> bool {
        let lead = self.leading_soft_clip();
        let trail = self.trailing_soft_clip();
        if lead == 0 && trail == 0 {
            return true;
        }
        let mut ops: Vec<(Op, u32)> = Vec::new();
        for &(o, l) in &self.cigar {
            if o == Op::H {
                continue;
            }
            let o = if o == Op::S { Op::M } else { o };
            match ops.last_mut() {
                Some((p, pl)) if *p == o => *pl += l,
                _ => ops.push((o, l)),
            }
        }
        self.cigar = ops.into();
        let start = self.start - lead as i64;
        if start < 0 {
            self.start = 0;
            if !self.hard_clip(0, (-start) as usize - 1) {
                return false;
            }
            self.start = 0;
        } else {
            self.start = start;
        }
        true
    }

    /// GATK `ReadClipper.hardClipSoftClippedBases`: the right clip first.
    pub fn hard_clip_soft_clips(&mut self) -> bool {
        let lead = self.leading_soft_clip();
        let trail = self.trailing_soft_clip();
        let n = self.seq.len();
        (trail == 0 || self.hard_clip(n - trail, n - 1))
            && (lead == 0 || self.hard_clip(0, lead - 1))
    }

    /// GATK `ReadUtils.hasWellDefinedFragmentSize`.
    pub fn well_defined_fragment(&self) -> bool {
        if self.tlen == 0
            || self.flags & flag::PAIRED == 0
            || self.flags & flag::UNMAPPED != 0
            || self.mate_unmapped()
            || self.is_reverse() == (self.flags & flag::MATE_REVERSE != 0)
        {
            return false;
        }
        if self.is_reverse() {
            self.end() > self.mate_start + 1
        } else {
            // The fragment length is signed: a forward read to the right of
            // its mate has no well-defined fragment.
            self.start <= self.mate_start + self.tlen
        }
    }

    /// GATK `ReadUtils.getAdaptorBoundary`: the first position past the
    /// other end of the fragment, judged from the read as it is now.
    pub fn adaptor_boundary(&self) -> Option<i64> {
        self.well_defined_fragment().then(|| {
            if self.is_reverse() {
                self.mate_start - 1
            } else {
                self.start + self.tlen.abs()
            }
        })
    }

    /// The reference positions [lo, hi) whose bases GATK's pileups show:
    /// `LocusIteratorByState` leaves out bases inside the adaptor
    /// (`ReadUtils.isBaseInsideAdaptor`; the fragment length is signed there,
    /// so for a forward read only fragments up to 100 bases count).
    pub fn pileup_span(&self) -> (i64, i64) {
        const DEFAULT_ADAPTOR_SIZE: i64 = 100;
        let (lo, hi) = (self.start, self.end());
        match self.adaptor_boundary() {
            Some(b) if self.tlen <= DEFAULT_ADAPTOR_SIZE => {
                if self.is_reverse() {
                    (lo.max(b + 1), hi)
                } else {
                    (lo, hi.min(b))
                }
            }
            _ => (lo, hi),
        }
    }

    /// GATK `ReadClipper.hardClipAdaptorSequence`.
    pub fn clip_adaptor(&mut self) -> bool {
        let Some(boundary) = self.adaptor_boundary() else {
            return true;
        };
        if boundary < self.start || boundary >= self.end() {
            return true;
        }
        if self.is_reverse() {
            self.clip_left_tail(boundary)
        } else {
            self.clip_right_tail(boundary)
        }
    }

    /// GATK `ReadClipper.hardClipToRegion` to the reference interval
    /// [lo, hi) (0-based, half-open). Returns false if nothing remains.
    pub fn clip_to(&mut self, lo: i64, hi: i64) -> bool {
        if self.seq.is_empty() {
            return false;
        }
        let a0 = self.start;
        let a1 = self.end() - 1;
        if !(a0 < hi && a1 >= lo) {
            return false;
        }
        if a0 < lo && a1 > hi - 1 {
            let (left, right) = (lo - 1, hi);
            if left == right {
                return false;
            }
            if !self.clip_right_tail(right) {
                return false;
            }
            if left > self.end() - 1 {
                return false;
            }
            self.clip_left_tail(left)
        } else if a0 < lo {
            self.clip_left_tail(lo - 1)
        } else if a1 > hi - 1 {
            self.clip_right_tail(hi)
        } else {
            true
        }
    }

    /// GATK `ReadUtils.getReadIndexForReferenceCoordinate` (from the soft
    /// start; soft clips consume reference positions).
    pub fn index_for_ref(&self, coord: i64) -> Option<(usize, Op)> {
        let mut rf = self.start - self.leading_soft_clip() as i64;
        if coord < rf {
            return None;
        }
        let mut rd = 0usize;
        for &(o, l) in &self.cigar {
            let (frd, frf) = (rd, rf);
            if o.consumes_read() {
                rd += l as usize;
            }
            if o.consumes_ref() || o == Op::S {
                rf += i64::from(l);
            }
            if frf <= coord && coord < rf {
                return Some((
                    frd + if o.consumes_read() {
                        (coord - frf) as usize
                    } else {
                        0
                    },
                    o,
                ));
            }
        }
        None
    }

    /// Hard clip from reference coordinate `coord` (0-based) to the read end.
    fn clip_right_tail(&mut self, coord: i64) -> bool {
        let Some((start, _)) = self.index_for_ref(coord) else {
            return true;
        };
        let stop = self.seq.len() - 1;
        self.hard_clip(start, stop)
    }

    /// Hard clip from the read start through reference coordinate `coord`.
    fn clip_left_tail(&mut self, coord: i64) -> bool {
        let Some((idx, op)) = self.index_for_ref(coord) else {
            return true;
        };
        let stop = idx as i64 - if op.consumes_read() { 0 } else { 1 };
        if stop < 0 {
            return true;
        }
        self.hard_clip(0, stop as usize)
    }

    /// GATK `ClippingOp.applyHardClipBases` on read indices [start, stop].
    fn hard_clip(&mut self, start: usize, stop: usize) -> bool {
        let len = self.seq.len();
        let stop = stop.min(len - 1);
        if start > stop {
            return true;
        }
        let new_len = len - (stop - start + 1);
        if new_len == 0 {
            self.seq.clear();
            self.qual.clear();
            return false;
        }
        let clip_left = start == 0;
        let (cigar, lead_h, trail_h) = clip_cigar(&self.cigar, start, stop + 1, clip_left);
        if clip_left {
            self.start += alignment_start_shift(&self.cigar, stop + 1);
            self.hard_left += (stop + 1) as u32;
            self.seq.skip(stop + 1);
            self.qual.skip(stop + 1);
            if let Some(q) = &mut self.indel_qual {
                q.insertion.drain(..=stop);
                q.deletion.drain(..=stop);
            }
        } else {
            self.hard_right += (stop - start + 1) as u32;
            self.seq.truncate(start);
            self.qual.truncate(start);
            if let Some(q) = &mut self.indel_qual {
                q.insertion.truncate(start);
                q.deletion.truncate(start);
            }
        }
        let _ = (lead_h, trail_h);
        self.cigar = cigar.into();
        !self.seq.is_empty() && !self.cigar.is_empty()
    }
    /// GATK `ReadClipper.hardClipLowQualEnds`: bases of quality `min_q` or
    /// less at both read ends, the right end first.
    pub fn clip_low_qual_ends(&mut self, min_q: u8) -> bool {
        let n = self.seq.len();
        let Some(last) = self.qual.iter().rposition(|&q| q > min_q) else {
            return false;
        };
        let first = self.qual.iter().position(|&q| q > min_q).unwrap();
        (last + 1 == n || self.hard_clip(last + 1, n - 1))
            && (first == 0 || self.hard_clip(0, first - 1))
    }
}

fn good_cigar(c: &[(Op, u32)]) -> bool {
    // GATK GoodCigarReadFilter: no adjacent indels, does not start/end with deletion,
    // no zero-length elements, at most one leading/trailing clip run.
    if c.iter().any(|(_, l)| *l == 0) {
        return false;
    }
    let core: Vec<&(Op, u32)> = c
        .iter()
        .filter(|(o, _)| !matches!(o, Op::H | Op::S))
        .collect();
    if core.is_empty() {
        return false;
    }
    if matches!(core.first().unwrap().0, Op::D | Op::N)
        || matches!(core.last().unwrap().0, Op::D | Op::N)
    {
        return false;
    }
    for w in core.windows(2) {
        let a = w[0].0;
        let b = w[1].0;
        if matches!(a, Op::I | Op::D) && matches!(b, Op::I | Op::D) {
            return false;
        }
    }
    true
}

/// GATK `ReservoirDownsampler`: which of `n` reads that start at one position
/// stay, as indices in the order GATK keeps them. Every read past the first
/// `max` draws a slot, and takes it over when it is one of the `max`.
pub fn reservoir(rng: &mut JavaRandom, n: u32, max: u32) -> Vec<u32> {
    let mut slots: Vec<u32> = (0..n.min(max)).collect();
    for seen in max + 1..=n {
        let slot = rng.next_int(seen);
        if slot < max {
            slots[slot as usize] = seen - 1;
        }
    }
    slots
}

/// GATK `CigarUtils.clipCigar` with a hard-clipping operator on a cigar
/// without hard clips, followed by `CigarBuilder` clean-up (deletions next
/// to the clip are dropped). Returns the cigar without its hard clips.
fn clip_cigar(
    cigar: &[(Op, u32)],
    start: usize,
    stop: usize,
    clip_left: bool,
) -> (Vec<(Op, u32)>, u32, u32) {
    // Elements as GATK would emit them, with H for the clipped part.
    let mut out: Vec<(Op, u32)> = Vec::new();
    let mut es = 0usize;
    for &(op, l) in cigar {
        if op == Op::H {
            continue;
        }
        let l = l as usize;
        let ee = es + if op.consumes_read() { l } else { 0 };
        if ee <= start || es >= stop {
            if op.consumes_read() || (es != start && es != stop) {
                out.push((op, l as u32));
            }
        } else {
            let unclipped = if clip_left {
                ee as i64 - stop as i64
            } else {
                start as i64 - es as i64
            };
            let clipped = l as i64 - unclipped;
            if unclipped <= 0 {
                if op.consumes_read() {
                    out.push((Op::H, l as u32));
                }
            } else if clip_left {
                out.push((Op::H, clipped as u32));
                out.push((op, unclipped as u32));
            } else {
                out.push((op, unclipped as u32));
                out.push((Op::H, clipped as u32));
            }
        }
        es = ee;
    }
    // CigarBuilder: merge runs; drop deletions right after a leading clip
    // (or after a leading insertion) and right before a trailing clip.
    let mut b: Vec<(Op, u32)> = Vec::new();
    for (op, l) in out {
        if l == 0 {
            continue;
        }
        let last = b.last().map(|x| x.0);
        if op == Op::D {
            let lead_ins =
                last == Some(Op::I) && (b.len() == 1 || matches!(b[b.len() - 2].0, Op::H | Op::S));
            if last.is_none() || matches!(last, Some(Op::H | Op::S)) || lead_ins {
                continue;
            }
        }
        if Some(op) == last {
            b.last_mut().unwrap().1 += l;
            continue;
        }
        if matches!(op, Op::H | Op::S)
            && let Some(lo) = last
        {
            if !lo.consumes_read() && !matches!(lo, Op::H | Op::S) {
                b.pop();
                if b.last().map(|x| x.0) == Some(op) {
                    b.last_mut().unwrap().1 += l;
                } else {
                    b.push((op, l));
                }
                continue;
            }
            let n = b.len();
            if n >= 2 && b[n - 2].0 == Op::D && b[n - 1].0 == Op::I {
                b.remove(n - 2);
                b.push((op, l));
                continue;
            }
        }
        if op == Op::D && last == Some(Op::I) {
            let n = b.len();
            if n > 1 && b[n - 2].0 == Op::D {
                b[n - 2].1 += l;
            } else {
                b.insert(n - 1, (op, l));
            }
            continue;
        }
        b.push((op, l));
    }
    let lead: u32 = b.iter().take_while(|x| x.0 == Op::H).map(|x| x.1).sum();
    let trail: u32 = b
        .iter()
        .rev()
        .take_while(|x| x.0 == Op::H)
        .map(|x| x.1)
        .sum();
    let cig: Vec<(Op, u32)> = b.into_iter().filter(|x| x.0 != Op::H).collect();
    (cig, lead, trail)
}

/// GATK `CigarUtils.alignmentStartShift`.
fn alignment_start_shift(cigar: &[(Op, u32)], clipped: usize) -> i64 {
    let mut shift = 0i64;
    let mut es = 0usize;
    for &(op, l) in cigar {
        if op == Op::H {
            continue;
        }
        let ee = es + if op.consumes_read() { l as usize } else { 0 };
        if ee <= clipped {
            if op.consumes_ref() {
                shift += i64::from(l);
            }
        } else if es < clipped {
            if op.consumes_ref() {
                shift += (clipped - es) as i64;
            }
            break;
        }
        es = ee;
    }
    shift
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A read of `cigar` at `start` with base quality 30 and a mate on the
    /// same contig.
    fn read(start: i64, cigar: &[(Op, u32)], flags: u16, mate_start: i64, tlen: i64) -> Read {
        let n: u32 = cigar
            .iter()
            .filter(|x| x.0.consumes_read())
            .map(|x| x.1)
            .sum();
        Read {
            flags: flags | flag::PAIRED,
            start,
            mapq: 60,
            cigar: cigar.into(),
            seq: vec![b'A'; n as usize].into(),
            qual: vec![30; n as usize].into(),
            mate_tid: Some(0),
            mate_start,
            tlen,
            ..Read::default()
        }
    }

    const FORWARD: u16 = flag::MATE_REVERSE;
    const REVERSE: u16 = flag::REVERSE;

    #[test]
    fn fragment_size_needs_a_pair_that_faces_inwards() {
        let c = [(Op::M, 100)];
        assert!(read(1000, &c, FORWARD, 1100, 200).well_defined_fragment());
        assert!(read(1100, &c, REVERSE, 1000, -200).well_defined_fragment());
        // Same strand, no mate position, no fragment length.
        assert!(!read(1000, &c, 0, 1100, 200).well_defined_fragment());
        assert!(!read(1000, &c, FORWARD, -1, 200).well_defined_fragment());
        assert!(!read(1000, &c, FORWARD, 1100, 0).well_defined_fragment());
        // The fragment length counts with its sign: a forward read right of
        // its mate by more than that has none.
        assert!(!read(1000, &c, FORWARD, 1030, -130).well_defined_fragment());
        assert!(read(1000, &c, FORWARD, 1130, -130).well_defined_fragment());
        // A reverse read that ends before its mate starts.
        assert!(!read(1000, &c, REVERSE, 1100, 200).well_defined_fragment());
    }

    #[test]
    fn bases_past_the_fragment_end_are_clipped() {
        let c = [(Op::M, 100)];
        let mut f = read(1000, &c, FORWARD, 1000, 80);
        assert_eq!(f.adaptor_boundary(), Some(1080));
        assert!(f.clip_adaptor());
        assert_eq!((f.start, f.end(), f.seq.len()), (1000, 1080, 80));
        let mut r = read(980, &c, REVERSE, 1000, -80);
        assert_eq!(r.adaptor_boundary(), Some(999));
        assert!(r.clip_adaptor());
        assert_eq!((r.start, r.end(), r.seq.len()), (1000, 1080, 80));
        // A fragment longer than the read has nothing to clip.
        let mut long = read(1000, &c, FORWARD, 1100, 200);
        assert!(long.clip_adaptor());
        assert_eq!(long.seq.len(), 100);
    }

    #[test]
    fn pileups_leave_out_the_adaptor_of_short_fragments() {
        let c = [(Op::M, 150)];
        assert_eq!(
            read(1000, &c, FORWARD, 1000, 100).pileup_span(),
            (1000, 1100)
        );
        // GATK looks at forward reads only up to fragments of 100 bases ...
        assert_eq!(
            read(1000, &c, FORWARD, 1000, 120).pileup_span(),
            (1000, 1150)
        );
        // ... but at reverse reads, whose length is negative, always.
        assert_eq!(
            read(970, &c, REVERSE, 1000, -120).pileup_span(),
            (1000, 1120)
        );
    }

    #[test]
    fn soft_clips_become_aligned_bases_up_to_the_contig_start() {
        let c = [(Op::S, 10), (Op::M, 80), (Op::S, 10)];
        let mut r = read(1000, &c, FORWARD, 1000, 90);
        assert!(r.revert_soft_clips());
        assert_eq!((r.start, r.end()), (990, 1090));
        assert_eq!(r.cigar[..], [(Op::M, 100)]);
        let mut r = read(4, &c, FORWARD, 4, 90);
        assert!(r.revert_soft_clips());
        assert_eq!((r.start, r.end(), r.seq.len()), (0, 94, 94));
        let mut r = read(1000, &c, FORWARD, 1000, 90);
        assert!(r.hard_clip_soft_clips());
        assert_eq!((r.start, r.end(), r.seq.len()), (1000, 1080, 80));
    }

    #[test]
    fn low_quality_ends_go_and_low_quality_middles_stay() {
        let mut r = read(1000, &[(Op::M, 20)], FORWARD, 1000, 20);
        for i in [0, 1, 10, 19] {
            r.qual.to_mut()[i] = 2;
        }
        assert!(r.clip_low_qual_ends(9));
        assert_eq!((r.start, r.end(), r.seq.len()), (1002, 1019, 17));
        r.qual.to_mut().fill(2);
        assert!(!r.clip_low_qual_ends(9));
    }

    #[test]
    fn mates_on_another_contig() {
        let mut r = read(1000, &[(Op::M, 20)], FORWARD, 1000, 0);
        assert!(!r.mate_elsewhere());
        r.mate_tid = Some(3);
        assert!(r.mate_elsewhere());
        r.flags |= flag::MATE_UNMAPPED;
        assert!(!r.mate_elsewhere());
    }

    #[test]
    fn default_filters_drop_spliced_reads_and_reads_without_qualities() {
        let plain = read(1000, &[(Op::M, 20)], FORWARD, 1000, 20);
        assert!(plain.passes_default_filters(20));
        let spliced = read(
            1000,
            &[(Op::M, 10), (Op::N, 50), (Op::M, 10)],
            FORWARD,
            1000,
            70,
        );
        assert!(!spliced.passes_default_filters(20));
        let bare = Read {
            qual: Bytes::default(),
            ..plain
        };
        assert!(!bare.passes_default_filters(20));
    }

    #[test]
    fn reservoir_draws_as_java_does() {
        // The same steps with `java.util.Random` (Java 21).
        let mut want: Vec<u32> = (0..50).collect();
        for (slot, read) in [
            (36, 50),
            (25, 51),
            (46, 52),
            (41, 53),
            (45, 54),
            (23, 55),
            (24, 57),
            (32, 58),
            (2, 59),
        ] {
            want[slot] = read;
        }
        let mut rng = JavaRandom::new(super::super::jmath::GATK_SEED);
        assert_eq!(reservoir(&mut rng, 60, 50), want);
        assert_eq!(reservoir(&mut rng, 3, 50), [0, 1, 2]);
    }
}
