//! Bounded terminal soft-to-hard clipping for mapped, canonical read slices.
//! Does not rewrite SAM/BAM records or auxiliary tags. See docs/READ-CLIPPING.md.
use crate::pairhmm::MAX_SEQUENCE_LENGTH;

pub struct MappedReadSlice<'a> {
    pub start: u32,
    pub cigar: &'a str,
    pub bases: &'a [u8],
    pub base_qualities: &'a [u8],
    pub insertion_qualities: &'a [u8],
    pub deletion_qualities: &'a [u8],
}
#[derive(Debug, PartialEq, Eq)]
pub struct ClippedRead {
    pub start: u32,
    pub cigar: String,
    pub bases: Vec<u8>,
    pub base_qualities: Vec<u8>,
    pub insertion_qualities: Vec<u8>,
    pub deletion_qualities: Vec<u8>,
}
fn aligned(op: u8) -> bool {
    b"M=X".contains(&op)
}
fn parse(cigar: &str) -> Result<Vec<(u32, u8)>, &'static str> {
    if cigar.is_empty() || cigar.len() > 8192 {
        return Err("CIGAR length outside 1..8192");
    }
    let mut ops = Vec::new();
    let mut n = 0u32;
    let mut digits = 0;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            if digits == 0 && b == b'0' {
                return Err("zero/leading-zero CIGAR length");
            }
            n = n
                .checked_mul(10)
                .and_then(|n| n.checked_add(u32::from(b - b'0')))
                .ok_or("CIGAR count overflow")?;
            digits += 1;
        } else {
            if digits == 0 || n > i32::MAX as u32 || !b"MIDNSH=X".contains(&b) {
                return Err("unsupported CIGAR element");
            }
            if ops.last().is_some_and(|&(_, op)| op == b) {
                return Err("adjacent identical CIGAR operators unsupported");
            }
            ops.push((n, b));
            if ops.len() > 1024 {
                return Err("CIGAR element limit");
            }
            n = 0;
            digits = 0;
        }
    }
    if digits != 0 || ops.is_empty() {
        return Err("incomplete CIGAR");
    }
    Ok(ops)
}
/// Removes only terminal S operations (inside optional terminal H), preserving
/// already oriented bases and slicing all explicit quality arrays identically.
/// The retained core must begin/end in M/=/X and contain no adjacent gap ops.
/// Thus no reference bases are removed, and the one-based alignment start stays fixed.
pub fn hard_clip_soft_ends(read: MappedReadSlice<'_>) -> Result<ClippedRead, &'static str> {
    let len = read.bases.len();
    if len == 0 || len > MAX_SEQUENCE_LENGTH {
        return Err("read length must be 1..4096");
    }
    if read.start == 0 || read.start > i32::MAX as u32 {
        return Err("invalid mapped start");
    }
    if read.bases.iter().any(|b| !b"ACGTN".contains(b)) {
        return Err("unsupported read alphabet");
    }
    for q in [
        read.base_qualities,
        read.insertion_qualities,
        read.deletion_qualities,
    ] {
        if q.len() != len || q.contains(&255) {
            return Err("quality lengths or missing quality unsupported");
        }
    }
    let ops = parse(read.cigar)?;
    let (mut first, mut end) = (0, ops.len());
    let (mut lh, mut rh, mut left, mut right) = (0, 0, 0, 0);
    if ops[first].1 == b'H' {
        lh = ops[first].0;
        first += 1;
    }
    if end > first && ops[end - 1].1 == b'H' {
        rh = ops[end - 1].0;
        end -= 1;
    }
    if end > first && ops[first].1 == b'S' {
        left = ops[first].0;
        first += 1;
    }
    if end > first && ops[end - 1].1 == b'S' {
        right = ops[end - 1].0;
        end -= 1;
    }
    if first >= end || !aligned(ops[first].1) || !aligned(ops[end - 1].1) {
        return Err("retained core must begin/end with aligned bases");
    }
    let (mut consumed, mut reference) = (u64::from(left) + u64::from(right), 0u64);
    let mut previous_gap = false;
    for &(n, op) in &ops[first..end] {
        if !b"MIDN=X".contains(&op) {
            return Err("internal clipping unsupported");
        }
        let gap = !aligned(op);
        if previous_gap && gap {
            return Err("adjacent gap operators unsupported");
        }
        previous_gap = gap;
        if b"MI=X".contains(&op) {
            consumed += u64::from(n);
        }
        if b"MDN=X".contains(&op) {
            reference += u64::from(n);
        }
    }
    if consumed != len as u64 {
        return Err("CIGAR/read length mismatch");
    }
    if u64::from(read.start) + reference - 1 > i32::MAX as u64 {
        return Err("reference span overflow");
    }
    lh = lh
        .checked_add(left)
        .filter(|n| *n <= i32::MAX as u32)
        .ok_or("left hard clip overflow")?;
    rh = rh
        .checked_add(right)
        .filter(|n| *n <= i32::MAX as u32)
        .ok_or("right hard clip overflow")?;
    let mut cigar = String::new();
    if lh > 0 {
        cigar.push_str(&format!("{lh}H"));
    }
    for (n, op) in &ops[first..end] {
        cigar.push_str(&format!("{n}{}", char::from(*op)));
    }
    if rh > 0 {
        cigar.push_str(&format!("{rh}H"));
    }
    let slice = |v: &[u8]| v[left as usize..len - right as usize].to_vec();
    Ok(ClippedRead {
        start: read.start,
        cigar,
        bases: slice(read.bases),
        base_qualities: slice(read.base_qualities),
        insertion_qualities: slice(read.insertion_qualities),
        deletion_qualities: slice(read.deletion_qualities),
    })
}
/// Hard-clip a single-M mapped read to a one-based inclusive reference region.
/// No-overlap and non-M CIGARs are rejected; retained coordinates and all quality
/// arrays use the same intersection. BAM bases are already alignment-oriented.
pub fn hard_clip_aligned_region(
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<ClippedRead, &'static str> {
    if start == 0 || end < start || end > i32::MAX as u32 {
        return Err("invalid clipping region");
    }
    let ops = parse(read.cigar)?;
    if ops.len() != 1 || ops[0].1 != b'M' {
        return Err("partial overlap requires single-M CIGAR");
    }
    hard_clip_aligned_region_preserving_hard_clips(read, start, end)
}

/// Repeated region clipping of H?-M-H? reads. Existing terminal hard clips are
/// accumulated, while arrays contain only retained bases. The single-M API
/// keeps its historical admission policy; this API explicitly opts into chaining.
pub fn hard_clip_aligned_region_preserving_hard_clips(
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<ClippedRead, &'static str> {
    if start == 0 || end < start || end > i32::MAX as u32 {
        return Err("invalid clipping region");
    }
    let ops = parse(read.cigar)?;
    let (old_left, old_right) = match ops.as_slice() {
        [(_, b'M')] => (0, 0),
        [(l, b'H'), (_, b'M')] => (*l, 0),
        [(_, b'M'), (r, b'H')] => (0, *r),
        [(l, b'H'), (_, b'M'), (r, b'H')] => (*l, *r),
        _ => return Err("repeated clipping requires H?-M-H? CIGAR"),
    };
    let mut c = hard_clip_soft_ends(read)?;
    let read_end = c
        .start
        .checked_add(c.bases.len() as u32 - 1)
        .ok_or("alignment overflow")?;
    if read_end > i32::MAX as u32 || c.start > end || read_end < start {
        return Err("alignment outside clipping region");
    }
    let left = start.saturating_sub(c.start) as usize;
    let right = read_end.saturating_sub(end) as usize;
    let stop = c.bases.len() - right;
    let left_hard = old_left
        .checked_add(left as u32)
        .filter(|n| *n <= i32::MAX as u32)
        .ok_or("left hard clip overflow")?;
    let right_hard = old_right
        .checked_add(right as u32)
        .filter(|n| *n <= i32::MAX as u32)
        .ok_or("right hard clip overflow")?;
    c.start += left as u32;
    c.cigar = format!(
        "{}{}M{}",
        if left_hard > 0 {
            format!("{left_hard}H")
        } else {
            String::new()
        },
        stop - left,
        if right_hard > 0 {
            format!("{right_hard}H")
        } else {
            String::new()
        }
    );
    c.bases = c.bases[left..stop].to_vec();
    c.base_qualities = c.base_qualities[left..stop].to_vec();
    c.insertion_qualities = c.insertion_qualities[left..stop].to_vec();
    c.deletion_qualities = c.deletion_qualities[left..stop].to_vec();
    Ok(c)
}

/// Clip only aligned flanks around one retained internal short indel.
/// Cuts touching/removing the gap or an adjacent aligned flank are rejected.
pub fn hard_clip_internal_indel_region(
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<ClippedRead, &'static str> {
    let ops = parse(read.cigar)?;
    if ops.len() == 1 {
        return hard_clip_aligned_region(read, start, end);
    }
    if ops.len() != 3
        || ops[0].1 != b'M'
        || ops[2].1 != b'M'
        || !b"ID".contains(&ops[1].1)
        || ops[1].0 > 32
    {
        return Err("partial indel requires M-(I/D <=32)-M");
    }
    if start == 0 || end < start || end > i32::MAX as u32 {
        return Err("invalid clipping region");
    }
    let mut c = hard_clip_soft_ends(read)?;
    let span = ops[0].0 + ops[2].0 + if ops[1].1 == b'D' { ops[1].0 } else { 0 };
    let read_end = c.start.checked_add(span - 1).ok_or("alignment overflow")?;
    let left = start.saturating_sub(c.start);
    let right = read_end.saturating_sub(end);
    if left >= ops[0].0 || right >= ops[2].0 {
        return Err("clipping boundary touches or removes indel flank");
    }
    let stop = c.bases.len() - right as usize;
    c.start += left;
    c.cigar = format!(
        "{}{}M{}{}{}M{}",
        if left > 0 {
            format!("{left}H")
        } else {
            String::new()
        },
        ops[0].0 - left,
        ops[1].0,
        char::from(ops[1].1),
        ops[2].0 - right,
        if right > 0 {
            format!("{right}H")
        } else {
            String::new()
        }
    );
    c.bases = c.bases[left as usize..stop].to_vec();
    c.base_qualities = c.base_qualities[left as usize..stop].to_vec();
    c.insertion_qualities = c.insertion_qualities[left as usize..stop].to_vec();
    c.deletion_qualities = c.deletion_qualities[left as usize..stop].to_vec();
    Ok(c)
}

/// Explicit repeated clipping with one retained internal short indel and optional
/// existing terminal H. Cuts touching/removing a gap flank are still rejected.
/// The historical indel clipping API retains its original admission policy.
pub fn hard_clip_internal_indel_region_preserving_hard_clips(
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<ClippedRead, &'static str> {
    let ops = parse(read.cigar)?;
    let mut first = 0;
    let mut last = ops.len();
    let mut old_left = 0;
    let mut old_right = 0;
    if ops[first].1 == b'H' {
        old_left = ops[first].0;
        first += 1;
    }
    if last > first && ops[last - 1].1 == b'H' {
        last -= 1;
        old_right = ops[last].0;
    }
    let core = &ops[first..last];
    if matches!(core, [(_, b'M')]) {
        return hard_clip_aligned_region_preserving_hard_clips(read, start, end);
    }
    if !matches!(core,[(a,b'M'),(g,b'I'|b'D'),(b,b'M')] if *a>0 && *b>0 && *g<=32) {
        return Err("repeated indel clipping requires H?-M-(I/D<=32)-M-H?");
    }
    let cigar = core
        .iter()
        .map(|(n, op)| format!("{n}{}", char::from(*op)))
        .collect::<String>();
    let mut c = hard_clip_internal_indel_region(
        MappedReadSlice {
            cigar: &cigar,
            ..read
        },
        start,
        end,
    )?;
    let clipped = parse(&c.cigar)?;
    let mut a = 0;
    let mut z = clipped.len();
    if clipped[a].1 == b'H' {
        old_left = old_left
            .checked_add(clipped[a].0)
            .ok_or("hard clip overflow")?;
        a += 1;
    }
    if z > a && clipped[z - 1].1 == b'H' {
        z -= 1;
        old_right = old_right
            .checked_add(clipped[z].0)
            .ok_or("hard clip overflow")?;
    }
    if old_left > i32::MAX as u32 || old_right > i32::MAX as u32 {
        return Err("hard clip overflow");
    }
    c.cigar = format!(
        "{}{}{}",
        if old_left > 0 {
            format!("{old_left}H")
        } else {
            String::new()
        },
        clipped[a..z]
            .iter()
            .map(|(n, o)| format!("{n}{}", char::from(*o)))
            .collect::<String>(),
        if old_right > 0 {
            format!("{old_right}H")
        } else {
            String::new()
        }
    );
    Ok(c)
}
/// Explicit experimental clipping when a whole short gap is outside the kept
/// window. Touching the anchor/gap remains unsupported; historical APIs are unchanged.
pub fn hard_clip_disjoint_indel_region(
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<ClippedRead, &'static str> {
    if start == 0 || end < start || end > i32::MAX as u32 {
        return Err("invalid clipping region");
    }
    let ops = parse(read.cigar)?;
    let (mut a, mut z) = (0, ops.len());
    let (mut lh, mut rh) = (0u32, 0u32);
    if ops[a].1 == b'H' {
        lh = ops[a].0;
        a += 1;
    }
    if z > a && ops[z - 1].1 == b'H' {
        rh = ops[z - 1].0;
        z -= 1;
    }
    let core = &ops[a..z];
    if matches!(core, [(_, b'M')]) {
        return hard_clip_aligned_region_preserving_hard_clips(read, start, end);
    }
    let [(left, b'M'), (gap, op @ (b'I' | b'D')), (right, b'M')] = core else {
        return Err("disjoint clipping requires H?-M-(I/D)-M-H?");
    };
    if *gap > 32 {
        return Err("short gap exceeds 32");
    }
    let c = hard_clip_soft_ends(MappedReadSlice { ..read })?;
    let anchor = c.start + left - 1;
    let right_start = anchor + 1 + if *op == b'D' { *gap } else { 0 };
    let read_end = right_start + right - 1;
    let lo = start.max(c.start);
    let hi = end.min(read_end);
    if lo > hi {
        return Err("alignment outside clipping region");
    }
    if lo < anchor && hi > right_start {
        return hard_clip_internal_indel_region_preserving_hard_clips(read, start, end);
    }
    let offset = if hi < anchor {
        lo - c.start
    } else if lo > right_start {
        left + if *op == b'I' { *gap } else { 0 } + lo - right_start
    } else {
        return Err("clipping boundary touches indel anchor or gap");
    };
    let n = hi - lo + 1;
    let stop = offset + n;
    lh = lh
        .checked_add(offset)
        .filter(|v| *v <= i32::MAX as u32)
        .ok_or("hard clip overflow")?;
    rh = rh
        .checked_add(c.bases.len() as u32 - stop)
        .filter(|v| *v <= i32::MAX as u32)
        .ok_or("hard clip overflow")?;
    let cigar = format!(
        "{}{}M{}",
        if lh > 0 {
            format!("{lh}H")
        } else {
            String::new()
        },
        n,
        if rh > 0 {
            format!("{rh}H")
        } else {
            String::new()
        }
    );
    let slice = |v: &[u8]| v[offset as usize..stop as usize].to_vec();
    Ok(ClippedRead {
        start: lo,
        cigar,
        bases: slice(&c.bases),
        base_qualities: slice(&c.base_qualities),
        insertion_qualities: slice(&c.insertion_qualities),
        deletion_qualities: slice(&c.deletion_qualities),
    })
}

/// Reference span of the validated aligned/one-gap shape used by the bounded
/// repeated-clipping path; hard clips and insertions do not consume reference.
pub fn retained_indel_reference_span(cigar: &str) -> Result<u32, &'static str> {
    let ops = parse(cigar)?;
    let mut a = 0;
    let mut z = ops.len();
    if ops[a].1 == b'H' {
        a += 1;
    }
    if z > a && ops[z - 1].1 == b'H' {
        z -= 1;
    }
    if !matches!(
        &ops[a..z],
        [(_, b'M')] | [(_, b'M'), (1..=32, b'I' | b'D'), (_, b'M')]
    ) {
        return Err("unsupported retained span CIGAR");
    }
    ops[a..z]
        .iter()
        .filter(|(_, o)| *o != b'I')
        .try_fold(0u32, |sum, (n, _)| {
            sum.checked_add(*n)
                .filter(|s| *s <= i32::MAX as u32)
                .ok_or("reference span overflow")
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn synchronized_slices_and_idempotence() {
        let bases = b"ACGTACGT";
        let q = [1, 2, 3, 4, 5, 6, 7, 8];
        let a = hard_clip_soft_ends(MappedReadSlice {
            start: 10,
            cigar: "3H2S4M2S5H",
            bases,
            base_qualities: &q,
            insertion_qualities: &q,
            deletion_qualities: &q,
        })
        .unwrap();
        assert_eq!(a.cigar, "5H4M7H");
        assert_eq!(a.bases, b"GTAC");
        assert_eq!(a.base_qualities, [3, 4, 5, 6]);
        assert_eq!(a.start, 10);
        assert_eq!(q, [1, 2, 3, 4, 5, 6, 7, 8]);
        let b = hard_clip_soft_ends(MappedReadSlice {
            start: a.start,
            cigar: &a.cigar,
            bases: &a.bases,
            base_qualities: &a.base_qualities,
            insertion_qualities: &a.insertion_qualities,
            deletion_qualities: &a.deletion_qualities,
        })
        .unwrap();
        assert_eq!(a, b);
    }
    #[test]
    fn malformed_and_ambiguous_boundaries_fail() {
        for cigar in [
            "",
            "*",
            "0M",
            "08M",
            "8",
            "8Q",
            "8S",
            "2S2D6M",
            "6M2I",
            "4M1I1D3M",
            "2M2S4M",
            "4M4M",
            "2147483647H1S7M",
            "8H",
            "42949672960M",
        ] {
            assert!(
                hard_clip_soft_ends(MappedReadSlice {
                    start: 1,
                    cigar,
                    bases: b"ACGTACGT",
                    base_qualities: &[30; 8],
                    insertion_qualities: &[40; 8],
                    deletion_qualities: &[40; 8]
                })
                .is_err(),
                "{cigar}"
            );
        }
    }
    #[test]
    fn region_clipping_rejects_invalid_coordinates_and_shapes() {
        for (read_start, cigar, start, end) in [
            (10, "8M", 0, 12),
            (10, "8M", 12, 11),
            (10, "8M", 1, 9),
            (10, "8M", 18, 20),
            (i32::MAX as u32, "8M", 1, i32::MAX as u32),
            (10, "4M1I3M", 11, 15),
            (10, "8=", 11, 15),
        ] {
            assert!(
                hard_clip_aligned_region(
                    MappedReadSlice {
                        start: read_start,
                        cigar,
                        bases: b"ACGTACGT",
                        base_qualities: &[30; 8],
                        insertion_qualities: &[40; 8],
                        deletion_qualities: &[40; 8],
                    },
                    start,
                    end
                )
                .is_err()
            );
        }
    }
    #[test]
    fn internal_indel_keeps_flanks_and_rejects_boundary_cuts() {
        for (cigar, len, end, expected) in [
            ("7M2I30M", 39, 102, "6H1M2I1M29H"),
            ("7M2D30M", 37, 104, "6H1M2D1M29H"),
        ] {
            let bases = vec![b'A'; len];
            let q = vec![30; len];
            let input = || MappedReadSlice {
                start: 95,
                cigar,
                bases: &bases,
                base_qualities: &q,
                insertion_qualities: &q,
                deletion_qualities: &q,
            };
            let c = hard_clip_internal_indel_region(input(), 101, end).unwrap();
            assert_eq!(c.start, 101);
            assert_eq!(c.cigar, expected);
            assert_eq!(c.bases.len(), if cigar.contains('I') { 4 } else { 2 });
            for (left, right) in [(102, end), (101, end - 1), (0, end), (101, 100)] {
                assert!(hard_clip_internal_indel_region(input(), left, right).is_err());
            }
        }
    }
}

#[cfg(test)]
mod repeated_region_tests {
    use super::*;
    #[test]
    fn two_steps_equal_direct_clipping_and_preserve_arrays() {
        let bases = b"ACGTACGTACGT";
        let q: Vec<u8> = (20..32).collect();
        let make = || MappedReadSlice {
            start: 10,
            cigar: "3H12M5H",
            bases,
            base_qualities: &q,
            insertion_qualities: &q,
            deletion_qualities: &q,
        };
        let first = hard_clip_aligned_region_preserving_hard_clips(make(), 12, 20).unwrap();
        let second = hard_clip_aligned_region_preserving_hard_clips(
            MappedReadSlice {
                start: first.start,
                cigar: &first.cigar,
                bases: &first.bases,
                base_qualities: &first.base_qualities,
                insertion_qualities: &first.insertion_qualities,
                deletion_qualities: &first.deletion_qualities,
            },
            14,
            18,
        )
        .unwrap();
        let direct = hard_clip_aligned_region_preserving_hard_clips(make(), 14, 18).unwrap();
        assert_eq!(second, direct);
        assert_eq!(second.cigar, "7H5M8H");
        assert_eq!(second.base_qualities, [24, 25, 26, 27, 28]);
        assert!(hard_clip_aligned_region(make(), 14, 18).is_err());
    }
    #[test]
    fn reject_overflow_and_unvalidated_cigar_shapes() {
        let b = b"ACGT";
        let q = [40; 4];
        for cigar in ["2147483647H4M", "1S3M", "2M1I1M", "2M1D2M"] {
            assert!(
                hard_clip_aligned_region_preserving_hard_clips(
                    MappedReadSlice {
                        start: 10,
                        cigar,
                        bases: b,
                        base_qualities: &q,
                        insertion_qualities: &q,
                        deletion_qualities: &q
                    },
                    11,
                    12
                )
                .is_err()
            );
        }
    }
}

#[cfg(test)]
mod repeated_indel_tests {
    use super::*;
    #[test]
    fn accumulate_indel_clips_without_cutting_gap() {
        for (cigar, bases, span) in [
            ("2H8M1I8M3H", b"ACGTACGTGACGTACGT".as_slice(), 16),
            ("2H8M1D8M3H", b"ACGTACGTACGTACGT".as_slice(), 17),
        ] {
            let q = vec![40; bases.len()];
            let make = || MappedReadSlice {
                start: 100,
                cigar,
                bases,
                base_qualities: &q,
                insertion_qualities: &q,
                deletion_qualities: &q,
            };
            let a =
                hard_clip_internal_indel_region_preserving_hard_clips(make(), 102, 112).unwrap();
            let b = hard_clip_internal_indel_region_preserving_hard_clips(
                MappedReadSlice {
                    start: a.start,
                    cigar: &a.cigar,
                    bases: &a.bases,
                    base_qualities: &a.base_qualities,
                    insertion_qualities: &a.insertion_qualities,
                    deletion_qualities: &a.deletion_qualities,
                },
                104,
                111,
            )
            .unwrap();
            assert_eq!(
                b,
                hard_clip_internal_indel_region_preserving_hard_clips(make(), 104, 111).unwrap()
            );
            assert_eq!(retained_indel_reference_span(cigar).unwrap(), span);
            assert_eq!(retained_indel_reference_span(&b.cigar).unwrap(), 8);
            for bounds in [(108, 112), (102, 107)] {
                assert!(
                    hard_clip_internal_indel_region_preserving_hard_clips(
                        make(),
                        bounds.0,
                        bounds.1
                    )
                    .is_err()
                );
            }
            assert!(hard_clip_internal_indel_region(make(), 102, 112).is_err());
        }
    }
}

#[test]
fn disjoint_gap_clipping_matches_original_cigar_and_keeps_quality_offsets() {
    for (op, n, left, expected) in [('I', 24, 115, "17H5M2H"), ('D', 22, 117, "15H5M2H")] {
        let cigar = format!("10M2{op}12M");
        let bases = vec![b'A'; n];
        let q: Vec<u8> = (0..n as u8).collect();
        let read = || MappedReadSlice {
            start: 100,
            cigar: &cigar,
            bases: &bases,
            base_qualities: &q,
            insertion_qualities: &q,
            deletion_qualities: &q,
        };
        let c = hard_clip_disjoint_indel_region(read(), left, left + 4).unwrap();
        assert_eq!(c.cigar, expected);
        assert_eq!(c.base_qualities, q[n - 7..n - 2]);
        assert_eq!(c.insertion_qualities, c.base_qualities);
        assert_eq!(c.deletion_qualities, c.base_qualities);
        let twice = hard_clip_disjoint_indel_region(
            MappedReadSlice {
                start: c.start,
                cigar: &c.cigar,
                bases: &c.bases,
                base_qualities: &c.base_qualities,
                insertion_qualities: &c.insertion_qualities,
                deletion_qualities: &c.deletion_qualities,
            },
            left + 1,
            left + 3,
        )
        .unwrap();
        assert_eq!(twice.base_qualities, q[n - 6..n - 3]);
        assert_eq!(twice.start, left + 1);
        assert!(hard_clip_disjoint_indel_region(read(), 109, 115).is_err());
        assert!(hard_clip_disjoint_indel_region(read(), 1, 99).is_err());
        assert!(
            hard_clip_disjoint_indel_region(
                MappedReadSlice {
                    base_qualities: &[],
                    ..read()
                },
                left,
                left + 4
            )
            .is_err()
        );
    }
}
