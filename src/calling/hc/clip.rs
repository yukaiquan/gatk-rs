//! Reads as the calling step takes them: clipped, and with overlapping mates corrected.
use super::HcConfig;
use crate::calling::bytes::Bytes;
use crate::calling::caller;
use crate::calling::pileup::Region;
use crate::calling::read::{Op, Read, flag};
use std::collections::HashMap;
use std::sync::Arc;

/// A read clipped as GATK's `finalizeRegion` does before it cuts reads to
/// the region, with the alignment span it was read with: a region takes the
/// reads whose original alignment overlaps its padded span, so bases that
/// come back from a soft clip do not bring a read into a region.
pub(super) struct Finalized {
    start: i64,
    end: i64,
    read: Read,
}

/// GATK `finalizeRegion` without the region clip, in GATK's order: soft
/// clips (reverted when the fragment is well defined, else removed),
/// low-quality ends, then adaptor sequence.
pub(super) fn finalize(reads: &[Arc<Read>], cfg: &HcConfig) -> Vec<Finalized> {
    let mut out = Vec::with_capacity(reads.len());
    for r in reads {
        let mut r = Read::clone(r);
        let (start, end) = (r.start, r.end());
        let ok = if cfg.use_soft_clips && r.well_defined_fragment() {
            r.revert_soft_clips()
        } else {
            r.hard_clip_soft_clips()
        };
        let tail = cfg.min_tail_qual;
        if ok
            && (tail < 0 || r.clip_low_qual_ends(tail as u8))
            && r.ref_len() > 0
            && r.clip_adaptor()
            && !r.seq.is_empty()
        {
            out.push(Finalized {
                start,
                end,
                read: r,
            });
        }
    }
    out
}

/// The most reference bases that a read spans.
pub(super) fn longest(reads: &[Finalized]) -> i64 {
    reads.iter().map(|x| x.end - x.start).max().unwrap_or(0)
}

/// The reads of a region; `longest` is the most reference bases a read spans.
pub(super) fn region_reads(
    (reads, longest): (&[Finalized], i64),
    r: &Region,
    cfg: &HcConfig,
) -> Vec<Read> {
    let mut v = Vec::new();
    // Reads are in order of their original start, and none is longer than `longest`.
    let from = reads.partition_point(|x| x.start + longest <= r.padded_start);
    let near = reads[from..].iter().take_while(|x| x.start < r.padded_end);
    for x in near.filter(|x| x.end > r.padded_start) {
        let mut c = x.read.clone();
        if c.clip_to(r.padded_start, r.padded_end) && !c.seq.is_empty() && c.ref_len() > 0 {
            v.push(c);
        }
    }
    // GATK corrects overlapping mates after clipping them to the region.
    v.sort_by(caller::read_coordinate_cmp);
    if cfg.correct_overlaps {
        correct_overlaps(&mut v);
    }
    v
}

/// GATK `filterNonPassingReads`: drop reads shorter than 10 bases without
/// soft clips, below `--mapping-quality-threshold-for-genotyping` (20), or
/// whose mate maps to another contig.
pub(super) fn passing(reads: Vec<Read>, mapq: u8) -> Vec<Read> {
    reads
        .into_iter()
        .filter(|c| {
            c.seq.len() - c.leading_soft_clip() - c.trailing_soft_clip() >= 10
                && c.mapq >= mapq
                && !c.mate_elsewhere()
        })
        .collect()
}

/// GATK `cleanOverlappingReadPairs`: `FragmentCollection.create` pairs
/// reads by name in coordinate order (a read whose mate starts past its end
/// is a singleton), then `FragmentUtils.adjustQualsOfOverlappingPairedFragments`
/// with half the PCR SNV quality (20): agreeing overlap bases are capped at
/// 20, disagreeing bases are set to 0 in both mates.
fn correct_overlaps(reads: &mut [Read]) {
    let mut open: HashMap<Bytes, usize> = HashMap::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        if r.flags & flag::PAIRED == 0 || r.mate_unmapped() || r.mate_start >= r.end() {
            continue;
        }
        match open.remove(&r.name[..]) {
            Some(j) => pairs.push((j, i)),
            None => {
                open.insert(r.name.clone(), i);
            }
        }
    }
    for (a, b) in pairs {
        let soft = |r: &Read| r.start - r.leading_soft_clip() as i64;
        let (f, s) = if soft(&reads[a]) < soft(&reads[b]) {
            (a, b)
        } else {
            (b, a)
        };
        if reads[f].end() <= reads[s].start || reads[f].tid != reads[s].tid {
            continue;
        }
        let Some((fi, op)) = index_for_ref(&reads[f], reads[s].start) else {
            continue;
        };
        if op == Op::S {
            continue;
        }
        let fe = index_for_ref(&reads[f], reads[f].end() - 1).map_or(0, |x| x.0);
        let se = index_for_ref(&reads[s], reads[s].end() - 1).map_or(0, |x| x.0);
        let si = index_for_ref(&reads[s], reads[s].start).map_or(0, |x| x.0);
        let n = (fe as i64 - fi as i64).min(se as i64 - si as i64) + 1;
        let n = n.max(0) as usize;
        let [first, second] = reads.get_disjoint_mut([f, s]).unwrap();
        let (fs, ss) = (&first.seq[fi..], &second.seq[si..]);
        let quals = (first.qual.to_mut()[fi..].iter_mut()).zip(&mut second.qual.to_mut()[si..]);
        for ((x, y), (a, b)) in fs.iter().zip(ss).zip(quals).take(n) {
            if x == y {
                *a = (*a).min(20);
                *b = (*b).min(20);
            } else {
                (*a, *b) = (0, 0);
            }
        }
    }
}

/// GATK `ReadUtils.getReadIndexForReferenceCoordinate` (from the soft start;
/// soft clips consume reference positions).
fn index_for_ref(r: &Read, coord: i64) -> Option<(usize, Op)> {
    let mut rf = r.start - r.leading_soft_clip() as i64;
    if coord < rf {
        return None;
    }
    let mut rd = 0usize;
    for &(o, l) in &r.cigar {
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
