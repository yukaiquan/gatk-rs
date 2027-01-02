//! Cutting an active region down to its variants and the padding they need.
use crate::calling::gvcf::known::Event as Given;
use crate::calling::pileup::Region;
use crate::calling::read::Op;
use crate::calling::{align, gsw, rta};

/// What is left of a region around its variants. Positions count from 0, ends are exclusive.
pub(super) struct Window {
    /// The events themselves, within the region.
    pub variants: (i64, i64),
    /// With the padding for genotyping, within the padded region.
    pub padded: (i64, i64),
}

/// How far a window reaches beyond its events: GATK's hidden options
/// `--padding-around-snps`, `--padding-around-indels` and
/// `--padding-around-strs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimPadding {
    pub snp: i64,
    pub indel: i64,
    pub str: i64,
}

impl Default for TrimPadding {
    fn default() -> Self {
        Self {
            snp: 20,
            indel: 75,
            str: 75,
        }
    }
}

/// GATK `AssemblyRegionTrimmer.trim`, with the alleles `given` beside those assembled.
/// `wref` covers the padded region.
pub(super) fn trim_span(
    region: &Region,
    wref: &[u8],
    haps: &[rta::AsmHap],
    given: &[Given],
    padding: &TrimPadding,
) -> Option<Window> {
    let (ps, pe) = (region.padded_start, region.padded_end);
    let mut evs: Vec<(i64, i64, Vec<u8>, Vec<u8>)> = Vec::new();
    for h in haps {
        for e in align::events(&h.cigar, wref, &h.seq) {
            let s = ps + e.pos as i64;
            let end = s + e.ref_allele.len() as i64 - 1;
            if s < region.end && end >= region.start {
                evs.push((s, end, e.ref_allele, e.alt_allele));
            }
        }
    }
    for x in given {
        let end = x.start + x.reference.len() as i64 - 1;
        if x.start < region.end && end >= region.start {
            evs.push((x.start, end, x.reference.clone(), x.alt.clone()));
        }
    }
    if evs.is_empty() {
        return None;
    }
    let mut min_start = evs.iter().map(|e| e.0).min().unwrap();
    let mut max_end = evs.iter().map(|e| e.1).max().unwrap();
    let vs0 = min_start.max(region.start);
    let vs1 = max_end.min(region.end - 1) + 1;
    for (s, end, r, a) in &evs {
        let mut pad = padding.snp;
        if r.len() != a.len() {
            pad = padding.indel;
            let start_index = (s - ps + 1) as usize;
            if start_index <= wref.len()
                && let Some((counts, unit)) = tandem_repeat_units(r, a, &wref[start_index..])
            {
                pad = padding.str + counts.iter().copied().max().unwrap_or(0) * unit as i64;
            }
        }
        min_start = min_start.min((s - pad).max(0));
        max_end = max_end.max(end + pad);
    }
    let tw0 = min_start.max(ps);
    let tw1 = (max_end + 1).min(pe);
    Some(Window {
        variants: (vs0, vs1),
        padded: (tw0, tw1),
    })
}

/// GATK `GATKVariantContextUtils.findRepeatedSubstring`.
fn find_repeated_substring(b: &[u8]) -> usize {
    let mut rep = 1;
    while rep <= b.len() {
        let unit = &b[..rep];
        let mut all = true;
        let mut start = rep;
        while start < b.len() {
            // Arrays.copyOfRange pads past the end with zero bytes.
            if start + rep > b.len() || b[start..start + rep] != *unit {
                all = false;
                break;
            }
            start += rep;
        }
        if all {
            return rep;
        }
        rep += 1;
    }
    rep
}

/// GATK `findNumberOfRepetitions` with leading repeats.
fn leading_repeats(unit: &[u8], test: &[u8]) -> i64 {
    if test.is_empty() || test.len() < unit.len() {
        return 0;
    }
    let mut n = 0;
    let mut start = 0;
    while start + unit.len() <= test.len() {
        if test[start..start + unit.len()] == *unit {
            n += 1;
        } else {
            return n;
        }
        start += unit.len();
    }
    n
}

/// GATK `getNumTandemRepeatUnits` for one indel event: the repeat counts
/// (reference, alternate) and the unit length, or `None`.
fn tandem_repeat_units(r: &[u8], a: &[u8], remaining: &[u8]) -> Option<(Vec<i64>, usize)> {
    if r.len() == a.len() {
        return None;
    }
    let rb = &r[1..];
    let ab = &a[1..];
    let long_b = if ab.len() > rb.len() { ab } else { rb };
    let ul = find_repeated_substring(long_b);
    let unit: Vec<u8> = (0..ul)
        .map(|i| long_b.get(i).copied().unwrap_or(0))
        .collect();
    let in_ref = leading_repeats(&unit, rb);
    let cat = |x: &[u8]| {
        let mut v = x.to_vec();
        v.extend_from_slice(remaining);
        v
    };
    let c0 = leading_repeats(&unit, &cat(rb)) - in_ref;
    let c1 = leading_repeats(&unit, &cat(ab)) - in_ref;
    if c0 == 0 || c1 == 0 {
        return None;
    }
    Some((vec![c0, c1], unit.len()))
}

/// GATK `Haplotype.trim`: bases and CIGAR covering reference offsets
/// `new_start..=new_stop` (relative to the haplotype's reference window).
pub(super) fn trim_haplotype(
    bases: &[u8],
    cigar: &align::Cigar,
    new_start: usize,
    new_stop: usize,
) -> Option<(Vec<u8>, align::Cigar)> {
    // AlignmentUtils.getBasesCoveringRefInterval
    let (mut rp, mut bp) = (0usize, 0usize);
    let (mut bs, mut be): (Option<usize>, Option<usize>) = (None, None);
    'outer: for &(op, n) in cigar {
        match op {
            Op::I => bp += n as usize,
            Op::M | Op::X | Op::Eq => {
                for _ in 0..n {
                    if rp == new_start {
                        bs = Some(bp);
                    }
                    if rp == new_stop {
                        be = Some(bp);
                        break 'outer;
                    }
                    rp += 1;
                    bp += 1;
                }
            }
            Op::D => {
                for _ in 0..n {
                    if rp == new_stop || rp == new_start {
                        return None;
                    }
                    rp += 1;
                }
            }
            _ => return None,
        }
    }
    let (bs, be) = (bs?, be?);
    let nb = bases[bs..=be].to_vec();
    if nb.is_empty() {
        return None;
    }
    let (nc, _, _) = gsw::trim_cigar_by_reference(cigar, new_start, new_stop);
    if nc.is_empty() {
        return None;
    }
    let lead_ins = !nc[0].0.consumes_ref();
    let trail_ins = !nc[nc.len() - 1].0.consumes_ref();
    let first = usize::from(lead_ins);
    let last = nc.len() - usize::from(trail_ins);
    if last <= first {
        return None;
    }
    let out = if lead_ins || trail_ins {
        let mut b = gsw::CigarBuilder::keep_end_deletions();
        for &(o, n) in &nc[first..last] {
            b.add(o, n);
        }
        b.make().0
    } else {
        nc
    };
    Some((nb, out))
}
