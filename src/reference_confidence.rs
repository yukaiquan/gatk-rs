//! Bounded diploid reference confidence for prepared, exact-reference single-M reads.
//! Semantics: GATK 4.7.0.0 ReferenceConfidenceModel and HomRefBlock (Apache-2.0).
//! No BAM preparation, variant NON_REF model, priors, or gVCF emission is implied.
#[derive(Debug, Clone)]
pub struct ReferenceRead {
    /// Zero-based offset into the supplied reference context.
    pub start: usize,
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub position: usize,
    pub dp: u32,
    pub informative_depth: u32,
    pub pl: [u32; 3],
    /// Uncapped; VCF serialization and band selection cap at 99.
    pub gq: u32,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Block {
    pub start: usize,
    pub end: usize,
    pub dp: u32,
    pub min_dp: u32,
    pub pl: [u32; 3],
    pub gq: u32,
}
fn log_sum(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    let d = (a - b).abs();
    hi + if d < 8.0 {
        (1.0 + 10f64.powf(-(d * 10000.0).round() * 0.0001)).log10()
    } else {
        0.0
    }
}
// With exact matching ACGT reads and positive qualities, baseline mismatch cost
// is zero. A shifted suffix is plausible exactly when it contains no mismatch.
// Compute all suffix answers once per shift, retaining the upstream ten-base tail.
fn informative(reference: &[u8], r: &ReferenceRead) -> Vec<bool> {
    let n = r.bases.len();
    let mut result: Vec<_> = (0..n).map(|i| n - i > 10).collect();
    for shift in 1..=10 {
        let dn = reference.len().saturating_sub(r.start + shift).min(n);
        let ins = n.saturating_sub(shift);
        let (mut del_mismatch, mut ins_mismatch) = (false, false);
        for i in (0..n).rev() {
            if i < dn {
                del_mismatch |= r.bases[i] != reference[r.start + i + shift];
            }
            if i < ins {
                ins_mismatch |= r.bases[i + shift] != reference[r.start + i];
            }
            result[i] &= del_mismatch && ins_mismatch;
        }
    }
    result
}
/// Inclusive 1-based request coordinates. Entire read sequences must match the
/// supplied context; callers must already have filtered/realigned unpaired reads.
/// Bounds: ACGT context <=4096, <=200 reads, BQ20..60. Variants are rejected.
pub fn reference_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
) -> Result<Vec<Site>, &'static str> {
    if reference.is_empty()
        || reference.len() > 4096
        || reference.iter().any(|b| !b"ACGT".contains(b))
        || start == 0
        || start > end
        || end > reference.len()
        || reads.len() > 200
    {
        return Err("reference/request/read-count bounds");
    }
    for r in reads {
        let stop = r.start.checked_add(r.bases.len()).ok_or("read overflow")?;
        if r.bases.is_empty()
            || stop > reference.len()
            || r.bases.len() != r.qualities.len()
            || r.qualities.iter().any(|q| !(20..=60).contains(q))
            || r.bases != reference[r.start..stop]
        {
            return Err("only prepared exact-reference reads with BQ20..60 supported");
        }
    }
    let masks: Vec<_> = reads.iter().map(|r| informative(reference, r)).collect();
    calculate_sites(reference, reads, &masks, start, end, &[])
}
fn calculate_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    masks: &[Vec<bool>],
    start: usize,
    end: usize,
    skip: &[usize],
) -> Result<Vec<Site>, &'static str> {
    let mut result = Vec::new();
    for position in start..=end {
        if skip.contains(&position) {
            continue;
        }
        let mut qs = Vec::new();
        let mut ni = 0;
        for (r, mask) in reads.iter().zip(masks) {
            if position > r.start && position - 1 < r.start + r.bases.len() {
                let offset = position - 1 - r.start;
                qs.push(r.qualities[offset]);
                ni += u32::from(mask[offset]);
            }
        }
        let bases = vec![reference[position - 1]; qs.len()];
        let snp =
            crate::activity_evidence::snp_likelihoods(reference[position - 1], &bases, &qs, 2, 6)?
                .log10_likelihoods;
        let n = f64::from(ni.min(40));
        let correct = (1.0 - 10f64.powf(-4.5)).log10();
        let indel = [
            n * correct,
            n * (log_sum(correct, -4.5) - 2f64.log10()),
            n * (-4.5),
        ];
        // Both vectors have hom-ref as a best genotype; a tie selects SNP GLs.
        let gap = |g: &[f64]| g[0] - g[1].max(g[2]);
        let gl = if gap(&indel) < gap(&snp) {
            &indel[..]
        } else {
            &snp
        };
        let pl = std::array::from_fn(|i| (-10.0 * (gl[i] - gl[0])).round() as u32);
        result.push(Site {
            position,
            dp: qs.len() as u32,
            informative_depth: ni.min(40),
            pl,
            gq: pl[1].min(pl[2]),
        });
    }
    Ok(result)
}
fn band(gq: u32) -> u32 {
    match gq.min(99) {
        0..=59 => gq,
        60..=69 => 60,
        70..=79 => 70,
        80..=89 => 80,
        90..=98 => 90,
        _ => 99,
    }
}
/// Default GATK GQ bands, per-component minimum PL, rounded median DP and MIN_DP.
/// A coordinate gap starts a new block. No contig crossing or variant mixing.
pub fn reference_blocks(sites: &[Site]) -> Result<Vec<Block>, &'static str> {
    if sites.len() > 4096
        || sites.windows(2).any(|w| w[0].position >= w[1].position)
        || sites
            .iter()
            .any(|s| s.position == 0 || s.dp > 200 || s.pl[0] != 0 || s.gq != s.pl[1].min(s.pl[2]))
    {
        return Err("invalid reference site sequence");
    }
    let mut blocks = Vec::new();
    let mut i = 0;
    while i < sites.len() {
        let mut end = i + 1;
        while end < sites.len()
            && sites[end].position == sites[end - 1].position + 1
            && band(sites[end].gq) == band(sites[i].gq)
        {
            end += 1;
        }
        let segment = &sites[i..end];
        let mut depths: Vec<_> = segment.iter().map(|s| s.dp).collect();
        depths.sort_unstable();
        let pl = std::array::from_fn(|k| segment.iter().map(|s| s.pl[k]).min().unwrap());
        let n = depths.len();
        let dp = (depths[(n - 1) / 2] + depths[n / 2]).div_ceil(2);
        blocks.push(Block {
            start: sites[i].position,
            end: sites[end - 1].position,
            dp,
            min_dp: depths[0],
            pl,
            gq: pl[1].min(pl[2]).min(99),
        });
        i = end;
    }
    Ok(blocks)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rejects_nonreference_and_bad_shape() {
        let mut r = ReferenceRead {
            start: 0,
            bases: b"ACGT".to_vec(),
            qualities: vec![40; 4],
        };
        r.bases[1] = b'T';
        assert!(reference_sites(b"ACGT", &[r.clone()], 1, 4).is_err());
        r.bases = b"ACGT".to_vec();
        r.qualities.pop();
        assert!(reference_sites(b"ACGT", &[r], 1, 4).is_err());
    }
    #[test]
    fn rejects_resource_and_quality_boundaries() {
        let reference = vec![b'A'; 30];
        let read = ReferenceRead {
            start: 0,
            bases: reference.clone(),
            qualities: vec![40; 30],
        };
        assert!(reference_sites(&reference, &vec![read.clone(); 201], 1, 30).is_err());
        let mut overflow = read.clone();
        overflow.start = usize::MAX;
        assert!(reference_sites(&reference, &[overflow], 1, 30).is_err());
        for quality in [19, 61] {
            let mut bad = read.clone();
            bad.qualities[0] = quality;
            assert!(reference_sites(&reference, &[bad], 1, 30).is_err());
        }
        assert!(reference_sites(&vec![b'A'; 4097], &[], 1, 30).is_err());
    }
    #[test]
    fn no_evidence_and_repeats_do_not_invent_confidence() {
        let refs = vec![b'A'; 30];
        let r = ReferenceRead {
            start: 0,
            bases: refs.clone(),
            qualities: vec![40; 30],
        };
        let sites = reference_sites(&refs, &[r], 1, 30).unwrap();
        assert!(sites.iter().all(|s| s.dp == 1 && s.pl == [0; 3]));
        let empty = reference_sites(&refs, &[], 1, 30).unwrap();
        assert!(empty.iter().all(|s| s.dp == 0 && s.pl == [0; 3]));
    }
    #[test]
    fn block_minimums_median_rounding_and_gap() {
        let sites = vec![
            Site {
                position: 1,
                dp: 8,
                informative_depth: 8,
                pl: [0, 72, 90],
                gq: 72,
            },
            Site {
                position: 2,
                dp: 9,
                informative_depth: 9,
                pl: [0, 75, 85],
                gq: 75,
            },
            Site {
                position: 4,
                dp: 0,
                informative_depth: 0,
                pl: [0; 3],
                gq: 0,
            },
        ];
        let b = reference_blocks(&sites).unwrap();
        assert_eq!(
            b[0],
            Block {
                start: 1,
                end: 2,
                dp: 9,
                min_dp: 8,
                pl: [0, 72, 85],
                gq: 72
            }
        );
        assert_eq!(b.len(), 2);
        let mut bad = sites;
        bad[1].position = 1;
        assert!(reference_blocks(&bad).is_err());
    }
}

/// Reference positions flanking one already independently discovered SNP.
/// This does not infer the SNP or emit its genotype. All other mismatches reject.
pub fn snp_flanking_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    position: usize,
    alt: u8,
) -> Result<Vec<Site>, &'static str> {
    snps_flanking_sites(reference, reads, start, end, &[(position, alt)])
}
/// Joint reference-confidence pass around one/two independently discovered SNPs.
pub fn snps_flanking_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    events: &[(usize, u8)],
) -> Result<Vec<Site>, &'static str> {
    snps_flanking_profile(reference, reads, start, end, events, false)
}
/// Development-only prepared overlap evidence: zero qualities allowed at excluded SNPs only.
pub fn overlap_snps_flanking_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    events: &[(usize, u8)],
) -> Result<Vec<Site>, &'static str> {
    snps_flanking_profile(reference, reads, start, end, events, true)
}
fn snps_flanking_profile(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    events: &[(usize, u8)],
    overlap: bool,
) -> Result<Vec<Site>, &'static str> {
    if reference.is_empty()
        || reference.len() > 4096
        || reference.iter().any(|b| !b"ACGT".contains(b))
        || start == 0
        || start > end
        || end > reference.len()
        || events.is_empty()
        || events.len() > 2
        || events.iter().any(|&(position, alt)| {
            position < start
                || position > end
                || !b"ACGT".contains(&alt)
                || alt == reference[position - 1]
        })
        || events.windows(2).any(|w| w[0].0 >= w[1].0)
        || reads.len() > 200
    {
        return Err("SNP reference/request bounds");
    }
    let mut masks = Vec::new();
    for r in reads {
        let stop = r.start.checked_add(r.bases.len()).ok_or("read overflow")?;
        if r.bases.is_empty()
            || stop > reference.len()
            || r.bases.len() != r.qualities.len()
            || r.qualities.iter().enumerate().any(|(i, q)| {
                !(20..=60).contains(q)
                    && !(overlap && *q == 0 && events.iter().any(|(p, _)| *p == r.start + i + 1))
            })
            || r.bases.iter().enumerate().any(|(i, &b)| {
                b != reference[r.start + i]
                    && !events
                        .iter()
                        .any(|&(position, alt)| r.start + i + 1 == position && b == alt)
            })
        {
            return Err("unsupported mismatch outside discovered SNP");
        }
        let n = r.bases.len();
        let mut baseline = vec![0u32; n];
        let mut cost = 0;
        for i in (0..n).rev() {
            if r.bases[i] != reference[r.start + i] {
                cost += u32::from(r.qualities[i]);
            }
            baseline[i] = cost;
        }
        let mut informative: Vec<_> = (0..n).map(|i| n - i > 10).collect();
        for shift in 1..=10 {
            let dn = reference.len().saturating_sub(r.start + shift).min(n);
            let ins = n.saturating_sub(shift);
            let (mut dc, mut ic) = (0u32, 0u32);
            for i in (0..n).rev() {
                if i < dn && r.bases[i] != reference[r.start + i + shift] {
                    dc += u32::from(r.qualities[i]);
                }
                if i < ins && r.bases[i + shift] != reference[r.start + i] {
                    ic += u32::from(r.qualities[i + shift]);
                }
                informative[i] &= dc > baseline[i] && ic > baseline[i];
            }
        }
        masks.push(informative);
    }
    calculate_sites(
        reference,
        reads,
        &masks,
        start,
        end,
        &events.iter().map(|e| e.0).collect::<Vec<_>>(),
    )
}

#[cfg(test)]
mod snp_tests {
    use super::*;
    #[test]
    fn reference_special_case_and_variant_gap() {
        let reference = b"ACGTCAGGATCCTAGCTAGGACTACGATCGTAGCATGCATGCTAGCTAGGATCACGATCGTAGCTAGC";
        let reads = vec![ReferenceRead {
            start: 0,
            bases: reference.to_vec(),
            qualities: vec![40; reference.len()],
        }];
        let expected = reference_sites(reference, &reads, 1, reference.len()).unwrap();
        for position in 1..=reference.len() {
            let alt = if reference[position - 1] == b'A' {
                b'C'
            } else {
                b'A'
            };
            let actual =
                snp_flanking_sites(reference, &reads, 1, reference.len(), position, alt).unwrap();
            assert_eq!(
                actual,
                expected
                    .iter()
                    .filter(|s| s.position != position)
                    .cloned()
                    .collect::<Vec<_>>()
            );
            assert!(
                reference_blocks(&actual)
                    .unwrap()
                    .iter()
                    .all(|b| b.end < position || b.start > position)
            );
        }
        let mut bad = reads;
        bad[0].bases[3] = b'A';
        assert!(snp_flanking_sites(reference, &bad, 1, reference.len(), 10, b'A').is_err());
        assert!(snp_flanking_sites(reference, &bad, 0, reference.len(), 10, b'A').is_err());
        assert!(
            snp_flanking_sites(
                reference,
                &bad,
                1,
                reference.len(),
                reference.len() + 1,
                b'A'
            )
            .is_err()
        );
    }
}

/// Prepared reference-aligned one-base deletion evidence. The gap has no base
/// quality; it is excluded with the called REF span, never counted as an M base.
/// GATK 4.7.0.0 ReferenceConfidenceModel/AlignmentUtils, Apache-2.0.
pub fn deletion_flanking_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    anchor: usize,
) -> Result<Vec<Site>, &'static str> {
    deletion_flanking_sites_with_length(reference, reads, start, end, anchor, 1)
}
/// Bounded contiguous deletion span. Legacy one-base callers keep their contract.
pub(crate) fn deletion_flanking_sites_with_length(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    anchor: usize,
    deleted: usize,
) -> Result<Vec<Site>, &'static str> {
    let deletion_end = anchor.checked_add(deleted).ok_or("deletion end overflow")?;
    if !(1..=2).contains(&deleted) || deletion_end > end {
        return Err("bounded deletion length required");
    }
    if reference.is_empty()
        || reference.len() > 4096
        || reference.iter().any(|b| !b"ACGT".contains(b))
        || start == 0
        || start > end
        || end > reference.len()
        || anchor < start
        || anchor >= end
        || reads.len() > 128
    {
        return Err("deletion reference/request bounds");
    }
    let mut masks = Vec::new();
    for r in reads {
        let stop = r.start.checked_add(r.bases.len()).ok_or("read overflow")?;
        if r.bases.len() <= 10 || stop > reference.len() || r.qualities.len() != r.bases.len() {
            return Err("deletion read shape");
        }
        let mut gaps = 0;
        for (i, (&base, &q)) in r.bases.iter().zip(&r.qualities).enumerate() {
            if base == b'-' {
                if !(anchor..deletion_end).contains(&(r.start + i)) || q != 0 {
                    return Err("unexpected deletion gap");
                }
                gaps += 1;
            } else if base != reference[r.start + i] || !(20..=40).contains(&q) {
                return Err("unsupported flank mismatch/quality");
            }
        }
        if gaps != 0 && gaps != deleted {
            return Err("multiple gaps unsupported");
        }
        let n = r.bases.len();
        // In this exact-aligned contract baseline mismatch cost is zero. Ignore
        // alignment gaps when scoring hypothetical shifted suffixes, not their
        // reference span. Keep upstream's query-length secondary tail boundary.
        let secondary = n
            .checked_sub(gaps + 10)
            .ok_or("insufficient ungapped read span")?;
        let last = n - 10;
        let flip_end = if last <= secondary {
            last
        } else {
            secondary + 1
        };
        let mut mask: Vec<_> = (0..n).map(|i| i < flip_end).collect();
        for shift in 1..=10 {
            let dn = (reference.len() - r.start).saturating_sub(shift).min(n);
            let ins = n - shift;
            let (mut dc, mut ic) = (false, false);
            for i in (0..n).rev() {
                if i < dn && r.bases[i] != b'-' {
                    dc |= r.bases[i] != reference[r.start + i + shift];
                }
                if i < ins && r.bases[i + shift] != b'-' {
                    ic |= r.bases[i + shift] != reference[r.start + i];
                }
                if r.bases[i] != b'-' {
                    mask[i] &= dc && ic;
                }
            }
        }
        masks.push(mask);
    }
    calculate_sites(
        reference,
        reads,
        &masks,
        start,
        end,
        &(anchor..=deletion_end).collect::<Vec<_>>(),
    )
}

#[cfg(test)]
mod deletion_tests {
    use super::*;
    #[test]
    fn two_base_gap_excludes_full_span_and_rejects_partial_or_wider() {
        let reference = b"ACGTCAGGATCCTAGCTAGGACTACGATCGTAGCATGCATGCTAGCTAGGATCACGATCGTAGCTAGC";
        let mut r = ReferenceRead {
            start: 0,
            bases: reference.to_vec(),
            qualities: vec![40; reference.len()],
        };
        for i in 20..22 {
            r.bases[i] = b'-';
            r.qualities[i] = 0;
        }
        let sites = deletion_flanking_sites_with_length(
            reference,
            std::slice::from_ref(&r),
            1,
            reference.len(),
            20,
            2,
        )
        .unwrap();
        assert!(
            sites
                .iter()
                .all(|s| !(20..=22).contains(&s.position) && s.dp == 1)
        );
        assert!(
            reference_blocks(&sites)
                .unwrap()
                .iter()
                .all(|b| b.end < 20 || b.start > 22)
        );
        assert!(
            deletion_flanking_sites(reference, std::slice::from_ref(&r), 1, reference.len(), 20)
                .is_err()
        );
        assert!(
            deletion_flanking_sites_with_length(
                reference,
                std::slice::from_ref(&r),
                1,
                reference.len(),
                20,
                3
            )
            .is_err()
        );
        let mut short = ReferenceRead {
            start: 0,
            bases: reference[..11].to_vec(),
            qualities: vec![40; 11],
        };
        for i in 3..5 {
            short.bases[i] = b'-';
            short.qualities[i] = 0;
        }
        assert_eq!(
            deletion_flanking_sites_with_length(reference, &[short], 1, reference.len(), 3, 2),
            Err("insufficient ungapped read span")
        );
        r.bases[21] = reference[21];
        r.qualities[21] = 40;
        assert!(
            deletion_flanking_sites_with_length(reference, &[r], 1, reference.len(), 20, 2)
                .is_err()
        );
    }
    #[test]
    fn exact_reference_and_gap_span_are_distinct() {
        let reference = b"ACGTCAGGATCCTAGCTAGGACTACGATCGTAGCATGCATGCTAGCTAGGATCACGATCGTAGCTAGC";
        let r = ReferenceRead {
            start: 0,
            bases: reference.to_vec(),
            qualities: vec![39; reference.len()],
        };
        let actual =
            deletion_flanking_sites(reference, std::slice::from_ref(&r), 1, reference.len(), 20)
                .unwrap();
        let expected: Vec<_> =
            reference_sites(reference, std::slice::from_ref(&r), 1, reference.len())
                .unwrap()
                .into_iter()
                .filter(|s| s.position != 20 && s.position != 21)
                .collect();
        assert_eq!(actual, expected);
        let mut gap = r.clone();
        gap.bases[20] = b'-';
        gap.qualities[20] = 0;
        let sites = deletion_flanking_sites(
            reference,
            std::slice::from_ref(&gap),
            1,
            reference.len(),
            20,
        )
        .unwrap();
        assert!(
            sites
                .iter()
                .all(|s| s.dp == 1 && s.position != 20 && s.position != 21)
        );
        assert!(
            reference_blocks(&sites)
                .unwrap()
                .iter()
                .all(|b| b.end < 20 || b.start > 21)
        );
        gap.bases[22] = b'-';
        gap.qualities[22] = 0;
        assert!(deletion_flanking_sites(reference, &[gap], 1, reference.len(), 20).is_err());
        let mut overflow = r;
        overflow.start = usize::MAX;
        assert!(deletion_flanking_sites(reference, &[overflow], 1, reference.len(), 20).is_err());
    }
}

#[cfg(test)]
mod overlap_reference_tests {
    use super::*;
    #[test]
    fn zero_quality_is_limited_to_excluded_discovered_event() {
        let reference = b"ACGTACGTTAGCTAGCATCGATCGATGCTAGCTAGCATCGATCG";
        let mut r = ReferenceRead {
            start: 0,
            bases: reference.to_vec(),
            qualities: vec![30; reference.len()],
        };
        r.bases[10] = b'A';
        r.qualities[10] = 0;
        assert!(
            snps_flanking_sites(reference, &[r.clone()], 1, reference.len(), &[(11, b'A')])
                .is_err()
        );
        let sites =
            overlap_snps_flanking_sites(reference, &[r.clone()], 1, reference.len(), &[(11, b'A')])
                .unwrap();
        assert!(!sites.iter().any(|s| s.position == 11));
        r.qualities[9] = 0;
        assert!(
            overlap_snps_flanking_sites(reference, &[r], 1, reference.len(), &[(11, b'A')])
                .is_err()
        );
    }
}
