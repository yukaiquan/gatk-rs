//! Bounded 4/6-ploid reference confidence with the original four-ploid wrappers.
use crate::reference_confidence::{self, ReferenceRead};
#[derive(Debug, PartialEq)]
pub struct Site {
    pub position: usize,
    pub dp: u32,
    pub pl: Vec<u32>,
    pub gq: u32,
}
#[derive(Debug, PartialEq)]
pub struct Block {
    pub start: usize,
    pub end: usize,
    pub dp: u32,
    pub min_dp: u32,
    pub pl: Vec<u32>,
    pub gq: u32,
}
/// Reuse validated SNP-flank informativeness/coverage, never its diploid PL.
pub fn sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    events: &[(usize, u8)],
) -> Result<Vec<Site>, &'static str> {
    sites_for_ploidy(reference, reads, start, end, events, 4)
}
pub fn sites_for_ploidy(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    events: &[(usize, u8)],
    ploidy: usize,
) -> Result<Vec<Site>, &'static str> {
    if !matches!(ploidy, 4 | 6) {
        return Err("development ploidy must be 4 or 6");
    }
    let observed = reference_confidence::snps_flanking_sites(reference, reads, start, end, events)?;
    calculate_sites(reference, reads, observed, ploidy)
}
/// Exact-reference-only sites: no fabricated SNP event or flank mask.
pub fn reference_sites_for_ploidy(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    ploidy: usize,
) -> Result<Vec<Site>, &'static str> {
    if !matches!(ploidy, 4 | 6) {
        return Err("development ploidy must be 4 or 6");
    }
    let observed = reference_confidence::reference_sites(reference, reads, start, end)?;
    calculate_sites(reference, reads, observed, ploidy)
}
/// Restricted deletion flanks: preserve the D reference span and informative masks.
pub(crate) fn six_ploid_deletion_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    start: usize,
    end: usize,
    anchor: usize,
    deleted: usize,
) -> Result<Vec<Site>, &'static str> {
    let observed = reference_confidence::deletion_flanking_sites_with_length(
        reference, reads, start, end, anchor, deleted,
    )?;
    calculate_sites(reference, reads, observed, 6)
}
fn calculate_sites(
    reference: &[u8],
    reads: &[ReferenceRead],
    observed: Vec<reference_confidence::Site>,
    ploidy: usize,
) -> Result<Vec<Site>, &'static str> {
    let mut result = Vec::with_capacity(observed.len());
    for s in observed {
        let qs: Vec<_> = reads
            .iter()
            .filter(|r| s.position > r.start && s.position - 1 < r.start + r.bases.len())
            .map(|r| r.qualities[s.position - 1 - r.start])
            .collect();
        let bases = vec![reference[s.position - 1]; qs.len()];
        let snp = crate::activity_evidence::snp_likelihoods(
            reference[s.position - 1],
            &bases,
            &qs,
            ploidy,
            6,
        )?
        .log10_likelihoods;
        let n = f64::from(s.informative_depth);
        let correct = (1.0 - 10f64.powf(-4.5)).log10();
        let indel: Vec<_> = (0..=ploidy)
            .map(|alt| {
                if alt == 0 {
                    n * correct
                } else if alt == ploidy {
                    n * (-4.5)
                } else {
                    n * (crate::diploid_genotyping::approximate_sum(
                        correct + ((ploidy - alt) as f64).log10(),
                        -4.5 + (alt as f64).log10(),
                    ) - (ploidy as f64).log10())
                }
            })
            .collect();
        let gap = |g: &[f64]| g[0] - g[1..].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let gl = if gap(&indel) < gap(&snp) {
            &indel
        } else {
            &snp
        };
        let pl: Vec<_> = gl
            .iter()
            .map(|v| (-10.0 * (v - gl[0])).round() as u32)
            .collect();
        let gq = *pl[1..].iter().min().unwrap();
        result.push(Site {
            position: s.position,
            dp: s.dp,
            pl,
            gq,
        });
    }
    Ok(result)
}
fn band(g: u32) -> u32 {
    match g.min(99) {
        0..=59 => g,
        60..=69 => 60,
        70..=79 => 70,
        80..=89 => 80,
        90..=98 => 90,
        _ => 99,
    }
}
pub fn blocks(sites: &[Site]) -> Result<Vec<Block>, &'static str> {
    if sites.len() > 4096
        || sites.windows(2).any(|w| w[0].position >= w[1].position)
        || sites.iter().any(|s| {
            s.position == 0
                || !matches!(s.pl.len(), 5 | 7)
                || s.pl.len() != sites[0].pl.len()
                || s.dp > 200
                || s.pl[0] != 0
                || s.gq != *s.pl[1..].iter().min().unwrap()
        })
    {
        return Err("invalid bounded polyploid site sequence");
    }
    let mut out = Vec::new();
    let mut i = 0;
    while i < sites.len() {
        let mut j = i + 1;
        while j < sites.len()
            && sites[j].position == sites[j - 1].position + 1
            && band(sites[j].gq) == band(sites[i].gq)
        {
            j += 1;
        }
        let segment = &sites[i..j];
        let mut depth: Vec<_> = segment.iter().map(|s| s.dp).collect();
        depth.sort_unstable();
        let n = depth.len();
        let pl: Vec<_> = (0..sites[i].pl.len())
            .map(|k| segment.iter().map(|s| s.pl[k]).min().unwrap())
            .collect();
        out.push(Block {
            start: sites[i].position,
            end: sites[j - 1].position,
            dp: (depth[(n - 1) / 2] + depth[n / 2]).div_ceil(2),
            min_dp: depth[0],
            gq: (*pl[1..].iter().min().unwrap()).min(99),
            pl,
        });
        i = j;
    }
    Ok(out)
}
pub fn from_bam(
    config: &crate::bounded_caller::Config,
) -> Result<String, Box<dyn std::error::Error>> {
    from_bam_for_ploidy(config, 4)
}
pub fn from_bam_for_ploidy(
    config: &crate::bounded_caller::Config,
    ploidy: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    if !matches!(ploidy, 4 | 6) {
        return Err("development ploidy must be 4 or 6".into());
    }
    let (_, events) = crate::bounded_caller::call_with_q20_q40_evidence(config)?;
    if events.len() != 1 || events[0].reference.len() != 1 || events[0].alternate.len() != 1 {
        return Err("one discovered SNP required".into());
    }
    let interval = config.intervals.as_ref().ok_or("interval")?;
    let (_, range) = interval.split_once(':').ok_or("interval")?;
    let (a, z) = range.split_once('-').ok_or("interval")?;
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let bases = reference.fetch(0, 1, reference.entries[0].length)?;
    let mut bam = crate::bam::Bam::new(std::fs::File::open(&config.bam)?)?;
    let mut reads = Vec::new();
    while let Some(r) = bam.next_record()? {
        if r.flags & !16 != 0
            || r.reference != 0
            || r.position < 0
            || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || reads.len() >= 128
        {
            return Err("unpaired single-M evidence required".into());
        }
        reads.push(ReferenceRead {
            start: r.position as usize,
            bases: r.bases,
            qualities: r.qualities,
        });
    }
    let sites = sites_for_ploidy(
        &bases,
        &reads,
        a.parse()?,
        z.parse()?,
        &[(events[0].position as usize, events[0].alternate[0])],
        ploidy,
    )?;
    let mut out = String::new();
    for b in blocks(&sites)? {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            b.start,
            b.end,
            b.dp,
            b.gq,
            b.min_dp,
            b.pl.iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    Ok(out)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn six_ploid_zero_and_width_validation() {
        let s = sites_for_ploidy(b"ACGTACGT", &[], 1, 8, &[(4, b'A')], 6).unwrap();
        assert!(s.iter().all(|s| s.pl == vec![0; 7]));
        assert_eq!(blocks(&s).unwrap().len(), 2);
        assert!(
            blocks(&[Site {
                position: 1,
                dp: 0,
                pl: vec![],
                gq: 0
            }])
            .is_err()
        );
        assert!(
            blocks(&[
                Site {
                    position: 1,
                    dp: 0,
                    pl: vec![0; 5],
                    gq: 0
                },
                Site {
                    position: 2,
                    dp: 0,
                    pl: vec![0; 7],
                    gq: 0
                }
            ])
            .is_err()
        );
        assert!(sites_for_ploidy(b"ACGTACGT", &[], 1, 8, &[(4, b'A')], 8).is_err());
    }
    #[test]
    fn zero_depth_and_gap() {
        let s = sites(b"ACGTACGT", &[], 1, 8, &[(4, b'A')]).unwrap();
        assert!(s.iter().all(|s| s.pl == [0; 5] && s.dp == 0));
        let b = blocks(&s).unwrap();
        assert_eq!((b[0].start, b[0].end, b[1].start, b[1].end), (1, 3, 5, 8));
        assert!(
            blocks(&[Site {
                position: 0,
                dp: 0,
                pl: vec![0; 5],
                gq: 0
            }])
            .is_err()
        );
    }
}

#[cfg(test)]
mod reference_only_tests {
    use super::*;
    #[test]
    fn empty_evidence_has_six_ploid_width_without_a_fake_event() {
        let r = b"ACGTACGT";
        let sites = reference_sites_for_ploidy(r, &[], 1, 8, 6).unwrap();
        assert_eq!(sites.len(), 8);
        assert!(
            sites
                .iter()
                .all(|s| s.dp == 0 && s.gq == 0 && s.pl == vec![0; 7])
        );
        let b = blocks(&sites).unwrap();
        assert_eq!((b[0].start, b[0].end), (1, 8));
        assert!(sites_for_ploidy(r, &[], 1, 8, &[], 6).is_err());
        assert!(reference_sites_for_ploidy(r, &[], 1, 8, 8).is_err());
    }
}

#[cfg(test)]
mod deletion_tests {
    use super::*;
    #[test]
    fn six_ploid_gap_keeps_reference_span_and_excludes_called_bases() {
        let reference = b"ACGTCAGGATCCTAGCTAGGACTACGATCGTAGCATGCATGCTAGCTAGGATCACGATCGTAGCTAGC";
        let anchor = 20;
        let mut gapped = reference.to_vec();
        gapped[anchor] = b'-';
        let mut q = vec![40; reference.len()];
        q[anchor] = 0;
        let reads = vec![
            ReferenceRead {
                start: 0,
                bases: gapped,
                qualities: q,
            },
            ReferenceRead {
                start: 0,
                bases: reference.to_vec(),
                qualities: vec![40; reference.len()],
            },
        ];
        let sites =
            six_ploid_deletion_sites(reference, &reads, 1, reference.len(), anchor, 1).unwrap();
        assert_eq!(sites.len(), reference.len() - 2);
        assert!(sites.iter().all(|s| s.position != anchor
            && s.position != anchor + 1
            && s.dp == 2
            && s.pl.len() == 7));
        let blocks = blocks(&sites).unwrap();
        assert!(
            blocks
                .iter()
                .all(|b| b.end < anchor || b.start > anchor + 1)
        );
        let empty =
            six_ploid_deletion_sites(reference, &[], 1, reference.len(), anchor, 1).unwrap();
        assert!(
            empty
                .iter()
                .all(|s| s.dp == 0 && s.gq == 0 && s.pl == vec![0; 7])
        );
    }
}
