//! Independent numerical USE_PLS_TO_ASSIGN subset for nominal alleles, ploidy 4/6.
//! No AF posterior, symbolic NON_REF assignment, file parser or CLI admission.
use crate::poly_number_g;
#[derive(Debug, PartialEq, Eq)]
pub struct Projection {
    pub gt: Vec<Option<usize>>,
    pub pl: Option<Vec<u32>>,
    pub ad: Option<Vec<u32>>,
    pub gq: Option<u32>,
}
pub struct Evidence<'a> {
    pub original_gt: &'a [Option<usize>],
    pub pl: Option<&'a [u32]>,
    pub ad: Option<&'a [u32]>,
    pub gq: Option<u32>,
}
/// Retained indices refer only to ordinary nominal alleles; unique REF-first subset.
/// Invalid PL length is explicitly rejected, unlike upstream's silent fallback.
pub fn subset(
    source_alleles: usize,
    keep: &[usize],
    evidence: Evidence<'_>,
) -> Result<Projection, &'static str> {
    let ploidy = evidence.original_gt.len();
    if !matches!(ploidy, 4 | 6)
        || !(1..=8).contains(&source_alleles)
        || keep.is_empty()
        || keep.len() > source_alleles
        || keep[0] != 0
        || keep
            .iter()
            .enumerate()
            .any(|(i, x)| *x >= source_alleles || keep[..i].contains(x))
    {
        return Err("bounded ordinary-allele subset contract");
    }
    if evidence
        .original_gt
        .iter()
        .flatten()
        .any(|&a| a >= source_alleles)
        || evidence.gq.is_some_and(|g| g > 10_000)
        || evidence.pl.is_some_and(|v| v.iter().any(|&x| x > 10_000))
        || evidence
            .ad
            .is_some_and(|v| v.len() != source_alleles || v.iter().any(|&x| x > 1_000_000))
    {
        return Err("invalid or unbounded evidence");
    }
    let mut pl = poly_number_g::project(ploidy, evidence.pl, source_alleles, keep)?;
    let ad = evidence.ad.map(|v| keep.iter().map(|&i| v[i]).collect());
    let (gt, gq) = if let Some(values) = pl.as_mut() {
        let min = *values.iter().min().ok_or("empty projected likelihoods")?;
        for v in values.iter_mut() {
            *v -= min;
        }
        let best = values
            .iter()
            .position(|&v| v == 0)
            .ok_or("missing best likelihood")?;
        if values.len() == 1 {
            (vec![Some(0); ploidy], evidence.gq)
        } else {
            let quality = *values
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != best)
                .map(|(_, v)| v)
                .min()
                .ok_or("missing second likelihood")?;
            // Preserve upstream PL->log10 conversion before scaling. At GQ=1,
            // integer subtraction first changes the strict no-call boundary.
            let log10_gq = (min + quality) as f64 / -10.0 - min as f64 / -10.0;
            let gt = if best == 0 && log10_gq > -0.1 {
                vec![None; ploidy]
            } else {
                poly_number_g::genotype(ploidy, keep.len(), best)?
                    .into_iter()
                    .map(Some)
                    .collect()
            };
            (gt, Some(quality))
        }
    } else {
        (
            evidence
                .original_gt
                .iter()
                .map(|a| a.map(|i| keep.iter().position(|&k| k == i).unwrap_or(0)))
                .collect(),
            evidence.gq,
        )
    };
    Ok(Projection { gt, pl, ad, gq })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_not_flat_and_no_gq_cap() {
        let gt = [Some(0), Some(1), None, Some(2)];
        let a = subset(
            3,
            &[0, 2],
            Evidence {
                original_gt: &gt,
                pl: None,
                ad: None,
                gq: Some(42),
            },
        )
        .unwrap();
        assert_eq!(a.gt, [Some(0), Some(0), None, Some(1)]);
        assert_eq!(a.pl, None);
        assert_eq!(a.gq, Some(42));
        let flat = [0; 15];
        let a = subset(
            3,
            &[0, 1],
            Evidence {
                original_gt: &gt,
                pl: Some(&flat),
                ad: None,
                gq: None,
            },
        )
        .unwrap();
        assert_eq!(a.gt, [None; 4]);
        assert_eq!(a.gq, Some(0));
        let mut v = [150; 15];
        v[1] = 5;
        let a = subset(
            3,
            &[0, 1],
            Evidence {
                original_gt: &gt,
                pl: Some(&v),
                ad: Some(&[11, 7, 3]),
                gq: None,
            },
        )
        .unwrap();
        assert_eq!(a.gq, Some(145));
        assert_eq!(a.ad, Some(vec![11, 7]));
    }
    #[test]
    fn original_log_space_boundary() {
        let gt = [Some(0); 4];
        for (offset, nocall) in [(0, false), (2, true), (17, false)] {
            let mut pl = [offset + 1; 15];
            pl[0] = offset;
            let r = subset(
                3,
                &[0, 1],
                Evidence {
                    original_gt: &gt,
                    pl: Some(&pl),
                    ad: None,
                    gq: None,
                },
            )
            .unwrap();
            assert_eq!(r.gq, Some(1));
            assert_eq!(r.gt.iter().all(Option::is_none), nocall);
        }
    }
    #[test]
    fn malformed_rejected() {
        let gt = [Some(0); 6];
        for keep in [&[1, 0][..], &[0, 1, 1], &[]] {
            assert!(
                subset(
                    3,
                    keep,
                    Evidence {
                        original_gt: &gt,
                        pl: None,
                        ad: None,
                        gq: None
                    }
                )
                .is_err()
            );
        }
        assert!(
            subset(
                3,
                &[0, 1],
                Evidence {
                    original_gt: &gt,
                    pl: Some(&[0; 6]),
                    ad: None,
                    gq: None
                }
            )
            .is_err()
        );
        assert!(
            subset(
                3,
                &[0, 1],
                Evidence {
                    original_gt: &gt,
                    pl: None,
                    ad: Some(&[1, 2]),
                    gq: None
                }
            )
            .is_err()
        );
    }
}
