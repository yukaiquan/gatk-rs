//! Isolated four-allele AF posterior model derived from GATK 4.7.0.0 (Apache-2.0).
//! Two-sample interfaces and bounded three-to-five-sample cohort interfaces, explicit PL only.
//! Native cohort final inference excludes NON_REF before AF; legacy interfaces retain it.
//! See FOUR-ALLELE.md for source attribution, evidence and unsupported semantics.
#[derive(Clone, Debug)]
pub enum Evidence {
    Missing,
    Present { depth: u32, pl: [u32; 10] },
}
#[derive(Debug)]
pub struct Posterior {
    pub qual: f64,
    pub allele_qual: [f64; 2],
    /// Unscaled probabilities preserve threshold comparison precision.
    pub allele_log10_absent: [f64; 2],
    pub iterations: usize,
    /// Rounded converged expected SNP copies, not the projected GT count.
    pub mle_snp_counts: [u32; 2],
}
const GENOTYPES: [(usize, usize); 10] = [
    (0, 0),
    (0, 1),
    (1, 1),
    (0, 2),
    (1, 2),
    (2, 2),
    (0, 3),
    (1, 3),
    (2, 3),
    (3, 3),
];
fn sum_log(xs: &[f64]) -> f64 {
    let max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if max == f64::NEG_INFINITY {
        return max;
    }
    max + xs.iter().map(|x| 10_f64.powf(x - max)).sum::<f64>().log10()
}
fn posteriors(pl: &[u32; 10], freq: &[f64; 4]) -> [f64; 10] {
    let mut p = std::array::from_fn(|i| {
        let (a, b) = GENOTYPES[i];
        -(pl[i] as f64) / 10.0 + freq[a] + freq[b] + if a == b { 0.0 } else { 2_f64.log10() }
    });
    let z = sum_log(&p);
    p.iter_mut().for_each(|v| *v -= z);
    p
}
pub fn calculate(samples: &[Evidence; 2]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, false, false)
}
/// Alleles [REF, SNP, spanning deletion, NON_REF]. Only ref/star genotypes are nonvariant.
pub fn calculate_star(samples: &[Evidence; 2]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, true, false)
}
#[allow(dead_code)]
pub fn calculate_star_three(samples: &[Evidence; 3]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, true, false)
}
/// Bounded cohort interface; existing two-sample/star interfaces retain their contracts.
pub fn calculate_cohort(samples: &[Evidence]) -> Result<Posterior, &'static str> {
    if !(3..=5).contains(&samples.len()) {
        return Err("four-allele cohort requires three to five samples");
    }
    calculate_mode(samples, false, false)
}
/// GenotypeGVCFs remerges with removeNonRef=true before AF calculation.
pub fn calculate_cohort_real_alts(samples: &[Evidence]) -> Result<Posterior, &'static str> {
    if !(3..=5).contains(&samples.len()) {
        return Err("real-ALT cohort requires three to five samples");
    }
    calculate_mode(samples, false, true)
}
fn calculate_mode(
    samples: &[Evidence],
    star: bool,
    remove_non_ref: bool,
) -> Result<Posterior, &'static str> {
    let mut likelihoods = Vec::new();
    for s in samples {
        if let Evidence::Present { depth, pl } = s {
            if *depth == 0 || *depth > 200 || pl.iter().any(|v| *v > 10_000) || !pl.contains(&0) {
                return Err("depth/PL outside bounded normalized input contract");
            }
            // This isolated slice admits only explicitly covered samples.
            likelihoods.push(pl);
        } else {
            return Err("missing sample outside four-allele slice");
        }
    }
    if likelihoods.is_empty() {
        return Err("no likelihood evidence");
    }
    let mut counts = [0.0; 4];
    let mut freq = if remove_non_ref {
        [
            -3_f64.log10(),
            -3_f64.log10(),
            -3_f64.log10(),
            f64::NEG_INFINITY,
        ]
    } else {
        [-4_f64.log10(); 4]
    };
    for iterations in 1..=1000 {
        let mut log_counts = [f64::NEG_INFINITY; 4];
        for pl in &likelihoods {
            let ps = posteriors(pl, &freq);
            for (i, &(a, b)) in GENOTYPES.iter().enumerate() {
                if a == b {
                    log_counts[a] = sum_log(&[log_counts[a], ps[i] + 2_f64.log10()]);
                } else {
                    for allele in [a, b] {
                        log_counts[allele] = sum_log(&[log_counts[allele], ps[i]]);
                    }
                }
            }
        }
        let next = log_counts.map(|x| 10_f64.powf(x));
        let change = (0..4)
            .map(|i| (next[i] - counts[i]).abs())
            .fold(0.0, f64::max);
        counts = next;
        // Default het=.001, indel het=.000125, stdev=.01.
        // NON_REF length differs from REF, hence uses the indel pseudocount.
        let pseudo = [
            counts[0] + 10.0,
            counts[1] + 0.01,
            counts[2] + 0.01,
            if remove_non_ref {
                0.0
            } else {
                counts[3] + 0.00125
            },
        ];
        let total: f64 = pseudo.iter().sum();
        freq = pseudo.map(|x| (x / total).log10());
        if change <= 0.1 {
            let mut no_variant = 0.0;
            let mut absent = [0.0; 2];
            for pl in &likelihoods {
                let p = posteriors(pl, &freq);
                no_variant += if star {
                    sum_log(&[p[0], p[3], p[5]]).min(0.0)
                } else {
                    p[0]
                };
                for allele in 1..=2 {
                    let terms: Vec<_> = GENOTYPES
                        .iter()
                        .enumerate()
                        .filter(|(_, (a, b))| *a != allele && *b != allele)
                        .map(|(i, _)| p[i])
                        .collect();
                    absent[allele - 1] += sum_log(&terms).min(0.0);
                }
            }
            return Ok(Posterior {
                qual: -10.0 * no_variant,
                allele_qual: absent.map(|p| -10.0 * p),
                allele_log10_absent: absent,
                iterations,
                mle_snp_counts: [counts[1].round() as u32, counts[2].round() as u32],
            });
        }
    }
    Err("AF iteration did not converge within resource budget")
}

#[cfg(test)]
mod trio_star_tests {
    use super::*;
    #[test]
    fn covered_reference_and_star_semantics_are_order_independent() {
        let a = Evidence::Present {
            depth: 20,
            pl: [100, 120, 240, 0, 120, 100, 140, 260, 140, 280],
        };
        let b = Evidence::Present {
            depth: 18,
            pl: [90, 0, 90, 120, 120, 240, 140, 140, 260, 280],
        };
        let r = Evidence::Present {
            depth: 12,
            pl: [0, 36, 540, 36, 540, 540, 36, 540, 540, 540],
        };
        let trio = [a.clone(), b.clone(), r.clone()];
        let star = calculate_star_three(&trio).unwrap();
        let ordinary = calculate_cohort(&trio).unwrap();
        assert!(ordinary.qual > star.qual + 10.0);
        for order in [
            [r.clone(), a.clone(), b.clone()],
            [b.clone(), r.clone(), a.clone()],
        ] {
            let p = calculate_star_three(&order).unwrap();
            assert!((p.qual - star.qual).abs() < 1e-10);
            assert_eq!(p.mle_snp_counts, star.mle_snp_counts);
        }
        assert!(calculate_star_three(&[a, b, Evidence::Missing]).is_err());
    }
}
