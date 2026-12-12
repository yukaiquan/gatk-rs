//! Narrow AF posterior model derived from GATK 4.7.0.0 (Apache-2.0).
//! Two diploid samples, alleles [REF, one concrete ALT, NON_REF], explicit PL only.
//! calculate() preserves the SNP profile; calculate_indel() is used only by the bounded insertion entry.
//! See README.md for source attribution, evidence and unsupported semantics.
#[derive(Clone, Debug)]
pub enum Evidence {
    Missing,
    Present { depth: u32, pl: [u32; 6] },
}
#[derive(Debug)]
pub struct Posterior {
    pub qual: f64,
    pub snp_qual: f64,
    pub iterations: usize,
    /// Rounded converged expected SNP copies, not the projected GT count.
    pub mle_snp_count: u32,
    #[allow(dead_code)] // older include-by-path diagnostics use only the concrete ALT count
    pub mle_nonref_count: u32,
}
const GENOTYPES: [(usize, usize); 6] = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)];
fn sum_log(xs: &[f64]) -> f64 {
    let max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if max == f64::NEG_INFINITY {
        return max;
    }
    max + xs.iter().map(|x| 10_f64.powf(x - max)).sum::<f64>().log10()
}
fn posteriors(pl: &[u32; 6], freq: &[f64; 3]) -> [f64; 6] {
    let mut p = std::array::from_fn(|i| {
        let (a, b) = GENOTYPES[i];
        -(pl[i] as f64) / 10.0 + freq[a] + freq[b] + if a == b { 0.0 } else { 2_f64.log10() }
    });
    let z = sum_log(&p);
    p.iter_mut().for_each(|v| *v -= z);
    p
}
#[allow(dead_code)] // used by the library; older diagnostics include this file separately
pub fn calculate_single(sample: &Evidence) -> Result<Posterior, &'static str> {
    calculate_mode(std::slice::from_ref(sample), 0.01)
}
pub fn calculate(samples: &[Evidence; 2]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, 0.01)
}
#[allow(dead_code)]
pub fn calculate_indel(samples: &[Evidence; 2]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, 0.00125)
}
#[allow(dead_code)]
pub fn calculate_indel_three(samples: &[Evidence; 3]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, 0.00125)
}
/// Explicit three-diploid SNP component; does not widen the two-sample API.
#[allow(dead_code)]
pub fn calculate_three(samples: &[Evidence; 3]) -> Result<Posterior, &'static str> {
    calculate_mode(samples, 0.01)
}
#[allow(dead_code)]
pub fn calculate_cohort(samples: &[Evidence]) -> Result<Posterior, &'static str> {
    if !(4..=5).contains(&samples.len()) {
        return Err("AF cohort requires four or five samples");
    }
    calculate_mode(samples, 0.01)
}
/// Internal artificial single-SNP diagnostics; does not widen cohort admission.
#[allow(dead_code)]
pub fn calculate_artificial(samples: &[Evidence]) -> Result<Posterior, &'static str> {
    if ![6, 12, 32].contains(&samples.len()) {
        return Err("artificial sample count");
    }
    calculate_mode(samples, 0.01)
}
fn calculate_mode(samples: &[Evidence], real_alt_pseudo: f64) -> Result<Posterior, &'static str> {
    let mut likelihoods = Vec::new();
    for s in samples {
        if let Evidence::Present { depth, pl } = s {
            if *depth > 1_000_000 || pl.iter().any(|v| *v > 10_000) || !pl.contains(&0) {
                return Err("depth/PL outside bounded normalized input contract");
            }
            // Depth is deliberately not an AF exclusion rule. Explicit zero-depth
            // likelihoods remain distinct from absence; flat positive-depth PLs count.
            likelihoods.push(pl);
        }
    }
    if likelihoods.is_empty() {
        return Err("no likelihood evidence");
    }
    let mut counts = [0.0; 3];
    let mut freq = [-3_f64.log10(); 3];
    for iterations in 1..=1000 {
        let mut log_counts = [f64::NEG_INFINITY; 3];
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
        let change = (0..3)
            .map(|i| (next[i] - counts[i]).abs())
            .fold(0.0, f64::max);
        counts = next;
        // Default het=.001, indel het=.000125, stdev=.01.
        // NON_REF length differs from REF, hence uses the indel pseudocount.
        let pseudo = [
            counts[0] + 10.0,
            counts[1] + real_alt_pseudo,
            counts[2] + 0.00125,
        ];
        let total: f64 = pseudo.iter().sum();
        freq = pseudo.map(|x| (x / total).log10());
        if change <= 0.1 {
            let mut no_variant = 0.0;
            let mut no_snp = 0.0;
            for pl in &likelihoods {
                let p = posteriors(pl, &freq);
                no_variant += p[0];
                no_snp += sum_log(&[p[0], p[3], p[5]]).min(0.0);
            }
            return Ok(Posterior {
                qual: -10.0 * no_variant,
                snp_qual: -10.0 * no_snp,
                iterations,
                mle_snp_count: counts[1].round() as u32,
                mle_nonref_count: counts[2].round() as u32,
            });
        }
    }
    Err("AF iteration did not converge within resource budget")
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mle_is_not_the_projected_genotype_count() {
        for (rr, expected) in [(5, 1), (8, 2)] {
            let p = calculate(&[
                Evidence::Present {
                    depth: 12,
                    pl: [80, 0, 80, 90, 100, 120],
                },
                Evidence::Present {
                    depth: 12,
                    pl: [rr, 0, 80, 90, 100, 120],
                },
            ])
            .unwrap();
            assert_eq!(p.mle_snp_count, expected);
        }
    }

    #[test]
    fn evidence_states_and_bounds() {
        let a = Evidence::Present {
            depth: 12,
            pl: [38, 0, 80, 90, 100, 120],
        };
        let missing = calculate(&[a.clone(), Evidence::Missing]).unwrap();
        let zero = calculate(&[
            a.clone(),
            Evidence::Present {
                depth: 0,
                pl: [0; 6],
            },
        ])
        .unwrap();
        let flat = calculate(&[
            a.clone(),
            Evidence::Present {
                depth: 12,
                pl: [0; 6],
            },
        ])
        .unwrap();
        assert!(zero.qual > missing.qual);
        assert_eq!(zero.qual, flat.qual);
        assert!(calculate(&[Evidence::Missing, Evidence::Missing]).is_err());
        assert!(
            calculate(&[
                a,
                Evidence::Present {
                    depth: 12,
                    pl: [1; 6]
                }
            ])
            .is_err()
        );
    }
}
