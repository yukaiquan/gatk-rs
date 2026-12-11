//! Internal mixed-ploidy AF experiment; explicit priors and star semantics.
//! Equations follow Broad GATK 4.7.0.0 AlleleFrequencyCalculator (Apache-2.0).
//! No implicit GT/GQ approximation, record admission or CLI integration.
use crate::poly_number_g;
pub struct Input<'a> {
    pub ploidy: usize,
    pub pl: Option<&'a [u32]>,
}
#[derive(Debug)]
pub struct Posterior {
    pub qual: f64,
    pub mle: Vec<u32>,
    pub counts: Vec<f64>,
    pub iterations: usize,
    /// ALT-specific log10 probability of absence, before any output subsetting.
    pub log10_absent: Vec<f64>,
}
fn sum(v: &[f64]) -> f64 {
    let m = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if m == f64::NEG_INFINITY {
        return m;
    }
    m + v.iter().map(|x| 10f64.powf(x - m)).sum::<f64>().log10()
}
fn log_fact(n: usize) -> f64 {
    (1..=n).map(|i| (i as f64).log10()).sum()
}
fn posts(p: usize, pl: &[u32], freq: &[f64]) -> Result<(Vec<f64>, Vec<Vec<usize>>), &'static str> {
    let mut logs = Vec::new();
    let mut counts = Vec::new();
    for (i, &likelihood) in pl.iter().enumerate() {
        let gt = poly_number_g::genotype(p, freq.len(), i)?;
        let mut c = vec![0; freq.len()];
        for a in gt {
            c[a] += 1;
        }
        logs.push(
            log_fact(p) - c.iter().map(|&n| log_fact(n)).sum::<f64>() - likelihood as f64 / 10.0
                + c.iter().zip(freq).map(|(&n, f)| n as f64 * f).sum::<f64>(),
        );
        counts.push(c);
    }
    let z = sum(&logs);
    for x in &mut logs {
        *x -= z;
    }
    Ok((logs, counts))
}
pub fn calculate(
    inputs: &[Input<'_>],
    priors: &[f64],
    star: Option<usize>,
) -> Result<Posterior, &'static str> {
    if inputs.len() > 3 {
        return Err("AF bounds/priors");
    }
    calculate_bounded(inputs, priors, star, 5)
}
/// Five diploid samples, two real alleles, fixed SNP priors. Does not extend
/// the mixed-ploidy API or its allele/sample budgets.
pub fn calculate_diploid_five(inputs: &[Input<'_>]) -> Result<Posterior, &'static str> {
    if inputs.len() != 5 || inputs.iter().any(|s| s.ploidy != 2) {
        return Err("five diploid AF inputs required");
    }
    calculate_bounded(inputs, &[10.0, 0.01], None, 5)
}
/// Bounded diploid biallelic SNP cohorts; retains flat likelihoods. The mixed
/// ploidy API and its original sample limit are unchanged.
pub fn calculate_diploid_snp_cohort(inputs: &[Input<'_>]) -> Result<Posterior, &'static str> {
    if !(4..=8).contains(&inputs.len()) || inputs.iter().any(|s| s.ploidy != 2) {
        return Err("bounded diploid SNP cohort required");
    }
    calculate_bounded(inputs, &[10.0, 0.01], None, 8)
}
/// Separately validated remote-reference diploid SNP path; original APIs unchanged.
pub fn calculate_remote_diploid_snp(inputs: &[Input<'_>]) -> Result<Posterior, &'static str> {
    if !(3..=12).contains(&inputs.len()) || inputs.iter().any(|s| s.ploidy != 2) {
        return Err("remote diploid SNP cohort required");
    }
    calculate_bounded(inputs, &[10.0, 0.01], None, 12)
}
fn calculate_bounded(
    inputs: &[Input<'_>],
    priors: &[f64],
    star: Option<usize>,
    max_samples: usize,
) -> Result<Posterior, &'static str> {
    let n = priors.len();
    if !(2..=4).contains(&n)
        || !(1..=max_samples).contains(&inputs.len())
        || priors
            .iter()
            .any(|x| !x.is_finite() || *x <= 0.0 || *x > 100.0)
        || star.is_some_and(|i| i == 0 || i >= n)
    {
        return Err("AF bounds/priors");
    }
    for s in inputs {
        if !matches!(s.ploidy, 2 | 4 | 6) {
            return Err("AF ploidy");
        }
        if let Some(pl) = s.pl
            && (pl.len() != poly_number_g::cardinality(s.ploidy, n)?
                || pl.iter().any(|&x| x > 1_000_000))
        {
            return Err("AF PL shape/budget");
        }
    }
    if inputs.iter().all(|s| s.pl.is_none()) {
        return Err("no usable likelihoods");
    }
    let mut freq = vec![-(n as f64).log10(); n];
    let mut counts = vec![0.0; n];
    for iterations in 1..=1000 {
        let mut next_logs = vec![f64::NEG_INFINITY; n];
        for s in inputs {
            if let Some(pl) = s.pl {
                let (post, c) = posts(s.ploidy, pl, &freq)?;
                for (p, c) in post.iter().zip(c) {
                    for (a, k) in c.iter().enumerate() {
                        if *k > 0 {
                            next_logs[a] = sum(&[next_logs[a], p + (*k as f64).log10()]);
                        }
                    }
                }
            }
        }
        let next: Vec<_> = next_logs.iter().map(|x| 10f64.powf(*x)).collect();
        let change = counts
            .iter()
            .zip(&next)
            .map(|(a, b)| f64::abs(a - b))
            .fold(0.0, f64::max);
        counts = next;
        let total = counts.iter().zip(priors).map(|(a, b)| a + b).sum::<f64>();
        freq = counts
            .iter()
            .zip(priors)
            .map(|(a, b)| ((a + b) / total).log10())
            .collect();
        if change <= 0.1 {
            let mut only_ref = 0.0;
            let mut absent = vec![0.0; n - 1];
            for s in inputs {
                if let Some(pl) = s.pl {
                    let (post, c) = posts(s.ploidy, pl, &freq)?;
                    for allele in 1..n {
                        let values: Vec<_> = post
                            .iter()
                            .zip(&c)
                            .filter(|(_, counts)| counts[allele] == 0)
                            .map(|(v, _)| *v)
                            .collect();
                        absent[allele - 1] += sum(&values);
                    }
                    let eligible: Vec<_> = post
                        .iter()
                        .zip(c)
                        .filter(|(_, c)| {
                            c.iter()
                                .enumerate()
                                .all(|(i, &k)| k == 0 || i == 0 || Some(i) == star)
                        })
                        .map(|(v, _)| *v)
                        .collect();
                    only_ref += sum(&eligible).min(0.0);
                }
            }
            return Ok(Posterior {
                qual: -10.0 * only_ref,
                mle: counts[1..].iter().map(|x| x.round() as u32).collect(),
                counts,
                iterations,
                log10_absent: absent,
            });
        }
    }
    Err("AF convergence budget")
}
/// GATK 4.7.0.0 AFCalculationResult.passesThreshold, with its strict epsilon.
/// Returns ALT indices (REF index zero is never returned).
pub fn retained(posterior: &Posterior, threshold: f64) -> Result<Vec<usize>, &'static str> {
    if !threshold.is_finite() || !(0.0..=1000.0).contains(&threshold) {
        return Err("AF threshold budget");
    }
    if posterior
        .log10_absent
        .iter()
        .any(|x| !x.is_finite() || *x > 1e-10)
    {
        return Err("invalid absence probability");
    }
    Ok(posterior
        .log10_absent
        .iter()
        .enumerate()
        .filter(|(_, v)| **v + 1e-10 < -threshold / 10.0)
        .map(|(i, _)| i + 1)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    // Independent GATK 4.7.0.0 AlleleFrequencyCalculator API, after NON_REF
    // projection, on the saved artificial six-ploid trio's actual likelihoods.
    #[test]
    fn six_ploid_flat_likelihood_is_not_missing_or_called_reference() {
        let variant = [581, 38, 8, 0, 8, 38, 581];
        let reference = [0, 24, 53, 90, 143, 233, 1343];
        let flat = [0; 7];
        for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
            let pls = [&variant[..], &reference[..], &flat[..]];
            let inputs: Vec<_> = order
                .iter()
                .map(|&i| Input {
                    ploidy: 6,
                    pl: Some(pls[i]),
                })
                .collect();
            let p = calculate(&inputs, &[10.0, 0.01], None).unwrap();
            assert!((p.qual - 573.6897053238486).abs() < 1e-9);
            assert_eq!(p.mle, [3]);
            assert_eq!(retained(&p, 30.0).unwrap(), [1]);
            assert!((p.counts.iter().sum::<f64>() - 18.0).abs() < 1e-9);
        }
        let missing = calculate(
            &[
                Input {
                    ploidy: 6,
                    pl: Some(&variant),
                },
                Input {
                    ploidy: 6,
                    pl: Some(&reference),
                },
                Input {
                    ploidy: 6,
                    pl: None,
                },
            ],
            &[10.0, 0.01],
            None,
        )
        .unwrap();
        assert!((missing.qual - 570.4072912271165).abs() < 1e-9);
        assert!((missing.counts.iter().sum::<f64>() - 12.0).abs() < 1e-9);
    }
    #[test]
    fn retention_strict_epsilon_and_invalid_threshold() {
        let mut p = Posterior {
            qual: 0.0,
            mle: vec![],
            counts: vec![],
            iterations: 0,
            log10_absent: vec![-3.0, -3.0 - 0.5e-10, -3.0 - 2e-10],
        };
        assert_eq!(retained(&p, 30.0).unwrap(), vec![3]);
        assert!(retained(&p, f64::NAN).is_err());
        assert!(retained(&p, -1.0).is_err());
        assert!(retained(&p, 1001.0).is_err());
        p.log10_absent[0] = f64::NAN;
        assert!(retained(&p, 30.0).is_err());
    }
    #[test]
    fn absence_is_not_flat() {
        let pl = [100, 0, 100];
        let flat = [0; 5];
        let a = calculate(
            &[
                Input {
                    ploidy: 2,
                    pl: Some(&pl),
                },
                Input {
                    ploidy: 4,
                    pl: None,
                },
            ],
            &[10.0, 0.01],
            None,
        )
        .unwrap();
        let b = calculate(
            &[
                Input {
                    ploidy: 2,
                    pl: Some(&pl),
                },
                Input {
                    ploidy: 4,
                    pl: Some(&flat),
                },
            ],
            &[10.0, 0.01],
            None,
        )
        .unwrap();
        assert!((a.qual - b.qual).abs() > 0.01);
        assert!(
            calculate(
                &[Input {
                    ploidy: 4,
                    pl: Some(&pl)
                }],
                &[10.0, 0.01],
                None
            )
            .is_err()
        );
        assert!(
            calculate(
                &[Input {
                    ploidy: 2,
                    pl: None
                }],
                &[10.0, 0.01],
                None
            )
            .is_err()
        );
    }
    #[test]
    fn existing_diploid_gold_and_explicit_star() {
        let a = [100, 0, 100, 120, 120, 200];
        let b = [0, 30, 300, 30, 300, 300];
        let old = crate::allele_frequency::calculate(&[
            crate::allele_frequency::Evidence::Present { depth: 20, pl: a },
            crate::allele_frequency::Evidence::Present { depth: 20, pl: b },
        ])
        .unwrap();
        let inputs = [
            Input {
                ploidy: 2,
                pl: Some(&a),
            },
            Input {
                ploidy: 2,
                pl: Some(&b),
            },
        ];
        let new = calculate(&inputs, &[10.0, 0.01, 0.00125], None).unwrap();
        assert!((new.qual - old.qual).abs() < 1e-9);
        assert_eq!(new.mle[0], old.mle_snp_count);
        assert!((new.counts.iter().sum::<f64>() - 4.0).abs() < 1e-9);
        let shadow = calculate(&inputs, &[10.0, 0.01, 0.00125], Some(1)).unwrap();
        assert!(shadow.qual < new.qual);
        assert!(calculate(&inputs, &[10.0, 0.01, 0.00125], Some(0)).is_err());
    }
    #[test]
    fn diploid_cohort_retains_flat_evidence_and_bounds() {
        let alt = [120, 0, 120];
        let reference = [0, 30, 300];
        let flat = [0, 0, 0];
        let mut inputs: Vec<_> = (0..8)
            .map(|i| Input {
                ploidy: 2,
                pl: Some(if i == 0 {
                    &alt
                } else if i < 6 {
                    &reference
                } else {
                    &flat
                }),
            })
            .collect();
        let full = calculate_diploid_snp_cohort(&inputs).unwrap();
        inputs.reverse();
        let reversed = calculate_diploid_snp_cohort(&inputs).unwrap();
        assert!((full.qual - reversed.qual).abs() < 1e-9);
        assert_eq!(full.mle, reversed.mle);
        assert!((full.counts.iter().sum::<f64>() - 16.0).abs() < 1e-9);
        inputs[0].pl = None;
        inputs[1].pl = None;
        let missing = calculate_diploid_snp_cohort(&inputs).unwrap();
        assert!((full.qual - missing.qual).abs() > 0.01);
        assert!((missing.counts.iter().sum::<f64>() - 12.0).abs() < 1e-9);
        assert!(calculate(&inputs, &[10.0, 0.01], None).is_err());
        inputs.push(Input {
            ploidy: 2,
            pl: Some(&flat),
        });
        assert!(calculate_diploid_snp_cohort(&inputs).is_err());
        inputs.pop();
        inputs[0].ploidy = 4;
        assert!(calculate_diploid_snp_cohort(&inputs).is_err());
        inputs[0].ploidy = 2;
        inputs[0].pl = Some(&[0, 1]);
        assert!(calculate_diploid_snp_cohort(&inputs).is_err());
        for input in &mut inputs {
            input.pl = None;
        }
        assert!(calculate_diploid_snp_cohort(&inputs).is_err());
    }
    #[test]
    fn remote_af_preserves_flat_likelihoods_and_existing_limits() {
        let alt = [120, 0, 120];
        let reference = [0, 30, 300];
        let flat = [0, 0, 0];
        for count in [3, 5, 6, 8, 12] {
            let mut inputs: Vec<_> = (0..count)
                .map(|i| Input {
                    ploidy: 2,
                    pl: Some(if i == 0 {
                        &alt
                    } else if i == count - 1 {
                        &flat
                    } else {
                        &reference
                    }),
                })
                .collect();
            let full = calculate_remote_diploid_snp(&inputs).unwrap();
            assert!((full.counts.iter().sum::<f64>() - (2 * count) as f64).abs() < 1e-9);
            if (4..=8).contains(&count) {
                let old = calculate_diploid_snp_cohort(&inputs).unwrap();
                assert!((old.qual - full.qual).abs() < 1e-9);
                assert_eq!(old.mle, full.mle);
            }
            inputs.reverse();
            let reversed = calculate_remote_diploid_snp(&inputs).unwrap();
            assert!((full.qual - reversed.qual).abs() < 1e-9);
            assert_eq!(full.mle, reversed.mle);
            inputs[0].pl = None;
            let missing = calculate_remote_diploid_snp(&inputs).unwrap();
            assert!((full.qual - missing.qual).abs() > 0.01);
            assert!((missing.counts.iter().sum::<f64>() - (2 * (count - 1)) as f64).abs() < 1e-9);
            inputs[0].ploidy = 4;
            assert!(calculate_remote_diploid_snp(&inputs).is_err());
            inputs[0].ploidy = 2;
            inputs[0].pl = Some(&[0, 1]);
            assert!(calculate_remote_diploid_snp(&inputs).is_err());
        }
        let too_many: Vec<_> = (0..13)
            .map(|_| Input {
                ploidy: 2,
                pl: Some(&reference),
            })
            .collect();
        assert!(calculate_remote_diploid_snp(&too_many).is_err());
        assert!(calculate_diploid_snp_cohort(&too_many[..9]).is_err());
        assert!(calculate(&too_many[..4], &[10.0, 0.01], None).is_err());
    }
}
