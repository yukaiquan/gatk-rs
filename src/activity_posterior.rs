//! Single-sample SNP activity evidence with pinned default population priors.
//! Not variant genotyping; no multi-sample, indel, flow or HQ-clip inference.
use crate::activity_evidence::snp_likelihoods;
#[derive(Debug)]
pub struct ActivityPosterior {
    pub pls: Vec<i32>,
    pub probability: f64,
}
/// Applies HTSJDK PL rounding, then GATK's two reference-maximum gates and
/// biallelic non-reference posterior, with default SNP prior pseudocounts.
/// Supports effective discovery ploidy 2..8, finite log10 GLs in -1e6..0.
pub fn from_snp_likelihoods(gl: &[f64]) -> Result<ActivityPosterior, &'static str> {
    if !(3..=9).contains(&gl.len())
        || gl
            .iter()
            .any(|v| !v.is_finite() || !(-1_000_000.0..=0.0).contains(v))
    {
        return Err("require 3..9 finite log10 likelihoods in -1e6..0");
    }
    let max = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let pls: Vec<i32> = gl
        .iter()
        .map(|v| (-10.0 * (v - max)).round() as i32)
        .collect();
    if pls[0] == 0 {
        return Ok(ActivityPosterior {
            pls,
            probability: 0.0,
        });
    }
    let probability = non_reference(&pls, 10.0, 0.01);
    Ok(ActivityPosterior { pls, probability })
}
/// GATK's `calculateSingleSampleBiallelicNonRefPosterior` for one sample of any
/// ploidy (`pls.len() - 1`), returning 0 when hom-ref has the highest posterior.
/// `ref_pc` and `snp_pc` are the allele-frequency prior's pseudocounts; default
/// heterozygosity .001 and stdev .01 give 10 and .01.
pub fn non_reference(pls: &[i32], ref_pc: f64, snp_pc: f64) -> f64 {
    if pls[0] == 0 {
        return 0.0;
    }
    let ploidy = pls.len() - 1;
    // Relative beta-binomial weights use Gamma(x+1)=x*Gamma(x): the common
    // Gamma(alpha)*Gamma(beta+ploidy) cancels in normalization and argmax.
    // This avoids adding a gamma-function dependency; numeric parity is tested.
    let mut log_prior = 0.0;
    let mut posteriors = Vec::with_capacity(pls.len());
    for (n, &pl) in pls.iter().enumerate() {
        if n > 0 {
            log_prior += ((ploidy - n + 1) as f64).ln() - (n as f64).ln()
                + (snp_pc + (n - 1) as f64).ln()
                - (ref_pc + (ploidy - n) as f64).ln();
        }
        posteriors.push(f64::from(pl) / -10.0 + log_prior * std::f64::consts::LOG10_E);
    }
    let maximum = posteriors.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if posteriors[0] == maximum {
        return 0.0;
    }
    let sum: f64 = posteriors.iter().map(|v| 10f64.powf(v - maximum)).sum();
    let log_sum = maximum + sum.log10();
    1.0 - 10f64.powf(posteriors[0] - log_sum)
}
/// Ordinary SNP-only bases; event/CIGAR exclusions are the caller's obligation.
/// Discovery uses at least diploid likelihoods, including requested haploid input.
pub fn snp_activity(
    reference: u8,
    bases: &[u8],
    qualities: &[u8],
    requested_ploidy: usize,
    min_quality: u8,
) -> Result<ActivityPosterior, &'static str> {
    if !(1..=8).contains(&requested_ploidy) {
        return Err("requested ploidy must be 1..8");
    }
    let evidence = snp_likelihoods(
        reference,
        bases,
        qualities,
        requested_ploidy.max(2),
        min_quality,
    )?;
    from_snp_likelihoods(&evidence.log10_likelihoods)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rounded_likelihood_and_prior_gates() {
        assert_eq!(
            from_snp_likelihoods(&[-0.049, 0.0, -3.0])
                .unwrap()
                .probability,
            0.0
        );
        let prior = from_snp_likelihoods(&[-1.0, 0.0, -20.0]).unwrap();
        assert_eq!(prior.pls, [10, 0, 200]);
        assert_eq!(prior.probability, 0.0);
        assert!(
            from_snp_likelihoods(&[-10.0, 0.0, -20.0])
                .unwrap()
                .probability
                > 0.99
        );
    }
    #[test]
    fn empty_filtered_and_haploid_evidence() {
        assert_eq!(
            snp_activity(b'A', b"", &[], 2, 20).unwrap().probability,
            0.0
        );
        assert_eq!(
            snp_activity(b'A', b"C", &[20], 2, 20).unwrap().probability,
            0.0
        );
        let a = snp_activity(b'A', b"CCCC", &[40; 4], 1, 20).unwrap();
        let b = snp_activity(b'A', b"CCCC", &[40; 4], 2, 20).unwrap();
        assert_eq!(a.pls, b.pls);
        assert_eq!(a.probability, b.probability);
    }
    #[test]
    fn any_ploidy_and_prior() {
        // 5 of 10 copies: as clear as in a diploid.
        let mut pls = vec![0; 11];
        for (n, pl) in pls.iter_mut().enumerate() {
            *pl = 30 * (n as i32 - 5).abs();
        }
        assert!(non_reference(&pls, 10.0, 0.01) > 0.99);
        // Weak evidence the default prior rejects and a tenfold one keeps
        // (heterozygosity .01: pseudocounts 100 and 1).
        assert_eq!(non_reference(&[10, 0, 200], 10.0, 0.01), 0.0);
        assert!(non_reference(&[25, 0, 200], 100.0, 1.0) > 0.5);
        assert_eq!(non_reference(&[25, 0, 200], 10.0, 0.01), 0.0);
        assert_eq!(non_reference(&[0, 5, 9], 100.0, 1.0), 0.0);
    }
    #[test]
    fn malformed_likelihoods_fail() {
        for gl in [
            vec![0.0; 2],
            vec![0.0; 10],
            vec![0.0, f64::NAN, 0.0],
            vec![0.0, f64::NEG_INFINITY, 0.0],
            vec![0.0, 0.1, 0.0],
            vec![0.0, -1000001.0, 0.0],
        ] {
            assert!(from_snp_likelihoods(&gl).is_err());
        }
    }
}
