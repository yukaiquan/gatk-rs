//! Probability that a position is not homozygous reference, for the activity
//! profile that picks the regions to assemble.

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

#[cfg(test)]
mod tests {
    use super::*;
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
}
