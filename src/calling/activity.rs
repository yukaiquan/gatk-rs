//! Probability that a position is not homozygous reference, for the activity
//! profile that picks the regions to assemble.
use super::{cmath, jmath};

/// GATK's `calculateSingleSampleBiallelicNonRefPosterior` for one sample, bit for bit:
/// where several places to cut a long region are equally good, the last bit picks one.
pub struct NonReference {
    /// The prior of each number of alts, not normalized.
    log10_priors: Vec<f64>,
}

impl NonReference {
    /// `ref_pc` and `snp_pc` are the allele-frequency prior's pseudocounts; default
    /// heterozygosity .001 and stdev .01 give 10 and .01.
    pub fn new(ploidy: usize, ref_pc: f64, snp_pc: f64) -> Self {
        let prior = |n: usize| {
            let ln = cmath::log_binomial(ploidy, n)
                + cmath::log_gamma(n as f64 + snp_pc)
                + cmath::log_gamma((ploidy - n) as f64 + ref_pc);
            ln * std::f64::consts::LOG10_E
        };
        Self {
            log10_priors: (0..=ploidy).map(prior).collect(),
        }
    }

    /// The probability for `pls`, or 0 when hom-ref is the most likely genotype.
    pub fn probability(&self, pls: &[i32]) -> f64 {
        if pls[0] == 0 {
            return 0.0;
        }
        let posterior = |(&pl, prior): (&i32, &f64)| f64::from(pl) / -10.0 + prior;
        let posteriors = || pls.iter().zip(&self.log10_priors).map(posterior);
        let (mut best, mut maximum) = (0, f64::NEG_INFINITY);
        for (n, x) in posteriors().enumerate() {
            if x > maximum {
                (best, maximum) = (n, x);
            }
        }
        if best == 0 {
            return 0.0;
        }
        let others = posteriors().enumerate().filter(|&(n, _)| n != best);
        let sum = others.fold(1.0, |sum, (_, x)| sum + jmath::pow(10.0, x - maximum));
        let all = maximum + if sum != 1.0 { jmath::log10(sum) } else { 0.0 };
        1.0 - jmath::pow(10.0, posteriors().next().unwrap() - all)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(target_arch = "x86_64")]
    use crate::calling::pileup::{Partitioner, RegionArgs};

    #[test]
    fn any_ploidy_and_prior() {
        let p = |pls: &[i32], ref_pc, snp_pc| {
            NonReference::new(pls.len() - 1, ref_pc, snp_pc).probability(pls)
        };
        // 5 of 10 copies: as clear as in a diploid.
        let mut pls = vec![0; 11];
        for (n, pl) in pls.iter_mut().enumerate() {
            *pl = 30 * (n as i32 - 5).abs();
        }
        assert!(p(&pls, 10.0, 0.01) > 0.99);
        // Weak evidence the default prior rejects and a tenfold one keeps
        // (heterozygosity .01: pseudocounts 100 and 1).
        assert_eq!(p(&[10, 0, 200], 10.0, 0.01), 0.0);
        assert!(p(&[25, 0, 200], 100.0, 1.0) > 0.5);
        assert_eq!(p(&[25, 0, 200], 10.0, 0.01), 0.0);
        assert_eq!(p(&[0, 5, 9], 100.0, 1.0), 0.0);
    }

    /// Every bit as GATK 4.7.0.0 on Java 17.
    #[test]
    #[cfg(target_arch = "x86_64")]
    fn the_last_bit() {
        let usual = NonReference::new(2, 10.0, 0.01);
        for (pls, expected) in [
            ([36, 0, 111], 0.8786159134652524),
            ([42, 0, 16], 0.9665022971677196),
            ([52, 18, 0], 0.9502964008770672),
        ] {
            assert_eq!(usual.probability(&pls), expected, "{pls:?}");
        }
    }
    /// Evenly spaced variants leave places to cut that are equally good but for the
    /// last bit. GATK 4.7.0.0 cuts at 315; a formula that is only equal in
    /// mathematics cut at 169.
    #[test]
    #[cfg(target_arch = "x86_64")]
    fn a_long_region_is_cut_where_gatk_cuts_it() {
        let prior = NonReference::new(2, 10.0, 0.01);
        let (weak, strong) = ([51, 5, 0], [88, 8, 0]);
        let mut activity = vec![0.0; 600];
        for i in 0..14 {
            let pls = if matches!(i, 3 | 4) { strong } else { weak };
            activity[119 + i / 2 * 72 + i % 2 * 28] = prior.probability(&pls);
        }
        let mut partitioner = Partitioner::new(600, RegionArgs::default());
        partitioner.feed(&activity, &[1; 600], 0);
        let regions = partitioner.finish();
        let first = regions.iter().find(|r| r.active).unwrap();
        assert_eq!((first.start, first.end), (82, 315));
    }
}
