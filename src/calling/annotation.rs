//! Strand bias (FS and SOR), and what QD draws.
use super::jmath::JavaRandom;
use super::number::java_fixed;
use super::{cmath, genotype, jmath};

/// GATK `QualByDepth.fixTooHighQD` keeps a QD only below this. In place of a higher one
/// it draws from N(30, 3), with the random generator of the whole run.
pub const MAX_QD: f64 = 35.0;

const QD_MEAN: f64 = 30.0;

const QD_SD: f64 = 3.0;

/// The QD in place of one that is too high.
pub fn draw_qd(rng: &mut JavaRandom) -> String {
    format_qd(rng.next_gaussian() * QD_SD + QD_MEAN)
}

/// GATK writes `String.format("%.2f", QD)`, not a VCF double.
pub fn format_qd(qd: f64) -> String {
    java_fixed(qd, 2)
}

const MIN_PVALUE: f64 = 1e-320;

const TARGET_TABLE_SIZE: f64 = 200.0;

/// GATK FisherStrand on a (ref fwd, ref rev, alt fwd, alt rev) table.
pub fn fisher_strand(t: [i64; 4]) -> f64 {
    // FisherStrand.normalizeContingencyTable
    let sum: i64 = t.iter().sum();
    let t = if sum as f64 > 2.0 * TARGET_TABLE_SIZE {
        let f = sum as f64 / TARGET_TABLE_SIZE;
        t.map(|x| (x as f64 / f) as i64)
    } else {
        t
    };
    // QualityUtils.phredScaleErrorRate(max(p, MIN_PVALUE))
    let p = fisher_two_sided(t.map(|x| x as i32)).max(MIN_PVALUE);
    let min_log10 = jmath::log10(f64::from_bits(1));
    (-10.0 * jmath::log10(p).max(min_log10)).abs()
}

/// GATK `FisherExactTest.twoSidedPValue` (the R algorithm on commons-math's
/// hypergeometric log probabilities).
fn fisher_two_sided(t: [i32; 4]) -> f64 {
    let [x00, x01, x10, x11] = t;
    let m = x00 + x01;
    let n = x10 + x11;
    let k = x00 + x10;
    let lo = 0.max(k - n);
    let hi = k.min(m);
    if hi + 1 - lo <= 1 {
        return 1.0;
    }
    let logds: Vec<f64> = (lo..=hi)
        .map(|x| cmath::hypergeometric_log_probability(m + n, m, k, x))
        .collect();
    // REL_ERR = 1 - 10e-7
    let threshold = logds[(x00 - lo) as usize] * (1.0 - 10e-7);
    let log10_e = jmath::log10(std::f64::consts::E);
    let log10ds: Vec<f64> = logds
        .iter()
        .filter(|&&d| d <= threshold)
        .map(|&d| d * log10_e)
        .collect();
    let p = jmath::pow10(genotype::log10_sum_log10(&log10ds));
    p.min(1.0)
}

/// GATK StrandOddsRatio.
pub fn strand_odds_ratio(t: [i64; 4]) -> f64 {
    let [a, b, c, d] = t.map(|x| x as f64 + 1.0);
    // In GATK's order: another one changes the last bit.
    let sym = (a / b) * (d / c) + (b / a) * (c / d);
    let ref_ratio = a.min(b) / a.max(b);
    let alt_ratio = c.min(d) / c.max(d);
    jmath::ln(sym) + jmath::ln(ref_ratio) - jmath::ln(alt_ratio)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::jmath::GATK_SEED;

    #[test]
    fn qd_is_drawn_as_in_gatk() {
        // The first two QD values GATK 4.7 wrote for high-QD sites in the
        // simulated cohort.
        let mut r = JavaRandom::new(GATK_SEED);
        assert_eq!(draw_qd(&mut r), "25.36");
        assert_eq!(draw_qd(&mut r), "28.73");
    }

    #[test]
    fn strand_odds_have_the_last_bit_of_gatk() {
        assert_eq!(strand_odds_ratio([114, 45, 163, 10]), 3.5990903686166);
        assert_eq!(strand_odds_ratio([11, 48, 51, 33]), 0.875083394966178);
    }

    #[test]
    fn strand_bias_tables() {
        assert_eq!(java_fixed(fisher_strand([0, 0, 15, 16]), 3), "0.000");
        // GATK 4.7 at a simulated site: FS from the tables with more than two
        // reads ([11,16,22,19]), SOR from every non-empty one ([11,16,24,19]).
        assert_eq!(java_fixed(fisher_strand([11, 16, 22, 19]), 3), "4.805");
        assert_eq!(java_fixed(strand_odds_ratio([11, 16, 24, 19]), 3), "0.723");
        // Balanced table: no evidence of bias.
        assert_eq!(java_fixed(fisher_strand([10, 10, 10, 10]), 3), "0.000");
    }
}
