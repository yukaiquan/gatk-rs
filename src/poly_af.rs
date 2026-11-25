//! Independent numerical biallelic AF experiment. No CLI, files or NON_REF.
//! Explicit prior [10, 0.01], equal ploidy 4 or 6, 1..3 complete positive PL arrays.
use crate::poly_number_g;
#[derive(Debug)]
pub struct Posterior {
    pub qual: f64,
    pub log10_only_ref: f64,
    pub probability_nonref: f64,
    /// Rounded expected ALT copies at convergence, not the direct PL winner count.
    pub mle_alt_count: u32,
    pub expected_copies: [f64; 2],
    pub initial_expected_copies: [f64; 2],
    pub iterations: usize,
}
fn log_sum(values: &[f64]) -> f64 {
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if max == f64::NEG_INFINITY {
        return max;
    }
    max + values
        .iter()
        .map(|&v| 10f64.powf(v - max))
        .sum::<f64>()
        .log10()
}
fn posteriors(ploidy: usize, pl: &[u32], freq: [f64; 2]) -> Vec<f64> {
    let mut coefficient = 1u32;
    let mut logs = Vec::with_capacity(ploidy + 1);
    for (alt, &likelihood) in pl.iter().enumerate() {
        if alt > 0 {
            coefficient = coefficient * (ploidy + 1 - alt) as u32 / alt as u32;
        }
        logs.push(
            (coefficient as f64).log10()
                + likelihood as f64 / -10.0
                + (ploidy - alt) as f64 * freq[0]
                + alt as f64 * freq[1],
        );
    }
    let z = log_sum(&logs);
    logs.iter_mut().for_each(|v| *v -= z);
    logs
}
fn effective(ploidy: usize, entries: &[&[u32]], freq: [f64; 2]) -> [f64; 2] {
    let mut sums = [f64::NEG_INFINITY; 2];
    for pl in entries {
        for (alt, p) in posteriors(ploidy, pl, freq).into_iter().enumerate() {
            for (allele, copies) in [(0, ploidy - alt), (1, alt)] {
                if copies > 0 {
                    sums[allele] = log_sum(&[sums[allele], p + (copies as f64).log10()]);
                }
            }
        }
    }
    sums.map(|x| 10f64.powf(x))
}
pub fn calculate(ploidy: usize, entries: &[&[u32]]) -> Result<Posterior, &'static str> {
    if !matches!(ploidy, 4 | 6) || !(1..=3).contains(&entries.len()) {
        return Err("bounded AF ploidy/entry contract");
    }
    let size = poly_number_g::cardinality(ploidy, 2)?;
    if entries
        .iter()
        .any(|pl| pl.len() != size || pl.iter().any(|&v| !(1..=1000).contains(&v)))
    {
        return Err("requires complete positive PL arrays, values 1..1000");
    }
    let mut counts = [0.0; 2];
    let mut freq = [-2f64.log10(); 2];
    let mut initial = [0.0; 2];
    for iterations in 1..=1000 {
        let next = effective(ploidy, entries, freq);
        if iterations == 1 {
            initial = next;
        }
        let change = (next[0] - counts[0]).abs().max((next[1] - counts[1]).abs());
        counts = next;
        let pseudo = [counts[0] + 10.0, counts[1] + 0.01];
        let total = pseudo[0] + pseudo[1];
        freq = pseudo.map(|x| (x / total).log10());
        if change <= 0.1 {
            let log10_only_ref = entries
                .iter()
                .map(|pl| posteriors(ploidy, pl, freq)[0])
                .sum::<f64>();
            let probability_nonref =
                (-(log10_only_ref * std::f64::consts::LN_10).exp_m1()).clamp(0.0, 1.0);
            return Ok(Posterior {
                qual: -10.0 * log10_only_ref,
                log10_only_ref,
                probability_nonref,
                mle_alt_count: counts[1].round() as u32,
                expected_copies: counts,
                initial_expected_copies: initial,
                iterations,
            });
        }
    }
    Err("AF convergence budget exceeded")
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn flat_weights_count_copies_not_genotypes() {
        for p in [4, 6] {
            let pl = vec![17; p + 1];
            let r = calculate(p, &[&pl]).unwrap();
            assert!((r.initial_expected_copies[0] - p as f64 / 2.0).abs() < 1e-12);
            assert!((r.initial_expected_copies.iter().sum::<f64>() - p as f64).abs() < 1e-12);
            assert_eq!(r.mle_alt_count, 0);
        }
    }
    #[test]
    fn rejects_incomplete_and_bounds() {
        assert!(calculate(2, &[&[1, 2, 3]]).is_err());
        assert!(calculate(4, &[]).is_err());
        assert!(calculate(4, &[&[1; 5][..]; 4]).is_err());
        assert!(calculate(4, &[&[1; 3]]).is_err());
        assert!(calculate(4, &[&[0; 5]]).is_err());
        assert!(calculate(6, &[&[1001; 7]]).is_err());
    }
}
