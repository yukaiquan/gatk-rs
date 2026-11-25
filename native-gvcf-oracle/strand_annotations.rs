//! Bounded SB annotations, following GATK 4.7.0.0 (Apache-2.0).
//! See JOINT.md for pinned sources. No normalization beyond the measured <=200 scope.
pub fn annotations(counts: [u32; 4]) -> Result<(String, String), &'static str> {
    let total = counts
        .iter()
        .try_fold(0_u32, |s, &v| s.checked_add(v))
        .ok_or("SB overflow")?;
    if !(3..=200).contains(&total) {
        return Err("native joint SB total must be 3..200");
    }
    // Caller has admitted each contributor with total >2; counts are pooled.
    let [a, b, c, d] = counts;
    let m = a + b;
    let n = c + d;
    let k = a + c;
    let log_choose = |n: u32, k: u32| -> f64 {
        let k = k.min(n - k);
        (1..=k)
            .map(|i| ((n - k + i) as f64).ln() - (i as f64).ln())
            .sum()
    };
    let log_probability = |x: u32| log_choose(m, x) + log_choose(n, k - x) - log_choose(total, k);
    let low = k.saturating_sub(n);
    let high = k.min(m);
    let p = if low == high {
        1.0
    } else {
        // Match pinned FisherExactTest's log-probability inclusion rule.
        let threshold = log_probability(a) * (1.0 - 1e-6);
        (low..=high)
            .map(log_probability)
            .filter(|&l| l <= threshold)
            .map(f64::exp)
            .sum::<f64>()
            .min(1.0)
    };
    let fs = (-10.0 * p.max(1e-320).log10()).max(0.0);
    let [a, b, c, d] = counts.map(|v| f64::from(v) + 1.0);
    let sor = ((a / b) * (d / c) + (b / a) * (c / d)).ln() + (a.min(b) / a.max(b)).ln()
        - (c.min(d) / c.max(d)).ln();
    Ok((format!("{fs:.3}"), format!("{sor:.3}")))
}

/// Artificial positive-depth profile: FS filters each sample at >2 counts,
/// while SOR pools positive counts. Never apply the FS threshold after pooling.
#[allow(dead_code)]
pub fn annotations_by_sample(samples: &[[u32; 4]]) -> Result<(String, String), &'static str> {
    let (mut all, mut fisher) = ([0_u32; 4], [0_u32; 4]);
    for sample in samples {
        let total = sample
            .iter()
            .try_fold(0_u32, |a, &b| a.checked_add(b))
            .ok_or("SB overflow")?;
        if !(1..=200).contains(&total) {
            return Err("positive bounded SB required");
        }
        for i in 0..4 {
            all[i] = all[i].checked_add(sample[i]).ok_or("SB overflow")?;
            if total > 2 {
                fisher[i] = fisher[i].checked_add(sample[i]).ok_or("SB overflow")?;
            }
        }
    }
    let sor = annotations(all)?.1;
    let fs = if fisher == [0; 4] {
        "0.000".to_owned()
    } else {
        annotations(fisher)?.0
    };
    Ok((fs, sor))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn per_sample_threshold_before_pooling() {
        assert_eq!(
            annotations_by_sample(&[[1, 0, 0, 1]; 3]).unwrap(),
            ("0.000".into(), "2.776".into())
        );
        let mixed = [[1, 0, 0, 1], [2, 0, 0, 1]];
        let got = annotations_by_sample(&mixed).unwrap();
        assert_eq!(got.0, annotations([2, 0, 0, 1]).unwrap().0);
        assert_eq!(got.1, annotations([3, 0, 0, 2]).unwrap().1);
    }
    #[test]
    fn native_pool_equivalence_and_checked_bounds() {
        let inputs = [
            [2, 0, 0, 1],
            [1, 1, 1, 0],
            [0, 2, 1, 0],
            [1, 0, 2, 1],
            [9, 3, 2, 10],
        ];
        for a in inputs {
            for b in inputs {
                let sum = std::array::from_fn(|i| a[i] + b[i]);
                assert_eq!(annotations_by_sample(&[a, b]), annotations(sum));
            }
        }
        assert!(annotations_by_sample(&[[u32::MAX, 1, 1, 1]]).is_err());
        assert!(annotations_by_sample(&[[201, 0, 0, 0]]).is_err());
        // Native callers continue to reject <=2 per sample, even though the
        // internal artificial helper can correctly pool several such samples.
        assert!(annotations_by_sample(&[[1, 0, 0, 1]]).is_err());
    }
    #[test]
    fn guards() {
        for counts in [[0; 4], [1, 0, 1, 0], [201, 0, 0, 0], [u32::MAX; 4]] {
            assert!(annotations(counts).is_err());
        }
    }
    #[test]
    fn strand_reversal_and_known_oracle() {
        assert_eq!(
            annotations([9, 3, 2, 10]).unwrap(),
            ("19.109".into(), "2.610".into())
        );
        assert_eq!(annotations([9, 3, 2, 10]), annotations([3, 9, 10, 2]));
        assert_eq!(
            annotations([12, 0, 12, 0]).unwrap(),
            ("0.000".into(), "0.693".into())
        );
    }
}
