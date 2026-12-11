//! Bounded SB-based FS/SOR, following Apache-2.0 GATK 4.7.0.0 annotators.
//! No read-level reconstruction; total input counts <=200; no normalization branch.
pub fn calculate(samples: &[Option<[u32; 4]>]) -> Result<Option<(f64, f64)>, &'static str> {
    if samples.is_empty() || samples.len() > 3 {
        return Err("SB sample budget");
    }
    let mut total = 0u32;
    let mut found = false;
    let mut fs = [0u32; 4];
    let mut sor = [0u32; 4];
    for v in samples.iter().flatten() {
        found = true;
        let sum = v
            .iter()
            .try_fold(0u32, |a, &b| a.checked_add(b))
            .ok_or("SB overflow")?;
        total = total.checked_add(sum).ok_or("SB overflow")?;
        if total > 200 {
            return Err("SB exact-table budget");
        }
        for i in 0..4 {
            if sum > 2 {
                fs[i] += v[i];
            }
            if sum > 0 {
                sor[i] += v[i];
            }
        }
    }
    if !found {
        return Ok(None);
    }
    let choose = |n: u32, k: u32| -> f64 {
        (1..=k.min(n - k))
            .map(|i| f64::from(n + 1 - i).ln() - f64::from(i).ln())
            .sum()
    };
    let [a, b, c, d] = fs;
    let m = a + b;
    let n = c + d;
    let k = a + c;
    let prob = |x: u32| choose(m, x) + choose(n, k - x) - choose(m + n, k);
    let lo = k.saturating_sub(n);
    let hi = k.min(m);
    let p = if lo == hi {
        1.0
    } else {
        (lo..=hi)
            .map(prob)
            .filter(|v| *v <= prob(a) * (1.0 - 1e-6))
            .map(f64::exp)
            .sum::<f64>()
            .min(1.0)
    };
    let fs = (-10.0 * p.max(1e-320).log10()).max(0.0);
    let [a, b, c, d] = sor.map(|v| f64::from(v) + 1.0);
    let sor = ((a / b) * (d / c) + (b / a) * (c / d)).ln() + (a.min(b) / a.max(b)).ln()
        - (c.min(d) / c.max(d)).ln();
    Ok(Some((fs, sor)))
}
pub fn from_columns(columns: &[&str]) -> Result<Option<(f64, f64)>, &'static str> {
    if !(10..=12).contains(&columns.len()) {
        return Err("SB record columns");
    }
    let keys: Vec<_> = columns[8].split(':').collect();
    if keys.iter().filter(|&&k| k == "SB").count() > 1 {
        return Err("duplicate SB");
    }
    let idx = keys.iter().position(|&k| k == "SB");
    let samples = columns[9..]
        .iter()
        .map(|s| {
            let Some(i) = idx else {
                return Ok(None);
            };
            let Some(v) = s.split(':').nth(i) else {
                return Ok(None);
            };
            if v == "." {
                return Ok(None);
            }
            let values = v
                .split(',')
                .map(str::parse::<u32>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| "invalid SB integer")?;
            let arr: [u32; 4] = values.try_into().map_err(|_| "SB needs four counts")?;
            Ok(Some(arr))
        })
        .collect::<Result<Vec<_>, _>>()?;
    calculate(&samples)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn threshold_presence_and_budget() {
        assert_eq!(calculate(&[None]).unwrap(), None);
        let zero = calculate(&[Some([0; 4])]).unwrap().unwrap();
        assert_eq!(zero.0, 0.0);
        let two = calculate(&[Some([1, 0, 0, 1])]).unwrap().unwrap();
        assert_eq!(two.0, 0.0);
        assert_ne!(two.1, zero.1);
        assert!(calculate(&[Some([u32::MAX, 1, 0, 0])]).is_err());
        assert!(calculate(&[Some([201, 0, 0, 0])]).is_err());
    }
    #[test]
    fn malformed_counts() {
        for s in ["0/1:1,2,3", "0/1:-1,2,3,4", "0/1:1,2,3,4,5"] {
            assert!(from_columns(&["x", "1", ".", "A", "C", ".", ".", ".", "GT:SB", s]).is_err());
        }
    }
}
