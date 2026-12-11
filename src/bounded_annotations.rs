//! Bounded developer annotations; pinned source/license references in FINAL-INFO.md.
//! These functions do not admit a broader caller profile.
pub fn vcf_double(value: f64) -> Result<String, &'static str> {
    if !value.is_finite() || value.abs() > 1000.0 {
        return Err("annotation numeric budget");
    }
    if value.abs() < 1e-20 {
        return Ok("0.00".into());
    }
    let text = value.abs().to_string();
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    if value >= 0.01 {
        let precision = if value < 1.0 { 3 } else { 2 };
        let scale = 10_u32.pow(precision);
        let mut rounded = whole
            .parse::<u32>()
            .map_err(|_| "annotation decimal conversion")?
            * scale;
        for i in 0..precision as usize {
            rounded += u32::from(fraction.as_bytes().get(i).copied().unwrap_or(b'0') - b'0')
                * 10_u32.pow(precision - 1 - i as u32);
        }
        if fraction
            .as_bytes()
            .get(precision as usize)
            .is_some_and(|&d| d >= b'5')
        {
            rounded += 1;
        }
        return Ok(format!(
            "{}.{:0width$}",
            rounded / scale,
            rounded % scale,
            width = precision as usize
        ));
    }
    // HTSJDK deliberately uses scientific notation for all negative values.
    let digits = format!("{whole}{fraction}");
    let first = digits
        .bytes()
        .position(|b| b != b'0')
        .ok_or("zero decimal conversion")?;
    let mut exponent = whole.len() as i32 - first as i32 - 1;
    let significant = &digits.as_bytes()[first..];
    let mut mantissa = 0_u32;
    for i in 0..4 {
        mantissa = mantissa * 10 + u32::from(significant.get(i).copied().unwrap_or(b'0') - b'0');
    }
    if significant.get(4).is_some_and(|&d| d >= b'5') {
        mantissa += 1;
    }
    if mantissa == 10000 {
        mantissa = 1000;
        exponent += 1;
    }
    let sign = if value < 0.0 { "-" } else { "" };
    Ok(format!(
        "{sign}{}.{:03}e{exponent:+03}",
        mantissa / 1000,
        mantissa % 1000
    ))
}

/// One called diploid sample; reuse the same normalized-PL inference.
pub fn excess_het_single(pl: &[u32; 3]) -> Result<String, &'static str> {
    excess_het_samples(std::slice::from_ref(pl))
}
/// Two called diploid samples, biallelic normalized PL. No pedigree/GQ-only path.
pub fn excess_het(pls: &[[u32; 3]; 2]) -> Result<String, &'static str> {
    excess_het_samples(pls)
}
/// Three called diploid samples; a separate bounded component, not general cohort support.
pub fn excess_het_three(pls: &[[u32; 3]; 3]) -> Result<String, &'static str> {
    excess_het_samples(pls)
}
/// Bounded four/five-sample component; no arbitrary cohort-size admission.
pub fn excess_het_cohort(pls: &[[u32; 3]]) -> Result<String, &'static str> {
    if !(4..=5).contains(&pls.len()) {
        return Err("ExcessHet cohort requires four or five samples");
    }
    excess_het_samples(pls)
}
/// Internal artificial single-SNP diagnostics only.
pub fn excess_het_artificial(pls: &[[u32; 3]]) -> Result<String, &'static str> {
    if ![6, 12, 32].contains(&pls.len()) {
        return Err("artificial sample count");
    }
    excess_het_samples(pls)
}
/// Called diploid evidence from the bounded remote-reference profile.
pub fn excess_het_remote(pls: &[[u32; 3]]) -> Result<String, &'static str> {
    if !(2..=12).contains(&pls.len()) {
        return Err("remote ExcessHet called-sample budget");
    }
    excess_het_samples(pls)
}
fn excess_het_samples(pls: &[[u32; 3]]) -> Result<String, &'static str> {
    let mut counts = [0_u32; 3];
    for pl in pls {
        if !pl.contains(&0) || pl.iter().any(|&p| p > 10000) {
            return Err("ExcessHet PL contract");
        }
        let weights = pl.map(|p| 10_f64.powf(-(f64::from(p)) / 10.0));
        let sum: f64 = weights.iter().sum();
        let p = weights.map(|w| w / sum);
        counts[0] += p[0].round() as u32;
        if p[0] != p[1] {
            counts[1] += p[1].round() as u32;
        }
        if p[2] != p[1] {
            counts[2] += p[2].round() as u32;
        }
    }
    let [r, h, a] = counts;
    let n = r + h + a;
    if n == 0 {
        return Ok("0.0000".into());
    }
    let rare = 2 * r.min(a) + h;
    let factorial = |k: u32| (1..=k).map(f64::from).product::<f64>();
    let (mut total, mut tail) = (0.0, 0.0);
    for het in 0..=rare.min(n) {
        if (rare - het) % 2 != 0 {
            continue;
        }
        let hom_rare = (rare - het) / 2;
        if het + hom_rare > n {
            continue;
        }
        let hom_common = n - het - hom_rare;
        let weight =
            2_f64.powi(het as i32) / (factorial(het) * factorial(hom_rare) * factorial(hom_common));
        total += weight;
        if het >= h {
            tail += weight;
        }
    }
    let score = (-10.0 * (tail / total).min(1.0).log10()).max(0.0);
    Ok(format!("{score:.4}"))
}

#[cfg(test)]
mod tests {
    #[test]
    fn remote_frequency_decimal_ties_follow_vcf_format() {
        assert_eq!(super::vcf_double(1.0 / 16.0).unwrap(), "0.063");
        assert_eq!(super::vcf_double(5.0 / 16.0).unwrap(), "0.313");
        assert_eq!(super::vcf_double(1.0 / 10.0).unwrap(), "0.100");
        assert_eq!(super::vcf_double(0.0).unwrap(), "0.00");
        assert_eq!(super::vcf_double(1.0).unwrap(), "1.00");
    }

    #[test]
    fn remote_excess_het_reuses_exact_counts_and_bounds() {
        let mut pls = vec![[0, 30, 300]; 9];
        pls[0] = [100, 0, 100];
        let result = super::excess_het_remote(&pls).unwrap();
        pls.reverse();
        assert_eq!(result, super::excess_het_remote(&pls).unwrap());
        assert_eq!(
            super::excess_het_remote(&pls[..5]).unwrap(),
            super::excess_het_cohort(&pls[..5]).unwrap()
        );
        assert!(super::excess_het_remote(&[[0, 30, 300]; 13]).is_err());
        assert!(super::excess_het_remote(&[[1, 30, 300]; 3]).is_err());
    }

    use super::*;
    #[test]
    fn formatting_branches() {
        for (x, want) in [
            (-1.275, "-1.275e+00"),
            (0.0, "0.00"),
            (1.375, "1.38"),
            (-9.9995, "-1.000e+01"),
            (0.9995, "1.000"),
            (1e-21, "0.00"),
        ] {
            assert_eq!(vcf_double(x).unwrap(), want);
        }
        assert!(vcf_double(f64::NAN).is_err());
        assert!(vcf_double(1001.0).is_err());
    }
    #[test]
    fn heterozygosity_is_recomputed() {
        assert_eq!(excess_het(&[[80, 0, 80], [0, 80, 160]]).unwrap(), "0.0000");
        assert_eq!(excess_het(&[[80, 0, 80]; 2]).unwrap(), "1.7609");
        assert_eq!(excess_het(&[[0; 3]; 2]).unwrap(), "0.0000");
    }
}

/// GATK 4.7.0.0 Utils.getMedianValue: upper middle, not an averaged median.
/// Bounded numeric aggregation only; does not expand any producer contract.
pub fn merged_median(values: &[f64]) -> Result<String, &'static str> {
    if values.is_empty()
        || values.len() > 32
        || values.iter().any(|x| !x.is_finite() || x.abs() > 1000.0)
    {
        return Err("annotation contributor budget/value");
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    vcf_double(sorted[sorted.len() / 2])
}
#[cfg(test)]
mod median_tests {
    use super::*;
    #[test]
    fn upper_middle_and_permutations() {
        for mut v in [
            vec![4.125, -1.275, 2.375],
            vec![4.125, -1.275, 2.375, 0.125, 3.125, 1.375],
        ] {
            for _ in 0..v.len() {
                assert_eq!(merged_median(&v).unwrap(), "2.38");
                v.rotate_left(1);
            }
            v.reverse();
            assert_eq!(merged_median(&v).unwrap(), "2.38");
        }
        assert_eq!(merged_median(&[-1.275]).unwrap(), "-1.275e+00");
        assert_eq!(merged_median(&[1.0, 3.0]).unwrap(), "3.00");
        for v in [
            vec![],
            vec![f64::NAN],
            vec![f64::INFINITY],
            vec![1001.0],
            vec![0.0; 33],
        ] {
            assert!(merged_median(&v).is_err());
        }
    }
}
