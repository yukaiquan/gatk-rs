//! Limited ordinary QD/MQ finalization; GATK 4.7.0.0 sources in DEPTH-ANNOTATIONS.md.
//! No high-QD RNG, legacy raw MQ, missing AD, or read-likelihood fallback.
#[derive(Clone, Copy)]
pub struct Sample<'a> {
    pub gt: &'a str,
    pub ad: [u32; 2],
}

/// Only called evidence is passed; a missing sample is not replaced with AD.
#[allow(dead_code)]
pub fn raw_qd_single(qual: f64, sample: &Sample<'_>) -> Result<f64, &'static str> {
    raw_qd_samples(qual, std::slice::from_ref(sample))
}
pub fn raw_qd(qual: f64, samples: &[Sample<'_>; 2]) -> Result<f64, &'static str> {
    raw_qd_samples(qual, samples)
}
pub fn raw_qd_three(qual: f64, samples: &[Sample<'_>; 3]) -> Result<f64, &'static str> {
    raw_qd_samples(qual, samples)
}
pub fn raw_qd_cohort(qual: f64, samples: &[Sample<'_>]) -> Result<f64, &'static str> {
    if !(4..=5).contains(&samples.len()) {
        return Err("QD cohort requires four or five samples");
    }
    raw_qd_samples(qual, samples)
}
pub fn qd_cohort(qual: f64, samples: &[Sample<'_>]) -> Result<String, &'static str> {
    let value = raw_qd_cohort(qual, samples)?;
    if value >= 35.0 {
        return Err("QD >=35 requires unimplemented shared RNG; refusing output");
    }
    decimal_two(value)
}
/// Internal artificial single-SNP diagnostics; no high-QD random branch.
#[allow(dead_code)]
pub fn qd_artificial(qual: f64, samples: &[Sample<'_>]) -> Result<String, &'static str> {
    if ![6, 12, 32].contains(&samples.len()) {
        return Err("artificial sample count");
    }
    let qd = raw_qd_artificial(qual, samples)?;
    if qd >= 35.0 {
        return Err("artificial high QD unsupported");
    }
    decimal_two(qd)
}
/// Internal annotated artificial profile only; no admission decision here.
pub fn raw_qd_artificial(qual: f64, samples: &[Sample<'_>]) -> Result<f64, &'static str> {
    if ![6, 12, 32].contains(&samples.len()) {
        return Err("artificial sample count");
    }
    raw_qd_samples(qual, samples)
}
/// Called samples only, from the independently validated bounded remote profile.
pub fn qd_remote(qual: f64, samples: &[Sample<'_>]) -> Result<String, &'static str> {
    if !(2..=12).contains(&samples.len()) {
        return Err("remote QD called-sample budget");
    }
    let value = raw_qd_samples(qual, samples)?;
    if value >= 35.0 {
        return Err("remote high QD requires unsupported RNG");
    }
    decimal_two(value)
}
fn raw_qd_samples(qual: f64, samples: &[Sample<'_>]) -> Result<f64, &'static str> {
    if !qual.is_finite() || qual < 0.0 {
        return Err("finite nonnegative QUAL required for QD");
    }
    let (mut depth, mut restricted) = (0_u32, 0_u32);
    for s in samples {
        if !matches!(s.gt, "0/0" | "0/1" | "1/1") {
            return Err("QD requires called diploid genotypes");
        }
        let total = s.ad[0].checked_add(s.ad[1]).ok_or("QD depth overflow")?;
        if !(1..=200).contains(&total) {
            return Err("QD requires positive AD sum <=200");
        }
        if s.gt == "0/0" {
            continue;
        }
        depth += total;
        if s.ad[1] > 1 {
            restricted += total;
        }
    }
    let denominator = if restricted > 0 { restricted } else { depth };
    if denominator == 0 {
        return Err("QD requires variant depth");
    }
    Ok(qual / f64::from(denominator))
}

pub fn qd(qual: f64, samples: &[Sample<'_>; 2]) -> Result<String, &'static str> {
    let value = raw_qd(qual, samples)?;
    if value >= 35.0 {
        return Err("QD >=35 requires unimplemented shared RNG; refusing output");
    }
    decimal_two(value)
}

pub fn qd_three(qual: f64, samples: &[Sample<'_>; 3]) -> Result<String, &'static str> {
    let value = raw_qd_three(qual, samples)?;
    if value >= 35.0 {
        return Err("QD >=35 requires unimplemented shared RNG; refusing output");
    }
    decimal_two(value)
}

pub fn mq(raw: &str) -> Result<String, &'static str> {
    let (sum, count) = raw.split_once(',').ok_or("MQ requires raw sum,count")?;
    let sum: u32 = sum.parse().map_err(|_| "invalid raw MQ sum")?;
    let count: u32 = count.parse().map_err(|_| "invalid raw MQ count")?;
    // Inherit native input budget, then refuse impossible MAPQ moments (255 means unavailable).
    if sum > 1_000_000 || !(1..=200).contains(&count) || sum > count * 254 * 254 {
        return Err("unsupported raw MQ moments");
    }
    decimal_two((f64::from(sum) / f64::from(count)).sqrt())
}

// Java Formatter rounds decimal digits half-up. Rust's binary fixed formatter
// differs at e.g. 1.005. Only finite nonnegative bounded annotation values enter.
pub(crate) fn decimal_two(value: f64) -> Result<String, &'static str> {
    if !value.is_finite() || !(0.0..=254.0).contains(&value) {
        return Err("annotation formatting bounds");
    }
    let text = if value == 0.0 {
        "0".to_string()
    } else {
        value.to_string()
    };
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let whole: u32 = whole
        .parse()
        .map_err(|_| "decimal formatting unavailable")?;
    let digit = |i| fraction.as_bytes().get(i).copied().unwrap_or(b'0') - b'0';
    let cents =
        whole * 100 + u32::from(digit(0)) * 10 + u32::from(digit(1)) + u32::from(digit(2) >= 5);
    Ok(format!("{}.{:02}", cents / 100, cents % 100))
}

/// Pinned VCF QUAL decimal spelling for the new confident cohort slice only.
pub fn cohort_qual(value: f64) -> Result<String, &'static str> {
    if !value.is_finite() || !(30.0..=100000.0).contains(&value) {
        return Err("cohort QUAL formatting bounds");
    }
    let text = value.to_string();
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let whole: u64 = whole
        .parse()
        .map_err(|_| "cohort QUAL decimal conversion")?;
    let digit = |i| fraction.as_bytes().get(i).copied().unwrap_or(b'0') - b'0';
    let cents =
        whole * 100 + u64::from(digit(0)) * 10 + u64::from(digit(1)) + u64::from(digit(2) >= 5);
    if cents.is_multiple_of(100) {
        Ok((cents / 100).to_string())
    } else {
        Ok(format!("{}.{:02}", cents / 100, cents % 100))
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn remote_qd_uses_called_variant_depth_and_rejects_rng() {
        let mut evidence = vec![
            super::Sample {
                gt: "0/0",
                ad: [20, 0]
            };
            9
        ];
        evidence[0] = super::Sample {
            gt: "0/1",
            ad: [10, 10],
        };
        assert_eq!(super::qd_remote(200.0, &evidence).unwrap(), "10.00");
        assert!(super::qd_remote(700.0, &evidence).is_err());
        evidence[1].gt = "./.";
        assert!(super::qd_remote(200.0, &evidence).is_err());
    }

    use super::*;
    #[test]
    fn depth_selection_and_high_qd_guard() {
        let mut s = [
            Sample {
                gt: "0/1",
                ad: [9, 1],
            },
            Sample {
                gt: "0/1",
                ad: [8, 2],
            },
        ];
        assert_eq!(qd(100.0, &s).unwrap(), "10.00");
        s[1].ad = [9, 1];
        assert_eq!(qd(100.0, &s).unwrap(), "5.00");
        s[1].gt = "0/0";
        assert_eq!(qd(349.9, &s).unwrap(), "34.99");
        assert!(qd(350.0, &s).is_err());
        assert!(qd(450.0, &s).is_err());
        assert!(qd(f64::NAN, &s).is_err());
        s[0].gt = "./.";
        assert!(qd(100.0, &s).is_err());
    }
    #[test]
    fn raw_moments_only() {
        assert_eq!(decimal_two(1.005).unwrap(), "1.01");
        assert_eq!(decimal_two(2.675).unwrap(), "2.68");
        assert_eq!(decimal_two(34.995).unwrap(), "35.00");
        assert_eq!(mq("62400,24").unwrap(), "50.99");
        assert_eq!(mq("1,64").unwrap(), "0.13");
        for raw in ["0,0", "-1,24", "1,1,1", "1000001,24", "64517,1", "12,201"] {
            assert!(mq(raw).is_err());
        }
    }
}
