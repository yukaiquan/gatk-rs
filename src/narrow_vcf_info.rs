//! Two bounded INFO fields for the offline VCF example. No general INFO passthrough.
//! GATK 4.7.0.0 preserves input DP; RMSMappingQuality finalizes RAW_MQandDP.
pub fn finalize(info: &str) -> Result<(u32, f64), &'static str> {
    let mut fields = std::collections::BTreeMap::new();
    for item in info.split(';') {
        let (k, v) = item.split_once('=').ok_or("INFO key/value required")?;
        if fields.insert(k, v).is_some() {
            return Err("duplicate INFO key");
        }
    }
    let dp: u32 = fields
        .get("DP")
        .ok_or("missing INFO DP")?
        .parse()
        .map_err(|_| "invalid INFO DP")?;
    if dp == 0 || dp > i32::MAX as u32 {
        return Err("INFO DP budget");
    }
    let raw = fields.get("RAW_MQandDP").ok_or("missing raw MQ")?;
    let v = raw
        .split(',')
        .map(str::parse::<u64>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "invalid raw MQ")?;
    if v.len() != 2
        || v[1] == 0
        || v[1] > u64::from(dp)
        || v[0] > (1u64 << 53)
        || v[0] > v[1].checked_mul(254 * 254).ok_or("MQ overflow")?
    {
        return Err("raw MQ budget");
    }
    Ok((dp, (v[0] as f64 / v[1] as f64).sqrt()))
}
/// Preserve only named scalar rank sums for the validated polymorphic path.
/// No read-level recomputation or missing-value imputation is performed.
pub fn rank_sums(info: &str, retained_real_alleles: bool) -> Result<String, &'static str> {
    let mut fields = std::collections::BTreeMap::new();
    for item in info.split(';') {
        let (k, v) = item.split_once('=').ok_or("INFO key/value required")?;
        if fields.insert(k, v).is_some() {
            return Err("duplicate INFO key");
        }
    }
    let mut out = String::new();
    for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
        if let Some(&value) = fields.get(key) {
            if value == "." {
                continue;
            }
            if !retained_real_alleles {
                return Err("rank sum allele-subset boundary unverified");
            }
            if value.is_empty()
                || value.len() > 32
                || !value
                    .bytes()
                    .all(|b| b.is_ascii_digit() || b"+-.eE".contains(&b))
            {
                return Err("invalid rank sum scalar");
            }
            let number = value
                .parse::<f64>()
                .map_err(|_| "invalid rank sum number")?;
            if !number.is_finite() {
                return Err("nonfinite rank sum");
            }
            out.push_str(&format!(";{key}={value}"));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rank_sum_preservation_and_rejection() {
        assert_eq!(
            rank_sums(
                "ReadPosRankSum=-2.920e-01;MQRankSum=0.00;BaseQRankSum=1.25",
                true
            )
            .unwrap(),
            ";BaseQRankSum=1.25;MQRankSum=0.00;ReadPosRankSum=-2.920e-01"
        );
        assert_eq!(rank_sums("DP=3;MQRankSum=.", true).unwrap(), "");
        for v in ["NaN", "inf", "1,2", " 1", "1e999"] {
            assert!(rank_sums(&format!("MQRankSum={v}"), true).is_err());
        }
        assert!(rank_sums("MQRankSum=1;MQRankSum=2", true).is_err());
        assert!(rank_sums("MQRankSum=1", false).is_err());
    }
    #[test]
    fn checked_dp_and_mq() {
        assert_eq!(finalize("DP=60;RAW_MQandDP=108000,30").unwrap(), (60, 60.0));
        assert_eq!(finalize("DP=5;RAW_MQandDP=25,4").unwrap(), (5, 2.5));
        for x in [
            "DP=1;DP=2;RAW_MQandDP=1,1",
            "DP=1;RAW_MQandDP=1,0",
            "DP=1;RAW_MQandDP=-1,1",
            "DP=1;RAW_MQandDP=1,2",
            "DP=1",
            "DP=1;RAW_MQandDP=1,1,1",
        ] {
            assert!(finalize(x).is_err());
        }
    }
}
