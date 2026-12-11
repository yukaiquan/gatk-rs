//! Depth/AD subset of GATK 4.7.0.0 GenotypeGVCFsEngine.cleanupGenotypeAnnotations
//! (Apache-2.0). Existing AD is preserved; MIN_DP takes precedence over DP.
//! This does not infer allelic evidence or change GT/PL or file admission.
#[derive(Debug, PartialEq, Eq)]
pub struct Depths {
    pub dp: Option<u32>,
    pub ad: Option<Vec<u32>>,
}
pub fn cleanup(
    alleles: usize,
    variant: bool,
    ad: Option<&[u32]>,
    dp: Option<u32>,
    min_dp: Option<u32>,
) -> Result<Depths, &'static str> {
    if !(1..=4).contains(&alleles) || ad.is_some_and(|a| a.len() != alleles) {
        return Err("AD cardinality budget");
    }
    if ad
        .into_iter()
        .flatten()
        .copied()
        .chain(dp)
        .chain(min_dp)
        .any(|x| x > i32::MAX as u32)
    {
        return Err("depth integer budget");
    }
    let dp = min_dp.or(dp);
    let ad = match ad {
        Some(v) => Some(v.to_vec()),
        None if variant && dp.unwrap_or(0) > 0 => {
            let mut v = vec![0; alleles];
            v[0] = dp.unwrap();
            Some(v)
        }
        None => None,
    };
    Ok(Depths { dp, ad })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preserves_missing_and_existing_depths() {
        assert_eq!(
            cleanup(3, true, Some(&[7, 2, 1]), Some(10), Some(4)).unwrap(),
            Depths {
                dp: Some(4),
                ad: Some(vec![7, 2, 1])
            }
        );
        assert_eq!(
            cleanup(3, true, None, Some(10), None).unwrap().ad,
            Some(vec![10, 0, 0])
        );
        assert_eq!(cleanup(2, true, None, Some(10), Some(0)).unwrap().ad, None);
        assert_eq!(
            cleanup(2, true, None, None, None).unwrap(),
            Depths { dp: None, ad: None }
        );
        assert_eq!(cleanup(1, false, None, Some(10), None).unwrap().ad, None);
    }
    #[test]
    fn rejects_invalid_shapes_and_signed_integer_overflow() {
        assert!(cleanup(3, true, Some(&[1, 2]), Some(3), None).is_err());
        assert!(cleanup(5, true, None, Some(3), None).is_err());
        assert!(cleanup(2, true, None, Some(u32::MAX), None).is_err());
    }
}
