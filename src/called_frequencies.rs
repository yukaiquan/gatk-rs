//! Bounded final-call allele frequencies. GATK 4.7.0.0 GenotypingEngine
//! calculateMLEAlleleFrequencies (Apache-2.0): count called alleles, cap at one.
//! Missing alleles do not count; a called spanning-deletion index does.
pub fn calculate(mle: &[u32], gt: &[Vec<Option<usize>>]) -> Result<(u32, Vec<f64>), &'static str> {
    if mle.is_empty() || mle.len() > 2 || gt.is_empty() || gt.len() > 3 {
        return Err("frequency shape budget");
    }
    let mut an = 0u32;
    for sample in gt {
        if !matches!(sample.len(), 2 | 4 | 6) {
            return Err("frequency ploidy budget");
        }
        for a in sample.iter().flatten() {
            if *a > mle.len() {
                return Err("frequency allele index");
            }
            an = an.checked_add(1).ok_or("frequency count overflow")?;
        }
    }
    if an == 0 {
        return Err("zero called-allele denominator not supported");
    }
    Ok((
        an,
        mle.iter()
            .map(|&c| (f64::from(c) / f64::from(an)).min(1.0))
            .collect(),
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_star_partial_and_caps() {
        let g = vec![
            vec![Some(0), Some(1)],
            vec![None; 4],
            vec![Some(0), Some(0), Some(0), Some(2), Some(2), Some(2)],
        ];
        assert_eq!(calculate(&[1, 3], &g).unwrap(), (8, vec![0.125, 0.375]));
        assert_eq!(
            calculate(&[9], &[vec![Some(0), None]]).unwrap(),
            (1, vec![1.0])
        );
        assert!(calculate(&[0], &[vec![None; 2]]).is_err());
        assert!(calculate(&[1], &[vec![Some(2); 2]]).is_err());
        assert!(calculate(&[1], &[vec![Some(0); 3]]).is_err());
    }
}
