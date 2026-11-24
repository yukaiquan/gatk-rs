//! Bounded two-real-allele NON_REF augmentation; no gVCF writer or annotations.
//! GATK 4.7.0.0 AlleleLikelihoods/GenotypeLikelihoodCalculator semantics.
#[derive(Debug)]
pub struct NonRefLikelihoods {
    pub nonref: Vec<f64>,
    pub pl: [i32; 6],
    pub genotype: Option<[u8; 2]>,
    pub gq: i32,
    pub ad: Option<[usize; 3]>,
    /// Matrix evidence count, not a substitute for general locus-specific BAM DP.
    pub evidence_count: usize,
}
pub fn from_biallelic(matrix: &[Vec<f64>; 2]) -> Result<NonRefLikelihoods, &'static str> {
    let n = matrix[0].len();
    if n == 0
        || n > 128
        || matrix[1].len() != n
        || matrix
            .iter()
            .flatten()
            .any(|v| !v.is_finite() || *v > 0.0 || *v < -1e4)
    {
        return Err("two finite real-allele rows, 1..128 reads required");
    }
    // Median of likelihoods strictly worse than the best. With two concrete
    // alleles this is their minimum; an exact tie uses their shared likelihood.
    let nonref: Vec<_> = matrix[0]
        .iter()
        .zip(&matrix[1])
        .map(|(a, b)| a.min(*b))
        .collect();
    let rows = [&matrix[0], &matrix[1], &nonref];
    let pairs = [[0, 0], [0, 1], [1, 1], [0, 2], [1, 2], [2, 2]];
    let mut gl = [0.0; 6];
    for (k, [a, b]) in pairs.iter().copied().enumerate() {
        for i in 0..n {
            gl[k] += if a == b {
                rows[a][i]
            } else {
                crate::diploid_genotyping::approximate_sum(rows[a][i], rows[b][i])
            };
        }
        if a != b {
            gl[k] -= n as f64 * 2f64.log10();
        }
    }
    let best = (0..6)
        .max_by(|&a, &b| gl[a].total_cmp(&gl[b]).then_with(|| b.cmp(&a)))
        .unwrap();
    let pl = gl.map(|v| (-10.0 * (v - gl[best])).round().min(i32::MAX as f64) as i32);
    let second = (0..6)
        .filter(|&i| i != best)
        .map(|i| gl[i])
        .fold(f64::NEG_INFINITY, f64::max);
    let gq = (10.0 * (gl[best] - second)).round() as i32;
    let genotype = if best == 0 && gl[best] - second < 0.1 {
        None
    } else {
        Some(pairs[best].map(|x| x as u8))
    };
    let mut ad = [0; 3];
    for i in 0..n {
        let diff = matrix[0][i] - matrix[1][i];
        if diff > 0.2 {
            ad[0] += 1;
        } else if diff < -0.2 {
            ad[1] += 1;
        }
    }
    Ok(NonRefLikelihoods {
        nonref,
        pl,
        genotype,
        gq,
        ad: genotype.map(|_| ad),
        evidence_count: n,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_invented_evidence_and_invalid_input() {
        let x = from_biallelic(&[vec![-1.0; 2], vec![-1.0; 2]]).unwrap();
        assert_eq!(x.pl, [0; 6]);
        assert_eq!(x.nonref, vec![-1.0; 2]);
        assert_eq!(x.genotype, None);
        assert_eq!(x.ad, None);
        assert!(from_biallelic(&[vec![f64::NAN], vec![0.0]]).is_err());
        assert!(from_biallelic(&[vec![0.0], vec![]]).is_err());
    }
    #[test]
    fn permutation_and_direction() {
        let a = vec![0.0, 0.0, -4.0];
        let b = vec![-4.0, -4.0, 0.0];
        let x = from_biallelic(&[a.clone(), b.clone()]).unwrap();
        let y = from_biallelic(&[b, a]).unwrap();
        assert_eq!(y.pl, [x.pl[2], x.pl[1], x.pl[0], x.pl[4], x.pl[3], x.pl[5]]);
        assert_eq!(x.ad, Some([2, 1, 0]));
    }
}
