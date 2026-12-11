//! Bounded 4/6-ploid SNP likelihood stage; original four-ploid wrapper retained.
//! Uses the existing discovered assembly/PairHMM evidence, never an oracle VCF.
use crate::{
    bounded_caller::{self, Config},
    nonref_likelihoods, poly_number_g,
};
#[derive(Debug, PartialEq)]
pub struct Call {
    pub pl: Vec<u32>,
    pub gt: Vec<usize>,
    pub gq: u32,
    pub ad: [usize; 3],
}
pub fn calculate(matrix: &[Vec<f64>; 2]) -> Result<Call, &'static str> {
    calculate_for_ploidy(matrix, 4)
}
pub fn calculate_for_ploidy(matrix: &[Vec<f64>; 2], ploidy: usize) -> Result<Call, &'static str> {
    if !matches!(ploidy, 4 | 6) {
        return Err("development ploidy must be 4 or 6");
    }
    // Reuse validated NON_REF construction and informative-read accounting. The
    // diploid GT/PL are deliberately not used for the tetraploid calculation.
    let validated = nonref_likelihoods::from_biallelic(matrix)?;
    let rows = [&matrix[0], &matrix[1], &validated.nonref];
    let width = poly_number_g::cardinality(ploidy, 3)?;
    let mut gl = vec![0.0; width];
    for (k, value) in gl.iter_mut().enumerate() {
        let gt = poly_number_g::genotype(ploidy, 3, k)?;
        let mut counts = [0usize; 3];
        for a in gt {
            counts[a] += 1;
        }
        for (i, _) in rows[0].iter().enumerate() {
            let mut sum = f64::NEG_INFINITY;
            for a in 0..3 {
                if counts[a] > 0 {
                    sum = crate::diploid_genotyping::approximate_sum(
                        sum,
                        rows[a][i] + (counts[a] as f64).log10(),
                    );
                }
            }
            *value += sum - (ploidy as f64).log10();
        }
    }
    let best = (0..width)
        .max_by(|&a, &b| gl[a].total_cmp(&gl[b]))
        .ok_or("empty likelihoods")?;
    if gl.iter().filter(|&&v| v == gl[best]).count() != 1 {
        return Err("polyploid ambiguous likelihoods unsupported");
    }
    let pl: Vec<u32> = gl
        .iter()
        .map(|v| (-10.0 * (v - gl[best])).round() as u32)
        .collect();
    let gq = pl
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != best)
        .map(|(_, v)| *v)
        .min()
        .unwrap()
        .min(99);
    let gt = poly_number_g::genotype(ploidy, 3, best)?;
    if gq < 2 || gt.contains(&2) {
        return Err("polyploid no-call/NON_REF assignment unsupported");
    }
    let mut ad = [0; 3];
    for (a, b) in matrix[0].iter().zip(&matrix[1]) {
        if a - b > 0.2 {
            ad[0] += 1
        } else if b - a > 0.2 {
            ad[1] += 1
        }
    }
    Ok(Call { pl, gt, gq, ad })
}
pub fn from_bam(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    let (_, sites) = bounded_caller::call_with_q20_q40_evidence(config)?;
    if sites.len() != 1 || sites[0].reference.len() != 1 || sites[0].alternate.len() != 1 {
        return Err("one discovered SNP required".into());
    }
    let s = &sites[0];
    let c = calculate(&s.matrix)?;
    Ok(format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        s.position,
        s.reference[0] as char,
        s.alternate[0] as char,
        c.gt.iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join("/"),
        c.gq,
        c.ad.iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(","),
        c.pl.iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn six_ploid_width_and_permutation() {
        let matrix = [
            vec![0., 0., 0., -4., -4., -4.],
            vec![-4., -4., -4., 0., 0., 0.],
        ];
        let c = calculate_for_ploidy(&matrix, 6).unwrap();
        let d = calculate_for_ploidy(&[matrix[1].clone(), matrix[0].clone()], 6).unwrap();
        assert_eq!(c.gt, vec![0, 0, 0, 1, 1, 1]);
        assert_eq!(c.pl.len(), 28);
        for (i, p) in c.pl.iter().enumerate() {
            let gt = poly_number_g::genotype(6, 3, i).unwrap();
            let swap: Vec<_> = gt.iter().map(|&a| if a < 2 { 1 - a } else { a }).collect();
            assert_eq!(*p, d.pl[poly_number_g::index(&swap, 3).unwrap()]);
        }
        assert!(calculate_for_ploidy(&matrix, 8).is_err());
        assert!(calculate_for_ploidy(&[vec![0.; 6], vec![0.; 6]], 6).is_err());
    }
    #[test]
    fn rejects_missing_ambiguous_and_retains_direction() {
        assert!(calculate(&[vec![], vec![]]).is_err());
        assert!(calculate(&[vec![0.0; 4], vec![0.0; 4]]).is_err());
        let a = vec![0., 0., -4., -4.];
        let b = vec![-4., -4., 0., 0.];
        let c = calculate(&[a.clone(), b.clone()]).unwrap();
        let d = calculate(&[b, a]).unwrap();
        assert_eq!(c.gt, vec![0, 0, 1, 1]);
        for (k, value) in c.pl.iter().enumerate() {
            let gt = poly_number_g::genotype(4, 3, k).unwrap();
            let swapped = gt
                .iter()
                .map(|&a| match a {
                    0 => 1,
                    1 => 0,
                    _ => 2,
                })
                .collect::<Vec<_>>();
            let j = poly_number_g::index(&swapped, 3).unwrap();
            assert_eq!(*value, d.pl[j]);
        }
        assert_eq!(c.pl.len(), 15);
        assert_eq!(c.ad, d.ad);
    }
}
