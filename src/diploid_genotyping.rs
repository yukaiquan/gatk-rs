//! Single-sample biallelic diploid likelihood foundation, not a caller.
use crate::{
    assembly_paths::AssemblyPaths,
    candidate_events::{CandidateEvent, assembly_events},
};
#[derive(Debug)]
pub struct DiploidLikelihoods {
    pub allele_likelihoods: [Vec<f64>; 2],
    /// Canonical 0/0, 0/1, 1/1 order; unnormalized log10 likelihoods.
    pub log10_genotypes: [f64; 3],
    pub pl: [i32; 3],
    /// Original USE_PLS_TO_ASSIGN with a fresh no-call genotype lacking annotations.
    pub genotype: Option<[u8; 2]>,
}
pub(crate) fn approximate_sum(a: f64, b: f64) -> f64 {
    let (lo, hi) = if a > b { (b, a) } else { (a, b) };
    if lo == f64::NEG_INFINITY {
        return hi;
    }
    let diff = hi - lo;
    if diff >= 8.0 {
        return hi;
    }
    let index = (diff * 10000.0 + 0.5) as u32;
    hi + (1.0 + 10.0_f64.powf(-(index as f64) * 0.0001)).log10()
}
/// Explicit exhaustive disjoint mapping: each row belongs to allele 0 or 1.
/// Max marginalization, original quantized heterozygous sum, HTSJDK PL rounding.
pub fn marginalize_and_genotype(
    matrix: &[Vec<f64>],
    groups: &[u8],
) -> Result<DiploidLikelihoods, &'static str> {
    if matrix.len() < 2
        || matrix.len() > 256
        || matrix.len() != groups.len()
        || !groups.contains(&0)
        || !groups.contains(&1)
        || groups.iter().any(|&g| g > 1)
    {
        return Err("require 2..256 mapped haplotypes and both alleles");
    }
    let n = matrix[0].len();
    if n > 128
        || matrix.len() * n > 4096
        || matrix.iter().any(|r| {
            r.len() != n
                || r.iter()
                    .any(|&v| v.is_nan() || v > 0.0 || (v.is_finite() && v < -100_000_000.0))
        })
    {
        return Err(
            "require rectangular nonpositive matrix, finite range [-1e8,0] or -inf; <=128 reads/4096 entries",
        );
    }
    let mut allele_likelihoods = [vec![f64::NEG_INFINITY; n], vec![f64::NEG_INFINITY; n]];
    for (row, &g) in matrix.iter().zip(groups) {
        for (j, &v) in row.iter().enumerate() {
            allele_likelihoods[g as usize][j] = allele_likelihoods[g as usize][j].max(v);
        }
    }
    if (0..n).any(|j| {
        allele_likelihoods[0][j] == f64::NEG_INFINITY
            && allele_likelihoods[1][j] == f64::NEG_INFINITY
    }) {
        return Err("read has no finite allele likelihood");
    }
    let mut gl = [0.0; 3];
    for j in 0..n {
        gl[0] += allele_likelihoods[0][j];
        gl[1] += approximate_sum(allele_likelihoods[0][j], allele_likelihoods[1][j]);
        gl[2] += allele_likelihoods[1][j];
    }
    gl[1] -= n as f64 * 2.0_f64.log10();
    let mut best = 0;
    for i in 1..3 {
        if gl[i] > gl[best] {
            best = i;
        }
    }
    let pl = gl.map(|v| (-10.0 * (v - gl[best])).min(i32::MAX as f64).round() as i32);
    let other = (0..3)
        .filter(|&i| i != best)
        .map(|i| gl[i])
        .fold(f64::NEG_INFINITY, f64::max);
    let genotype = if best == 0 && -(gl[best] - other) > -0.1 {
        None
    } else {
        Some([[0, 0], [0, 1], [1, 1]][best])
    };
    Ok(DiploidLikelihoods {
        allele_likelihoods,
        log10_genotypes: gl,
        pl,
        genotype,
    })
}
/// Original best-genotype GQ before VCF serialization capping and informative AD.
/// Only for likelihoods returned by `marginalize_and_genotype`; no-call AD is absent.
#[derive(Debug, PartialEq, Eq)]
pub struct SiteAnnotations {
    pub gq: i32,
    pub allele_depths: Option<[usize; 2]>,
}
pub fn annotate_biallelic(
    likelihoods: &DiploidLikelihoods,
) -> Result<SiteAnnotations, &'static str> {
    let mut sorted = likelihoods.log10_genotypes;
    if sorted.iter().any(|x| x.is_nan() || *x == f64::INFINITY) {
        return Err("invalid genotype likelihoods for annotations");
    }
    sorted.sort_by(|a, b| b.total_cmp(a));
    let phred = 10.0 * (sorted[0] - sorted[1]);
    if !phred.is_finite() || phred.round() > i32::MAX as f64 {
        return Err("GQ outside supported finite integer range");
    }
    let gq = phred.round() as i32;
    let m = &likelihoods.allele_likelihoods;
    if m[0].len() != m[1].len() || m[0].len() > 128 {
        return Err("invalid annotation matrix");
    }
    let mut depths = [0; 2];
    for (&a, &b) in m[0].iter().zip(&m[1]) {
        if a.is_nan()
            || b.is_nan()
            || a > 0.0
            || b > 0.0
            || (a == f64::NEG_INFINITY && b == f64::NEG_INFINITY)
        {
            return Err("invalid annotation allele likelihood");
        }
        if a - b > 0.2 {
            depths[0] += 1;
        } else if b - a > 0.2 {
            depths[1] += 1;
        }
    }
    Ok(SiteAnnotations {
        gq,
        allele_depths: likelihoods.genotype.map(|_| depths),
    })
}
#[derive(Debug)]
pub struct CandidateGenotype {
    pub event: CandidateEvent,
    pub haplotype_alleles: Vec<u8>,
    pub likelihoods: DiploidLikelihoods,
}
/// Strict isolated-site bridge: every haplotype is reference or carries exactly
/// the same single event. Multiple sites, overlapping/other alleles are rejected.
pub fn genotype_site(
    assembly: &AssemblyPaths,
    matrix: &[Vec<f64>],
    contig: &str,
    start: u32,
) -> Result<CandidateGenotype, &'static str> {
    if matrix.len() != assembly.candidates.len() {
        return Err("candidate/matrix row mismatch");
    }
    if !assembly
        .candidates
        .iter()
        .any(|c| c.bases == assembly.graph.reference_bases)
    {
        return Err("reference candidate required");
    }
    let events = assembly_events(contig, start, assembly)?;
    let event = events
        .iter()
        .find_map(|e| e.first())
        .ok_or("no alternate candidate event")?
        .clone();
    let mut groups = vec![];
    for e in events {
        if e.is_empty() {
            groups.push(0);
        } else if e.len() == 1 && e[0] == event {
            groups.push(1);
        } else {
            return Err("only one isolated biallelic event across all candidates supported");
        }
    }
    let likelihoods = marginalize_and_genotype(matrix, &groups)?;
    Ok(CandidateGenotype {
        event,
        haplotype_alleles: groups,
        likelihoods,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn annotation_information_boundary_and_no_call() {
        let l = marginalize_and_genotype(&[vec![0., -0.2, -0.201], vec![-0.2, 0., 0.]], &[0, 1])
            .unwrap();
        let a = annotate_biallelic(&l).unwrap();
        assert_eq!(a.allele_depths, Some([0, 1]));
        let tied = marginalize_and_genotype(&[vec![-1.], vec![-1.]], &[0, 1]).unwrap();
        assert_eq!(
            annotate_biallelic(&tied).unwrap(),
            SiteAnnotations {
                gq: 0,
                allele_depths: None
            }
        );
    }
    #[test]
    fn max_not_sum_and_ties() {
        let r =
            marginalize_and_genotype(&[vec![-1.0], vec![-2.0], vec![-1.0]], &[0, 0, 1]).unwrap();
        assert_eq!(r.allele_likelihoods, [vec![-1.0], vec![-1.0]]);
        assert_eq!(r.pl, [0, 0, 0]);
        assert_eq!(r.genotype, None);
    }
    #[test]
    fn balanced_and_missing() {
        let r = marginalize_and_genotype(&[vec![-1.0, -10.0], vec![-10.0, -1.0]], &[0, 1]).unwrap();
        assert_eq!(r.genotype, Some([0, 1]));
        assert_eq!(
            marginalize_and_genotype(&[vec![], vec![]], &[0, 1])
                .unwrap()
                .genotype,
            None
        );
        assert!(
            marginalize_and_genotype(&[vec![f64::NEG_INFINITY], vec![f64::NEG_INFINITY]], &[0, 1])
                .is_err()
        );
    }
    #[test]
    fn pl_below_half_does_not_round_up() {
        let r =
            marginalize_and_genotype(&[vec![-0.049999999999999996], vec![0.0]], &[0, 1]).unwrap();
        assert_eq!(r.pl, [0, 0, 0]);
        assert_eq!(r.genotype, Some([1, 1]));
    }
    #[test]
    fn reject_multiple_sites_and_alternate_alleles() {
        use crate::assembly_paths::{CandidatePath, prune_and_extract};
        let mut a = prune_and_extract(2, b"ACGT", &[], 0).unwrap();
        a.candidates.push(CandidatePath {
            bases: b"AGAT".to_vec(),
            score: -1.0,
        });
        let error = "only one isolated biallelic event across all candidates supported";
        assert_eq!(
            genotype_site(&a, &[vec![-1.0], vec![-2.0]], "syn", 101).unwrap_err(),
            error
        );
        a.candidates[1].bases = b"AGGT".to_vec();
        a.candidates.push(CandidatePath {
            bases: b"ATGT".to_vec(),
            score: -1.0,
        });
        assert_eq!(
            genotype_site(&a, &[vec![-1.0], vec![-2.0], vec![-3.0]], "syn", 101).unwrap_err(),
            error
        );
    }
}
