//! Bounded SNP event grouping using complete regional haplotype likelihood rows.
use crate::{
    assembly_paths::AssemblyPaths,
    candidate_events::assembly_events,
    diploid_genotyping::{CandidateGenotype, marginalize_and_genotype},
};
use std::collections::{BTreeMap, BTreeSet};
/// EventMap maxMnpDistance=0, biallelic SNP-only subset of original allele mapping.
/// Every position reuses the SAME full haplotype likelihood matrix; no pileup guesses.
/// Does not implement phasing, emission thresholds or site-specific evidence selection.
pub fn genotype_snps(
    assembly: &AssemblyPaths,
    matrix: &[Vec<f64>],
    contig: &str,
    start: u32,
) -> Result<Vec<CandidateGenotype>, &'static str> {
    if matrix.len() != assembly.candidates.len()
        || !assembly
            .candidates
            .iter()
            .any(|c| c.bases == assembly.graph.reference_bases)
    {
        return Err("matching haplotype matrix and reference candidate required");
    }
    let mut unique = BTreeSet::new();
    if assembly
        .candidates
        .iter()
        .any(|c| c.bases.len() != assembly.graph.reference_bases.len() || !unique.insert(&c.bases))
    {
        return Err("unique full-span equal-length haplotypes required");
    }
    let events = assembly_events(contig, start, assembly)?;
    let mut sites = BTreeMap::new();
    for hap in &events {
        let mut positions = BTreeSet::new();
        for e in hap {
            if e.start != e.end
                || e.reference.len() != 1
                || e.alternate.len() != 1
                || !b"ACGT".contains(&e.reference[0])
                || !b"ACGT".contains(&e.alternate[0])
                || !positions.insert(e.start)
            {
                return Err("only distinct unambiguous SNP events supported");
            }
            if sites
                .insert(e.start, e.clone())
                .is_some_and(|old| old != *e)
            {
                return Err("multiple alternate alleles at one site unsupported");
            }
        }
    }
    if sites.is_empty() || sites.len() > 16 {
        return Err("require 1..16 distinct SNP sites");
    }
    let mut result = Vec::new();
    for (_, event) in sites {
        let groups: Vec<_> = events
            .iter()
            .map(|hap| u8::from(hap.iter().any(|e| e == &event)))
            .collect();
        let likelihoods = marginalize_and_genotype(matrix, &groups)?;
        result.push(CandidateGenotype {
            event,
            haplotype_alleles: groups,
            likelihoods,
        });
    }
    Ok(result)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly_paths::{CandidatePath, prune_and_extract};
    #[test]
    fn cis_and_trans_use_full_haplotype_rows() {
        let mut a = prune_and_extract(7, b"AACGTTGCACTGATCGATGCTACGA", &[], 0).unwrap();
        let mut x = a.graph.reference_bases.clone();
        x[10] = b'A';
        let mut y = a.graph.reference_bases.clone();
        y[15] = b'C';
        a.candidates.push(CandidatePath {
            bases: x.clone(),
            score: 0.,
        });
        a.candidates.push(CandidatePath {
            bases: y,
            score: 0.,
        });
        let m = vec![vec![-9., -9.], vec![-1., -8.], vec![-7., -2.]];
        let g = genotype_snps(&a, &m, "syn", 101).unwrap();
        assert_eq!(g.len(), 2);
        assert_eq!(g[0].haplotype_alleles, vec![0, 1, 0]);
        assert_eq!(g[1].haplotype_alleles, vec![0, 0, 1]);
        assert_eq!(
            g[0].likelihoods.allele_likelihoods,
            [vec![-7., -2.], vec![-1., -8.]]
        );
        x[15] = b'C';
        a.candidates.truncate(1);
        a.candidates.push(CandidatePath {
            bases: x,
            score: 0.,
        });
        let g = genotype_snps(&a, &m[..2], "syn", 101).unwrap();
        assert_eq!(g[0].haplotype_alleles, g[1].haplotype_alleles);
        assert_eq!(g[0].likelihoods.pl, g[1].likelihoods.pl);
    }
}
