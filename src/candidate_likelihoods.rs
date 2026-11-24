//! Bounded assembly candidates x explicitly prepared reads, exact-log PairHMM.
//! Raw likelihoods only: no caller normalization, filtering or genotyping.
use crate::{
    assembly_paths::{AssemblyPaths, prune_and_extract},
    pairhmm::{self, ReadQualities},
};
#[derive(Clone)]
pub struct PreparedRead {
    pub bases: Vec<u8>,
    pub base_qualities: Vec<u8>,
    pub insertion_open: Vec<u8>,
    pub deletion_open: Vec<u8>,
    pub gap_continuation: Vec<u8>,
}
#[derive(Debug)]
pub struct CandidateLikelihoods {
    pub assembly: AssemblyPaths,
    /// Candidate-major log10 P(read | candidate); columns retain input read order.
    pub log10_likelihoods: Vec<Vec<f64>>,
    pub read_count: usize,
    pub evaluated_cells: usize,
}
/// Threads/prunes/extracts the supported DAG, validates every matrix dimension
/// and prepared read before PairHMM work, then evaluates all pairs without truncation.
/// Assembly sequence segments and prepared scoring reads are separate explicit inputs.
pub fn assemble_and_score(
    k: usize,
    reference: &[u8],
    assembly_reads: &[Vec<u8>],
    threshold: u32,
    reads: &[PreparedRead],
) -> Result<CandidateLikelihoods, String> {
    assemble_score_mode(k, reference, assembly_reads, threshold, reads, false)
}
pub(crate) fn assemble_and_score_tails(
    k: usize,
    reference: &[u8],
    assembly_reads: &[Vec<u8>],
    threshold: u32,
    reads: &[PreparedRead],
) -> Result<CandidateLikelihoods, String> {
    assemble_score_mode(k, reference, assembly_reads, threshold, reads, true)
}
fn assemble_score_mode(
    k: usize,
    reference: &[u8],
    assembly_reads: &[Vec<u8>],
    threshold: u32,
    reads: &[PreparedRead],
    tails: bool,
) -> Result<CandidateLikelihoods, String> {
    if reads.is_empty() || reads.len() > 128 {
        return Err("require 1..128 prepared scoring reads".into());
    }
    for read in reads {
        if read.bases.is_empty()
            || read.bases.len() > pairhmm::MAX_SEQUENCE_LENGTH
            || read.bases.iter().any(|b| !b"ACGTN".contains(b))
        {
            return Err("prepared read must be 1..4096 uppercase ACGTN bases".into());
        }
        let arrays = [
            &read.base_qualities,
            &read.insertion_open,
            &read.deletion_open,
            &read.gap_continuation,
        ];
        if arrays.iter().any(|a| a.len() != read.bases.len())
            || read.base_qualities.contains(&255)
            || arrays[1..].iter().any(|a| a.iter().any(|&q| q > 127))
        {
            return Err(
                "prepared quality lengths/ranges invalid; base 0..254, gap 0..127 required".into(),
            );
        }
    }
    let assembly = if tails {
        crate::assembly_paths::prune_recover_tails_and_extract(
            k,
            reference,
            assembly_reads,
            threshold,
        )
    } else {
        prune_and_extract(k, reference, assembly_reads, threshold)
    }
    .map_err(str::to_string)?;
    if assembly.candidates.len() * reads.len() > 4096 {
        return Err("matrix exceeds 4096 pairs".into());
    }
    let mut cells = 0usize;
    for candidate in &assembly.candidates {
        if candidate.bases.len() > pairhmm::MAX_SEQUENCE_LENGTH {
            return Err("candidate exceeds PairHMM sequence limit".into());
        }
        for read in reads {
            let pair = candidate.bases.len() * read.bases.len();
            if pair > pairhmm::MAX_CELLS {
                return Err("matrix pair exceeds PairHMM cell budget".into());
            }
            cells += pair;
            if cells > 20_000_000 {
                return Err("matrix exceeds 20 million cells".into());
            }
        }
    }
    let mut log10_likelihoods = Vec::with_capacity(assembly.candidates.len());
    for candidate in &assembly.candidates {
        let mut row = Vec::with_capacity(reads.len());
        for read in reads {
            row.push(
                pairhmm::log10_likelihood(
                    &candidate.bases,
                    &read.bases,
                    ReadQualities {
                        bases: &read.base_qualities,
                        insertion_open: &read.insertion_open,
                        deletion_open: &read.deletion_open,
                        gap_continuation: &read.gap_continuation,
                    },
                )
                .map_err(|e| e.to_string())?,
            );
        }
        log10_likelihoods.push(row);
    }
    Ok(CandidateLikelihoods {
        assembly,
        log10_likelihoods,
        read_count: reads.len(),
        evaluated_cells: cells,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    fn read(b: &[u8]) -> PreparedRead {
        PreparedRead {
            bases: b.to_vec(),
            base_qualities: vec![30; b.len()],
            insertion_open: vec![40; b.len()],
            deletion_open: vec![40; b.len()],
            gap_continuation: vec![10; b.len()],
        }
    }
    #[test]
    fn duplicates_and_graph_support_do_not_modify_raw_likelihoods() {
        let reads = [read(b"AACG"), read(b"AACG")];
        let a = assemble_and_score(3, b"AACGTTGC", &[b"AACATTGC".to_vec()], 0, &reads).unwrap();
        let b = assemble_and_score(
            3,
            b"AACGTTGC",
            &[b"AACATTGC".to_vec(), b"AACATTGC".to_vec()],
            0,
            &reads,
        )
        .unwrap();
        assert_eq!(a.read_count, 2);
        for (candidate, row) in a.assembly.candidates.iter().zip(&a.log10_likelihoods) {
            let j = b
                .assembly
                .candidates
                .iter()
                .position(|c| c.bases == candidate.bases)
                .unwrap();
            assert_eq!(row, &b.log10_likelihoods[j]);
            assert_eq!(row[0], row[1]);
        }
    }
    #[test]
    fn missing_and_invalid_prepared_reads_rejected() {
        assert!(assemble_and_score(3, b"AACGT", &[], 2, &[]).is_err());
        let mut bad = read(b"AC");
        bad.base_qualities[0] = 255;
        assert!(assemble_and_score(3, b"AACGT", &[], 2, &[bad]).is_err());
    }
}
