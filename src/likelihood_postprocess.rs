//! GATK-style likelihood flooring and non-dynamic fixed-error read filtering.
//! Not a probability-sum normalization or complete caller postprocessing.
use crate::candidate_likelihoods::CandidateLikelihoods;
#[derive(Clone, Copy)]
pub struct FixedPostprocess {
    pub log10_cap: f64,
    pub include_reference_in_best: bool,
    pub expected_error_rate: f64,
}
#[derive(Debug)]
pub struct ProcessedLikelihoods {
    /// All original columns after flooring, including subsequently rejected columns.
    pub normalized: Vec<Vec<f64>>,
    pub retained_indices: Vec<usize>,
    pub rejected_indices: Vec<usize>,
    pub filtered: Vec<Vec<f64>>,
}
pub fn normalize_and_filter(
    matrix: &[Vec<f64>],
    reference_index: usize,
    qualified_lengths: &[usize],
    policy: FixedPostprocess,
) -> Result<ProcessedLikelihoods, &'static str> {
    if matrix.is_empty()
        || matrix.len() > 256
        || reference_index >= matrix.len()
        || qualified_lengths.len() > 128
        || matrix.len() * qualified_lengths.len() > 4096
    {
        return Err("invalid matrix dimensions/reference index");
    }
    if !policy.log10_cap.is_sign_negative()
        || policy.log10_cap >= 0.0
        || policy.log10_cap.is_nan()
        || !policy.expected_error_rate.is_finite()
        || !(0.0..=1.0).contains(&policy.expected_error_rate)
    {
        return Err("negative cap (or -inf) and finite error rate 0..1 required");
    }
    if qualified_lengths.iter().any(|&n| n == 0 || n > 4096)
        || matrix
            .iter()
            .any(|r| r.len() != qualified_lengths.len() || r.iter().any(|v| v.is_nan() || *v > 0.0))
    {
        return Err("rectangular nonpositive log10 matrix and qualified lengths 1..4096 required");
    }
    let mut normalized = matrix.to_vec();
    if matrix.len() > 1 && policy.log10_cap != f64::NEG_INFINITY {
        for col in 0..qualified_lengths.len() {
            let best = matrix
                .iter()
                .enumerate()
                .filter(|(i, _)| policy.include_reference_in_best || *i != reference_index)
                .map(|(_, r)| r[col])
                .fold(f64::NEG_INFINITY, f64::max);
            let floor = best + policy.log10_cap;
            for row in &mut normalized {
                if row[col] < floor {
                    row[col] = floor;
                }
            }
        }
    }
    let mut retained_indices = vec![];
    let mut rejected_indices = vec![];
    for (col, &length) in qualified_lengths.iter().enumerate() {
        let best = normalized
            .iter()
            .map(|r| r[col])
            .fold(f64::NEG_INFINITY, f64::max);
        let threshold = (length as f64 * policy.expected_error_rate).ceil().min(2.0) * -4.0;
        if best < threshold {
            rejected_indices.push(col);
        } else {
            retained_indices.push(col);
        }
    }
    let filtered = normalized
        .iter()
        .map(|r| retained_indices.iter().map(|&i| r[i]).collect())
        .collect();
    Ok(ProcessedLikelihoods {
        normalized,
        retained_indices,
        rejected_indices,
        filtered,
    })
}
/// Resolves the reference by candidate sequence, never by graph-score row rank.
pub fn process_candidates(
    raw: &CandidateLikelihoods,
    qualified_lengths: &[usize],
    policy: FixedPostprocess,
) -> Result<ProcessedLikelihoods, &'static str> {
    if raw.read_count != qualified_lengths.len()
        || raw.assembly.candidates.len() != raw.log10_likelihoods.len()
    {
        return Err("candidate matrix metadata mismatch");
    }
    let refs: Vec<_> = raw
        .assembly
        .candidates
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (c.bases == raw.assembly.graph.reference_bases).then_some(i))
        .collect();
    if refs.len() != 1 {
        return Err("exactly one reference candidate required");
    }
    normalize_and_filter(&raw.log10_likelihoods, refs[0], qualified_lengths, policy)
}
/// Fixed ordinary GATK policy: Q45 mismapping floor, symmetric, error rate .02.
/// Reject rather than silently discard evidence in strict manifest-audited callers.
pub fn process_caller_fixed(
    raw: &CandidateLikelihoods,
    qualified_lengths: &[usize],
) -> Result<ProcessedLikelihoods, &'static str> {
    let result = process_candidates(
        raw,
        qualified_lengths,
        FixedPostprocess {
            log10_cap: -4.5,
            include_reference_in_best: true,
            expected_error_rate: 0.02,
        },
    )?;
    if !result.rejected_indices.is_empty() {
        return Err(
            "fixed caller policy would discard evidence; strict caller refuses partial evidence",
        );
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn p() -> FixedPostprocess {
        FixedPostprocess {
            log10_cap: -3.0,
            include_reference_in_best: true,
            expected_error_rate: 0.02,
        }
    }
    #[test]
    fn flooring_reference_policy_and_input_immutability() {
        let m = vec![vec![-10.0], vec![-1.0]];
        let a = normalize_and_filter(&m, 1, &[50], p()).unwrap();
        assert_eq!(a.normalized, vec![vec![-4.0], vec![-1.0]]);
        let mut q = p();
        q.include_reference_in_best = false;
        assert_eq!(normalize_and_filter(&m, 1, &[50], q).unwrap().normalized, m);
        assert_eq!(m[0][0], -10.0);
    }
    #[test]
    fn strict_filter_boundary_and_infinities() {
        let m = vec![vec![-4.0, -4.0001, -8.0, f64::NEG_INFINITY]];
        let a = normalize_and_filter(&m, 0, &[50, 50, 51, 100], p()).unwrap();
        assert_eq!(a.retained_indices, [0, 2]);
        assert_eq!(a.rejected_indices, [1, 3]);
        assert_eq!(a.normalized, m);
    }
    #[test]
    fn empty_columns_and_invalid_input() {
        assert!(
            normalize_and_filter(&[vec![]], 0, &[], p())
                .unwrap()
                .filtered[0]
                .is_empty()
        );
        assert!(normalize_and_filter(&[vec![f64::NAN]], 0, &[1], p()).is_err());
        let mut q = p();
        q.log10_cap = 0.0;
        assert!(normalize_and_filter(&[vec![-1.]], 0, &[1], q).is_err());
    }
    #[test]
    fn strict_caller_policy_floors_but_never_discards() {
        use crate::assembly_paths::{CandidatePath, prune_and_extract};
        let mut assembly = prune_and_extract(2, b"ACGT", &[], 0).unwrap();
        assembly.candidates.push(CandidatePath {
            bases: b"AGGT".to_vec(),
            score: 0.,
        });
        let mut raw = CandidateLikelihoods {
            assembly,
            log10_likelihoods: vec![vec![-2., -11.], vec![-11., -2.]],
            read_count: 2,
            evaluated_cells: 0,
        };
        let p = process_caller_fixed(&raw, &[81, 81]).unwrap();
        assert_eq!(p.filtered, vec![vec![-2., -6.5], vec![-6.5, -2.]]);
        raw.log10_likelihoods[0][1] = -9.;
        raw.log10_likelihoods[1][1] = -9.;
        assert!(
            process_caller_fixed(&raw, &[81, 81])
                .unwrap_err()
                .contains("discard evidence")
        );
    }
}
