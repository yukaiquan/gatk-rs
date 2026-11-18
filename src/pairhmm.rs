//! Read/haplotype log10 likelihoods targeting GATK 4.7.0.0 Log10PairHMM(true).
//! Independently authored, rolling-row implementation. See docs/PAIRHMM.md.
use std::{error::Error, fmt};

pub const MAX_SEQUENCE_LENGTH: usize = 4096;
pub const MAX_CELLS: usize = 4_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LikelihoodError {
    EmptySequence,
    ResourceLimit,
    UnsupportedBase,
    QualityLength,
    QualityRange,
    InvalidResult,
}
impl fmt::Display for LikelihoodError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::EmptySequence => "read and haplotype must be nonempty",
            Self::ResourceLimit => "PairHMM sequence/cell budget exceeded",
            Self::UnsupportedBase => "PairHMM requires uppercase A/C/G/T/N bases",
            Self::QualityLength => "each quality array must match the read length",
            Self::QualityRange => "base qualities must be 0..254; gap qualities must be 0..127",
            Self::InvalidResult => "PairHMM produced an invalid log10 likelihood",
        })
    }
}
impl Error for LikelihoodError {}

/// Raw integer Phred arrays, supplied after any caller-specific quality adjustments.
pub struct ReadQualities<'a> {
    pub bases: &'a [u8],
    pub insertion_open: &'a [u8],
    pub deletion_open: &'a [u8],
    pub gap_continuation: &'a [u8],
}

fn log_sum(values: &[f64]) -> f64 {
    let mut best = 0;
    for i in 1..values.len() {
        if values[i] > values[best] {
            best = i;
        }
    }
    let maximum = values[best];
    if maximum == f64::NEG_INFINITY {
        return maximum;
    }
    let mut sum = 1.0;
    for (i, &value) in values.iter().enumerate() {
        if i != best && value != f64::NEG_INFINITY {
            sum += 10f64.powf(value - maximum);
        }
    }
    maximum + sum.log10()
}
fn correct(q: u8) -> f64 {
    (1.0 - 10f64.powf(-0.1 * f64::from(q))).log10()
}
fn stay_match(insertion: u8, deletion: u8) -> f64 {
    // Match GATK's transition cache, including its 8-log-unit cutoff.
    // Integer Phred differences land exactly on its 0.0001 lookup grid.
    let difference = f64::from(insertion.abs_diff(deletion)) * 0.1;
    let correction = if difference < 8.0 {
        let grid = (difference * 10_000.0).round() * 0.0001;
        (1.0 + 10f64.powf(-grid)).log10()
    } else {
        0.0
    };
    let combined = -0.1 * f64::from(insertion.min(deletion)) + correction;
    (-10f64.powf(combined).min(1.0)).ln_1p() / std::f64::consts::LN_10
}

/// Computes P(read | haplotype) in log10 space with standard tristate correction.
/// Free leading deletions and terminal match/insertion summation follow the pinned
/// exact-log GATK engine. Negative infinity is a valid zero-probability result.
/// No clipping, PCR correction, MAPQ capping, assembly or genotyping is performed.
pub fn log10_likelihood(
    haplotype: &[u8],
    read: &[u8],
    qualities: ReadQualities<'_>,
) -> Result<f64, LikelihoodError> {
    if haplotype.is_empty() || read.is_empty() {
        return Err(LikelihoodError::EmptySequence);
    }
    if haplotype.len() > MAX_SEQUENCE_LENGTH
        || read.len() > MAX_SEQUENCE_LENGTH
        || haplotype.len().saturating_mul(read.len()) > MAX_CELLS
    {
        return Err(LikelihoodError::ResourceLimit);
    }
    if haplotype.iter().chain(read).any(|b| !b"ACGTN".contains(b)) {
        return Err(LikelihoodError::UnsupportedBase);
    }
    let arrays = [
        qualities.bases,
        qualities.insertion_open,
        qualities.deletion_open,
        qualities.gap_continuation,
    ];
    if arrays.iter().any(|q| q.len() != read.len()) {
        return Err(LikelihoodError::QualityLength);
    }
    if qualities.bases.contains(&255) || arrays[1..].iter().any(|q| q.iter().any(|&v| v > 127)) {
        return Err(LikelihoodError::QualityRange);
    }
    // Six rows rather than quadratic matrices; all unreachable boundaries stay -inf.
    let width = haplotype.len() + 1;
    let zero = [f64::NEG_INFINITY; 3];
    let mut previous = vec![zero; width];
    let mut current = vec![zero; width];
    for state in &mut previous {
        state[2] = (1.0 / haplotype.len() as f64).log10();
    }
    for (i, &base) in read.iter().enumerate() {
        current[0] = zero;
        let q = qualities.bases[i];
        let io = -0.1 * f64::from(qualities.insertion_open[i]);
        let do_ = -0.1 * f64::from(qualities.deletion_open[i]);
        let gc = -0.1 * f64::from(qualities.gap_continuation[i]);
        let close = correct(qualities.gap_continuation[i]);
        let mm = stay_match(qualities.insertion_open[i], qualities.deletion_open[i]);
        for (j, &hap_base) in haplotype.iter().enumerate() {
            let emission = if base == hap_base || base == b'N' || hap_base == b'N' {
                correct(q)
            } else {
                -0.1 * f64::from(q) - 3f64.log10()
            };
            current[j + 1] = [
                emission
                    + log_sum(&[
                        previous[j][0] + mm,
                        previous[j][1] + close,
                        previous[j][2] + close,
                    ]),
                log_sum(&[previous[j + 1][0] + io, previous[j + 1][1] + gc]),
                log_sum(&[current[j][0] + do_, current[j][2] + gc]),
            ];
        }
        std::mem::swap(&mut previous, &mut current);
    }
    let mut result = log_sum(&previous[1][..2]);
    for state in &previous[2..] {
        result = log_sum(&[result, state[0], state[1]]);
    }
    if result.is_nan() || result > 0.0 {
        Err(LikelihoodError::InvalidResult)
    } else {
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn run(
        h: &[u8],
        r: &[u8],
        q: &[u8],
        ins: &[u8],
        del: &[u8],
        gap: &[u8],
    ) -> Result<f64, LikelihoodError> {
        log10_likelihood(
            h,
            r,
            ReadQualities {
                bases: q,
                insertion_open: ins,
                deletion_open: del,
                gap_continuation: gap,
            },
        )
    }
    #[test]
    fn single_base_closed_form_and_zero_probability() {
        let q = [30];
        let gap = [10];
        let p = run(b"A", b"A", &q, &q, &q, &gap).unwrap();
        assert!((p - (0.999f64 * 0.9).log10()).abs() < 1e-14);
        let p = run(b"A", b"C", &q, &q, &q, &gap).unwrap();
        assert!((p - (0.001f64 / 3.0 * 0.9).log10()).abs() < 1e-14);
        assert_eq!(
            run(b"A", b"A", &[0], &q, &q, &gap).unwrap(),
            f64::NEG_INFINITY
        );
        assert_eq!(
            run(b"A", b"A", &q, &q, &q, &[0]).unwrap(),
            f64::NEG_INFINITY
        );
    }
    #[test]
    fn rejects_invalid_inputs_before_allocating() {
        let q = [30];
        assert_eq!(
            run(b"", b"A", &q, &q, &q, &q),
            Err(LikelihoodError::EmptySequence)
        );
        assert_eq!(
            run(b"a", b"A", &q, &q, &q, &q),
            Err(LikelihoodError::UnsupportedBase)
        );
        assert_eq!(
            run(b"R", b"A", &q, &q, &q, &q),
            Err(LikelihoodError::UnsupportedBase)
        );
        assert_eq!(
            run(b"A", b"AA", &q, &q, &q, &q),
            Err(LikelihoodError::QualityLength)
        );
        assert_eq!(
            run(b"A", b"A", &[255], &q, &q, &q),
            Err(LikelihoodError::QualityRange)
        );
        for k in 0..3 {
            let mut v = [30; 3];
            v[k] = 128;
            assert_eq!(
                run(b"A", b"A", &q, &v[0..1], &v[1..2], &v[2..3]),
                Err(LikelihoodError::QualityRange)
            );
        }
        assert_eq!(
            run(&vec![b'A'; 4097], b"A", &q, &q, &q, &q),
            Err(LikelihoodError::ResourceLimit)
        );
        assert_eq!(
            run(&vec![b'A'; 2001], &vec![b'A'; 2000], &[], &[], &[], &[]),
            Err(LikelihoodError::ResourceLimit)
        );
    }
}
