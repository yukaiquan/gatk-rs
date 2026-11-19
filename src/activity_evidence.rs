//! Pre-assembly reference-vs-any likelihood evidence, not activity probability.
//! SNP adapter plus explicitly classified non-flow indel observations.
#[derive(Debug)]
pub struct SnpEvidence {
    pub reference_depth: usize,
    pub nonreference_depth: usize,
    /// Index is alternate-copy count, 0..=ploidy. No PL rounding or priors applied.
    pub log10_likelihoods: Vec<f64>,
}
fn approximate_sum(a: f64, b: f64) -> f64 {
    let low = a.min(b);
    let high = a.max(b);
    if low == f64::NEG_INFINITY {
        return high;
    }
    let difference = high - low;
    high + if difference < 8.0 {
        let grid = (difference * 10000.0).round() * 0.0001;
        (1.0 + 10f64.powf(-grid)).log10()
    } else {
        0.0
    }
}
/// Matches the SNP-only, unit-alt-weight, non-flow pre-assembly reference model.
/// Callers must exclude deletion/indel/soft-clip adjacency before using this API.
pub fn snp_likelihoods(
    reference: u8,
    bases: &[u8],
    qualities: &[u8],
    ploidy: usize,
    min_quality: u8,
) -> Result<SnpEvidence, &'static str> {
    if !(1..=8).contains(&ploidy) || min_quality > 127 {
        return Err("ploidy must be 1..8 and minimum quality 0..127");
    }
    if bases.len() != qualities.len() || bases.len() > 10000 {
        return Err("evidence length mismatch or depth >10000");
    }
    if !b"ACGTN".contains(&reference)
        || bases.iter().any(|b| !b"ACGTN".contains(b))
        || qualities.iter().any(|&q| q > 127)
    {
        return Err("unsupported base or quality; only ACGTN and 0..127");
    }
    let observations: Vec<_> = bases
        .iter()
        .zip(qualities)
        .map(|(&base, &quality)| (base != reference, quality, false))
        .collect();
    ref_vs_any_likelihoods(&observations, ploidy, min_quality)
}

/// Pre-assembly non-flow observations: (is_alt, quality, is_deletion).
/// The caller must derive indel adjacency from CIGAR. Deletions use the pinned
/// reference-model deletion quality and bypass the ordinary minimum-BQ gate.
/// No soft-clip propagation, flow model or alternate-read weighting is implied.
pub fn ref_vs_any_likelihoods(
    observations: &[(bool, u8, bool)],
    ploidy: usize,
    min_quality: u8,
) -> Result<SnpEvidence, &'static str> {
    if !(1..=8).contains(&ploidy)
        || min_quality > 127
        || observations.len() > 10000
        || observations
            .iter()
            .any(|&(alt, q, del)| q > 127 || (del && !alt))
    {
        return Err("invalid pre-assembly evidence, ploidy or quality");
    }
    let lp = (ploidy as f64).log10();
    let mut gl = vec![0.0; ploidy + 1];
    let (mut rd, mut ad) = (0, 0);
    for &(is_alt, quality, deletion) in observations {
        if quality <= min_quality && !deletion {
            continue;
        }
        let correct = (1.0 - 10f64.powf(-0.1 * f64::from(quality))).log10();
        let wrong = -0.1 * f64::from(quality) + (1.0 / 3.0f64).log10();
        let (r, a) = if !is_alt {
            rd += 1;
            (correct, wrong)
        } else {
            ad += 1;
            (wrong, correct)
        };
        gl[0] += r + lp;
        gl[ploidy] += a + lp;
        for (i, value) in gl.iter_mut().enumerate().take(ploidy).skip(1) {
            *value += approximate_sum(r + ((ploidy - i) as f64).log10(), a + (i as f64).log10());
        }
    }
    let denominator = (rd + ad) as f64 * lp;
    for x in &mut gl {
        *x -= denominator;
    }
    Ok(SnpEvidence {
        reference_depth: rd,
        nonreference_depth: ad,
        log10_likelihoods: gl,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn quality_boundary_and_empty_evidence() {
        let x = snp_likelihoods(b'A', b"ACG", &[20, 21, 0], 2, 20).unwrap();
        assert_eq!((x.reference_depth, x.nonreference_depth), (0, 1));
        assert_eq!(
            snp_likelihoods(b'A', b"", &[], 2, 20)
                .unwrap()
                .log10_likelihoods,
            [0.0; 3]
        );
        let x = snp_likelihoods(b'A', b"A", &[30], 1, 0).unwrap();
        assert!((x.log10_likelihoods[0] - 0.999f64.log10()).abs() < 1e-14);
    }
    #[test]
    fn unsupported_inputs_fail() {
        assert!(snp_likelihoods(b'R', b"A", &[30], 2, 0).is_err());
        assert!(snp_likelihoods(b'A', b"A", &[], 2, 0).is_err());
        assert!(snp_likelihoods(b'A', b"A", &[255], 2, 0).is_err());
        assert!(snp_likelihoods(b'A', b"A", &[30], 0, 0).is_err());
        assert!(snp_likelihoods(b'A', &vec![b'A'; 10001], &vec![30; 10001], 2, 0).is_err());
    }
}

#[cfg(test)]
mod indel_observation_tests {
    use super::*;
    #[test]
    fn deletion_bypasses_base_quality_gate_but_must_be_nonreference() {
        let x = ref_vs_any_likelihoods(
            &[(false, 40, false), (true, 30, true), (true, 18, false)],
            2,
            30,
        )
        .unwrap();
        assert_eq!((x.reference_depth, x.nonreference_depth), (1, 1));
        assert!(ref_vs_any_likelihoods(&[(false, 30, true)], 2, 18).is_err());
        assert!(ref_vs_any_likelihoods(&[(true, 255, true)], 2, 18).is_err());
    }
}
