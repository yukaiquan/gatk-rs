//! Bounded positive-depth, two-sample QD finalization. No input admission policy.
//! Reuses the existing GATK-derived denominator and independently authored RNG.
use super::{depth_annotations, qd_rng::QdStream};

/// Caller supplies actual post-genotyping GT/AD and unrounded QUAL, and owns one
/// stream per invocation. Validation/formatting errors do not advance that stream.
pub fn annotate(
    qual: f64,
    samples: &[depth_annotations::Sample<'_>; 2],
    stream: &mut QdStream,
) -> Result<String, &'static str> {
    let raw = depth_annotations::raw_qd(qual, samples)?;
    let mut next = stream.clone();
    let text = depth_annotations::decimal_two(next.adjust(raw)?)?;
    *stream = next;
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use depth_annotations::Sample;
    #[test]
    fn denominator_threshold_and_state_are_one_operation() {
        let mut state = QdStream::default();
        let mut samples = [
            Sample {
                gt: "0/1",
                ad: [9, 1],
            },
            Sample {
                gt: "0/1",
                ad: [8, 2],
            },
        ];
        assert_eq!(annotate(100.0, &samples, &mut state).unwrap(), "10.00");
        samples[1].ad = [9, 1];
        assert_eq!(annotate(100.0, &samples, &mut state).unwrap(), "5.00");
        samples[1].gt = "0/0";
        assert_eq!(annotate(349.95, &samples, &mut state).unwrap(), "35.00");
        assert_eq!(state.gaussian_draws, 0);
        assert_eq!(annotate(350.0, &samples, &mut state).unwrap(), "25.36");
        let mut control = state.clone();
        assert!(annotate(f64::NAN, &samples, &mut state).is_err());
        assert!(annotate(1e20, &samples, &mut state).is_err());
        samples[1].gt = "invalid";
        assert!(annotate(450.0, &samples, &mut state).is_err());
        samples[1].gt = "0/0";
        assert_eq!(
            annotate(450.0, &samples, &mut state).unwrap(),
            annotate(450.0, &samples, &mut control).unwrap()
        );
        assert_eq!(state.gaussian_draws, 2);
    }
}
