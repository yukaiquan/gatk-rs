//! The post-PCR quality-capping stage of GATK 4.7.0.0's PairHMM engine.
//! This does not perform clipping, PCR/DRAGstr adjustment or missing-quality imputation.
use crate::pairhmm::{MAX_SEQUENCE_LENGTH, ReadQualities};

#[derive(Debug, Clone, Copy)]
pub struct CappingPolicy {
    pub base_threshold: u8,
    pub cap_to_mapping_quality: bool,
    pub gap_continuation: u8,
}
impl Default for CappingPolicy {
    fn default() -> Self {
        Self {
            base_threshold: 18,
            cap_to_mapping_quality: true,
            gap_continuation: 10,
        }
    }
}
#[derive(Debug, PartialEq, Eq)]
pub struct CappedQualities {
    pub bases: Vec<u8>,
    pub insertion_open: Vec<u8>,
    pub deletion_open: Vec<u8>,
    pub gap_continuation: Vec<u8>,
}
impl CappedQualities {
    pub fn as_pairhmm(&self) -> ReadQualities<'_> {
        ReadQualities {
            bases: &self.bases,
            insertion_open: &self.insertion_open,
            deletion_open: &self.deletion_open,
            gap_continuation: &self.gap_continuation,
        }
    }
}
/// Copies and caps already aligned quality arrays. Input arrays are never modified.
/// Java's signed-byte threshold comparison is intentional: values 128..254 become 6
/// unless base MAPQ capping first moves them below 128. MAPQ 255 is preserved as the
/// original numerical cap, not interpreted as a replacement mapping quality.
pub fn cap_qualities(
    bases: &[u8],
    insertion_open: &[u8],
    deletion_open: &[u8],
    mapping_quality: u8,
    policy: CappingPolicy,
) -> Result<CappedQualities, &'static str> {
    if bases.is_empty() || bases.len() > MAX_SEQUENCE_LENGTH {
        return Err("quality length must be 1..4096");
    }
    if insertion_open.len() != bases.len() || deletion_open.len() != bases.len() {
        return Err("quality arrays must have equal lengths");
    }
    if !(6..=127).contains(&policy.base_threshold) || policy.gap_continuation > 127 {
        return Err("threshold must be 6..127 and gap continuation 0..127");
    }
    if [bases, insertion_open, deletion_open]
        .iter()
        .any(|q| q.contains(&255))
    {
        return Err("missing quality 255 requires explicit upstream imputation");
    }
    let floor = |q: u8, threshold: u8| if (q as i8) < threshold as i8 { 6 } else { q };
    Ok(CappedQualities {
        bases: bases
            .iter()
            .map(|&q| {
                floor(
                    if policy.cap_to_mapping_quality {
                        q.min(mapping_quality)
                    } else {
                        q
                    },
                    policy.base_threshold,
                )
            })
            .collect(),
        insertion_open: insertion_open.iter().map(|&q| floor(q, 6)).collect(),
        deletion_open: deletion_open.iter().map(|&q| floor(q, 6)).collect(),
        gap_continuation: vec![policy.gap_continuation; bases.len()],
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ordering_signed_boundary_and_immutability() {
        let input = [0, 5, 6, 17, 18, 127, 128, 254];
        let before = input;
        let a = cap_qualities(&input, &input, &input, 60, CappingPolicy::default()).unwrap();
        assert_eq!(a.bases, [6, 6, 6, 6, 18, 60, 60, 60]);
        assert_eq!(a.insertion_open, [6, 6, 6, 17, 18, 127, 6, 6]);
        assert_eq!(input, before);
        let b = cap_qualities(&input, &input, &input, 255, CappingPolicy::default()).unwrap();
        assert_eq!(b.bases, [6, 6, 6, 6, 18, 127, 6, 6]);
        assert_eq!(b.gap_continuation, [10; 8]);
    }
    #[test]
    fn invalid_inputs_are_explicit() {
        let p = CappingPolicy::default();
        assert!(cap_qualities(&[], &[], &[], 60, p).is_err());
        assert!(cap_qualities(&[30], &[], &[30], 60, p).is_err());
        for index in 0..3 {
            let mut q = [30; 3];
            q[index] = 255;
            assert!(cap_qualities(&q[..1], &q[1..2], &q[2..], 60, p).is_err());
        }
        assert!(
            cap_qualities(
                &[30],
                &[30],
                &[30],
                60,
                CappingPolicy {
                    base_threshold: 5,
                    ..p
                }
            )
            .is_err()
        );
        assert!(
            cap_qualities(
                &[30],
                &[30],
                &[30],
                60,
                CappingPolicy {
                    gap_continuation: 128,
                    ..p
                }
            )
            .is_err()
        );
        assert!(cap_qualities(&vec![30; 4097], &vec![30; 4097], &vec![30; 4097], 60, p).is_err());
    }
}
