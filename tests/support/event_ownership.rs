//! Bounded ownership subset: whole normalized events in a unique active core.
use gatk_rust::{activity_regions::Region, candidate_events::CandidateEvent};
pub fn owner(start: u32, end: u32, regions: &[Region]) -> Result<usize, &'static str> {
    if start == 0 || end < start {
        return Err("invalid event interval");
    }
    let owners: Vec<_> = regions
        .iter()
        .enumerate()
        .filter(|(_, r)| r.active && start >= r.start && start <= r.end)
        .collect();
    if owners.len() != 1 {
        return Err("event has no unique active-core start owner");
    }
    let (i, r) = owners[0];
    if end > r.end {
        return Err("event crosses active-core boundary");
    }
    Ok(i)
}
pub fn select(
    events: &[CandidateEvent],
    current: usize,
    regions: &[Region],
) -> Result<Vec<CandidateEvent>, &'static str> {
    let mut owned = Vec::new();
    for e in events {
        let i = owner(e.start, e.end, regions)?;
        if i == current {
            owned.push(e.clone());
        } else if e.reference.len() != 1 || e.alternate.len() != 1 {
            return Err("foreign indel trimming/normalization unsupported");
        }
    }
    if owned.is_empty() {
        return Err("active core has no owned event");
    }
    Ok(owned)
}
/// Every retained allele must keep its complete coordinates and identity after
/// window projection. In particular, trimming must not move an indel anchor.
pub fn verify_projection(
    before: &[CandidateEvent],
    after: &[CandidateEvent],
    left: u32,
    right: u32,
) -> Result<(), &'static str> {
    if left == 0 || right < left {
        return Err("invalid projected window");
    }
    let mut retained = Vec::new();
    for e in before {
        if e.end < left || e.start > right {
            continue;
        }
        if e.start < left || e.end > right {
            return Err("projection cuts event or anchor");
        }
        retained.push(e.clone());
    }
    if retained != after {
        return Err("projection changes event identity or normalization");
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    fn regions() -> Vec<Region> {
        vec![
            Region {
                start: 1,
                end: 50,
                padded_start: 1,
                padded_end: 80,
                active: true,
            },
            Region {
                start: 51,
                end: 100,
                padded_start: 21,
                padded_end: 100,
                active: true,
            },
        ]
    }
    #[test]
    fn inclusive_core_endpoints_and_crossing_deletion() {
        let r = regions();
        assert_eq!(owner(1, 1, &r), Ok(0));
        assert_eq!(owner(50, 50, &r), Ok(0));
        assert_eq!(owner(51, 51, &r), Ok(1));
        assert_eq!(owner(100, 100, &r), Ok(1));
        assert!(owner(50, 51, &r).is_err());
        assert!(owner(0, 1, &r).is_err());
    }
    #[test]
    fn overlapping_cores_never_assign_twice() {
        let mut r = regions();
        r[1].start = 50;
        assert!(owner(50, 50, &r).is_err());
        r[0].active = false;
        assert_eq!(owner(50, 50, &r), Ok(1));
    }
    #[test]
    fn foreign_snps_can_be_deferred_but_indels_are_not_silently_discarded() {
        let r = regions();
        let own = CandidateEvent {
            contig: "c".into(),
            start: 25,
            end: 25,
            reference: b"A".to_vec(),
            alternate: b"C".to_vec(),
        };
        let mut foreign = CandidateEvent {
            contig: "c".into(),
            start: 75,
            end: 75,
            reference: b"A".to_vec(),
            alternate: b"C".to_vec(),
        };
        assert_eq!(
            select(&[own.clone(), foreign.clone()], 0, &r).unwrap(),
            vec![own.clone()]
        );
        foreign.alternate = b"AT".to_vec();
        assert!(select(&[own, foreign], 0, &r).is_err());
    }
}

#[test]
fn projected_deletion_must_keep_anchor_and_normalization() {
    let e = CandidateEvent {
        contig: "c".into(),
        start: 50,
        end: 51,
        reference: b"AT".to_vec(),
        alternate: b"A".to_vec(),
    };
    assert!(verify_projection(std::slice::from_ref(&e), std::slice::from_ref(&e), 40, 60).is_ok());
    assert!(verify_projection(std::slice::from_ref(&e), &[], 51, 60).is_err());
    assert!(verify_projection(std::slice::from_ref(&e), &[], 40, 50).is_err());
    let mut shifted = e.clone();
    shifted.start -= 1;
    shifted.end -= 1;
    assert!(verify_projection(&[e], &[shifted], 40, 60).is_err());
}
