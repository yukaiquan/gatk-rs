//! Test-only event-aware genotyping window. GATK 4.7.0.0 Apache-2.0 semantics.
//! Modified Rust implementation; provenance: docs/event-window-source.json.
use gatk_rust::candidate_events::CandidateEvent;

/// Simple anchored indel repeat expansion, following getNumTandemRepeatUnits.
/// Context starts immediately AFTER the common anchor, including deleted bases.
fn padding(e: &CandidateEvent, context: &[u8]) -> Result<u32, &'static str> {
    if e.reference.len() == 1 && e.alternate.len() == 1 {
        return Ok(20);
    }
    if e.reference.is_empty()
        || e.alternate.is_empty()
        || e.reference[0] != e.alternate[0]
        || (e.reference.len() != 1 && e.alternate.len() != 1)
    {
        return Err("only SNPs and simple anchored indels supported");
    }
    let rf = &e.reference[1..];
    let alt = &e.alternate[1..];
    let longer = if alt.len() > rf.len() { alt } else { rf };
    let n = (1..=longer.len())
        .find(|&n| longer.len().is_multiple_of(n) && longer.chunks(n).all(|c| c == &longer[..n]))
        .ok_or("empty indel")?;
    let unit = &longer[..n];
    let count = |s: &[u8]| s.chunks_exact(n).take_while(|c| *c == unit).count();
    let baseline = count(rf);
    let r = count(&[rf, context].concat())
        .checked_sub(baseline)
        .ok_or("repeat count")?;
    let a = count(&[alt, context].concat())
        .checked_sub(baseline)
        .ok_or("repeat count")?;
    Ok(if r == 0 || a == 0 {
        75
    } else {
        75 + (r.max(a) * n) as u32
    })
}

/// One-based closed intervals; all candidate events must belong to the core.
/// Full contig context avoids silently truncating STR runs at assembly boundaries.
/// This bounded adapter rejects out-of-core events instead of dropping them.
pub fn window(
    events: &[CandidateEvent],
    genome: &[u8],
    core: (u32, u32),
    padded: (u32, u32),
) -> Result<(u32, u32), &'static str> {
    if events.is_empty()
        || genome.is_empty()
        || genome.len() > 2000
        || padded.0 == 0
        || padded.0 > core.0
        || core.0 > core.1
        || core.1 > padded.1
        || padded.1 as usize > genome.len()
    {
        return Err("invalid bounded event window");
    }
    let mut left = u32::MAX;
    let mut right = 0;
    for e in events {
        if e.start < core.0
            || e.end > core.1
            || e.end < e.start
            || e.reference.len() != (e.end - e.start + 1) as usize
            || genome.get((e.start - 1) as usize..e.end as usize) != Some(e.reference.as_slice())
            || e.reference
                .iter()
                .chain(&e.alternate)
                .any(|b| !b"ACGT".contains(b))
        {
            return Err("event outside core or reference mismatch");
        }
        let pad = padding(e, &genome[e.start as usize..])?;
        left = left.min(e.start.saturating_sub(pad).max(1));
        right = right.max(e.end.checked_add(pad).ok_or("coordinate overflow")?);
    }
    Ok((left.max(padded.0), right.min(padded.1)))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn event(start: u32, rf: &[u8], alt: &[u8]) -> CandidateEvent {
        CandidateEvent {
            contig: "chr1".into(),
            start,
            end: start + rf.len() as u32 - 1,
            reference: rf.to_vec(),
            alternate: alt.to_vec(),
        }
    }
    #[test]
    fn context_counts_include_deleted_reference_only_once() {
        assert_eq!(padding(&event(1, b"G", b"GA"), b"AAAAAAAAAAC").unwrap(), 86);
        assert_eq!(padding(&event(1, b"GA", b"G"), b"AAAAAAAAAAC").unwrap(), 85);
        assert_eq!(padding(&event(1, b"G", b"GATAT"), b"ATATC").unwrap(), 83);
        assert_eq!(padding(&event(1, b"GAT", b"G"), b"ATC").unwrap(), 75);
        assert_eq!(padding(&event(1, b"G", b"GC"), b"ATATC").unwrap(), 75);
    }
    #[test]
    fn clip_union_and_refuse_lost_events() {
        let g = vec![b'A'; 200];
        assert_eq!(
            window(
                &[event(2, b"A", b"C"), event(199, b"A", b"T")],
                &g,
                (1, 200),
                (1, 200)
            )
            .unwrap(),
            (1, 200)
        );
        assert_eq!(
            window(&[event(100, b"A", b"T")], &g, (90, 110), (85, 115)).unwrap(),
            (85, 115)
        );
        assert!(window(&[event(89, b"A", b"T")], &g, (90, 110), (1, 200)).is_err());
        assert!(window(&[event(100, b"G", b"T")], &g, (90, 110), (1, 200)).is_err());
    }
}
