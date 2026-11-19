//! Bounded candidate events, not genotypes or variant calls.
use crate::{
    assembly_paths::AssemblyPaths,
    haplotype_alignment::{Alignment, align_candidates, align_haplotype},
};
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CandidateEvent {
    pub contig: String,
    /// One-based inclusive reference coordinates.
    pub start: u32,
    pub end: u32,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
}
fn validate_location(contig: &str, start: u32, length: usize) -> Result<(), &'static str> {
    if contig.is_empty()
        || contig.len() > 255
        || !contig
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_.-".contains(&c))
    {
        return Err("contig requires 1..255 ASCII letters/digits/underscore/dot/hyphen");
    }
    if start == 0 || length == 0 || u64::from(start) + length as u64 - 1 > i32::MAX as u64 {
        return Err("reference interval must fit positive signed-32-bit coordinates");
    }
    Ok(())
}
// Private: only consumes a full-span alignment produced by the bounded builder.
fn extract(
    contig: &str,
    start: u32,
    reference: &[u8],
    candidate: &[u8],
    alignment: &Alignment,
) -> Result<Vec<CandidateEvent>, &'static str> {
    let mut result = Vec::new();
    let (mut r, mut a) = (0usize, 0usize);
    let mut event = |pos: usize, rf: &[u8], alt: &[u8]| {
        let s = start + pos as u32;
        result.push(CandidateEvent {
            contig: contig.to_owned(),
            start: s,
            end: s + rf.len() as u32 - 1,
            reference: rf.to_vec(),
            alternate: alt.to_vec(),
        });
    };
    for (index, &(n, op)) in alignment.cigar.iter().enumerate() {
        match op {
            'M' => {
                for offset in 0..n {
                    if reference[r + offset] != candidate[a + offset] {
                        event(
                            r + offset,
                            &reference[r + offset..r + offset + 1],
                            &candidate[a + offset..a + offset + 1],
                        );
                    }
                }
                r += n;
                a += n;
            }
            'I' => {
                if r == 0 || index == 0 || index + 1 == alignment.cigar.len() {
                    return Err("unresolved boundary insertion: original EventMap omits it");
                }
                let mut alt = vec![reference[r - 1]];
                alt.extend_from_slice(&candidate[a..a + n]);
                event(r - 1, &reference[r - 1..r], &alt);
                a += n;
            }
            'D' => {
                if r == 0 {
                    return Err("unanchored boundary deletion: original EventMap omits it");
                }
                event(r - 1, &reference[r - 1..r + n], &reference[r - 1..r]);
                r += n;
            }
            _ => return Err("unsupported event CIGAR"),
        }
    }
    Ok(result)
}
/// EventMap semantics with maxMnpDistance=0: adjacent substitutions stay separate.
/// Re-aligns internally; no untrusted CIGAR or partial reference coverage accepted.
pub fn haplotype_events(
    contig: &str,
    start: u32,
    reference: &[u8],
    candidate: &[u8],
) -> Result<Vec<CandidateEvent>, &'static str> {
    validate_location(contig, start, reference.len())?;
    let alignment = align_haplotype(reference, candidate)?;
    extract(contig, start, reference, candidate, &alignment)
}
/// Experimental single-gap plus substitutions; overlapping anchors are rejected.
/// Full candidate reconstruction is required, so extraction cannot silently omit evidence.
pub fn mixed_haplotype_events(
    contig: &str,
    start: u32,
    reference: &[u8],
    candidate: &[u8],
) -> Result<Vec<CandidateEvent>, &'static str> {
    validate_location(contig, start, reference.len())?;
    let alignment = crate::haplotype_alignment::align_mixed_haplotype(reference, candidate)?;
    let events = extract(contig, start, reference, candidate, &alignment)?;
    let mut reconstructed = Vec::new();
    let mut cursor = 0usize;
    for e in &events {
        let offset = (e.start - start) as usize;
        if offset < cursor {
            return Err("overlapping mixed event reference spans unsupported");
        }
        reconstructed.extend_from_slice(&reference[cursor..offset]);
        reconstructed.extend_from_slice(&e.alternate);
        cursor = offset + e.reference.len();
    }
    reconstructed.extend_from_slice(&reference[cursor..]);
    if reconstructed != candidate {
        return Err("mixed events do not reconstruct candidate");
    }
    Ok(events)
}
/// One event list per candidate, in unchanged candidate order; no merging/genotyping.
/// Any unsupported candidate rejects the complete collection.
pub fn assembly_events(
    contig: &str,
    start: u32,
    assembly: &AssemblyPaths,
) -> Result<Vec<Vec<CandidateEvent>>, &'static str> {
    validate_location(contig, start, assembly.graph.reference_bases.len())?;
    let alignments = align_candidates(assembly)?;
    assembly
        .candidates
        .iter()
        .zip(alignments)
        .map(|(c, a)| extract(contig, start, &assembly.graph.reference_bases, &c.bases, &a))
        .collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mixed_normalization_preserves_substitution_and_default_refusal() {
        let reference =
            b"ACGTGCTAGCATCGATCGTAAAAAAAAAAAAAGCTAGCTACGTACGATCGTAGCATCGATCGATCGTAGCATCGTACGTAGC";
        let candidate =
            b"ACGTGCTAGCATCGATCGTCAAAAAAAAAAAGCTAGCTACGTACGATCGTAGCATCGATCGATCGTAGCATCGTACGTAGC";
        assert!(haplotype_events("chr1", 101, reference, candidate).is_err());
        let e = mixed_haplotype_events("chr1", 101, reference, candidate).unwrap();
        assert_eq!(e.len(), 2);
        assert!(e.iter().any(|x| x.reference.len() != x.alternate.len()));
        assert!(
            e.iter()
                .any(|x| x.reference.len() == 1 && x.alternate.len() == 1)
        );
    }
    #[test]
    fn coordinates_and_anchors() {
        let e = haplotype_events("syn", 101, b"ACGT", b"AGGT").unwrap();
        assert_eq!((e[0].start, e[0].end), (102, 102));
        assert_eq!(e[0].reference, b"C");
        assert_eq!(e[0].alternate, b"G");
        let d = haplotype_events("syn", 101, b"CAAAAAG", b"CAAAAG").unwrap();
        assert_eq!((d[0].start, d[0].end), (101, 102));
        assert_eq!(d[0].reference, b"CA");
        assert_eq!(d[0].alternate, b"C");
        let tail = haplotype_events("syn", 1, b"ACGT", b"ACG").unwrap();
        assert_eq!((tail[0].start, tail[0].end), (3, 4));
        let adjacent = haplotype_events("syn", 1, b"ACGT", b"AGAT").unwrap();
        assert_eq!(adjacent.len(), 2);
    }
    #[test]
    fn unresolved_boundaries_and_coordinate_overflow() {
        assert!(
            haplotype_events("syn", 1, b"ACGT", b"TACGT")
                .unwrap_err()
                .contains("boundary insertion")
        );
        assert!(
            haplotype_events("syn", 101, b"ACGT", b"CGT")
                .unwrap_err()
                .contains("boundary deletion")
        );
        assert!(
            haplotype_events("syn", 1, b"ACGT", b"ACGTA")
                .unwrap_err()
                .contains("boundary insertion")
        );
        assert!(haplotype_events("syn", i32::MAX as u32, b"AA", b"AA").is_err());
        assert!(haplotype_events("syn", i32::MAX as u32, b"A", b"C").is_ok());
    }
}
