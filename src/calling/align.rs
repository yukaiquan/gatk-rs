//! The variants (events) of a haplotype, read off its alignment to the reference.
use super::read::Op;

pub type Cigar = Vec<(Op, u32)>;

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Event {
    /// Zero-based offset of the first reference base of `ref_allele` in the window.
    pub pos: usize,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
}
impl Event {
    pub fn ref_end(&self) -> usize {
        self.pos + self.ref_allele.len()
    }
    pub fn is_snp(&self) -> bool {
        self.ref_allele.len() == 1 && self.alt_allele.len() == 1
    }
    pub fn is_deletion(&self) -> bool {
        self.ref_allele.len() > self.alt_allele.len()
    }
}

/// Events of `alt` relative to `refs`, as GATK's EventMap: SNPs per mismatching
/// M base, indels anchored on the preceding reference base; indels at the very
/// start of the window are not represented.
fn regular(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Haplotype events as GATK's `EventMap` builds them (maxMnpDistance 0):
/// SNPs, insertions and deletions with their VCF padding base, and two
/// events at one start merged into a compound event. Events that would
/// start before the window (an indel right at its first base) are dropped.
pub fn events(cigar: &Cigar, refs: &[u8], alt: &[u8]) -> Vec<Event> {
    let (mut rp, mut ap) = (0usize, 0usize);
    let mut out: Vec<Event> = Vec::new();
    let last = cigar.len().saturating_sub(1);
    for (ci, &(op, n)) in cigar.iter().enumerate() {
        let n = n as usize;
        match op {
            Op::M | Op::Eq | Op::X => {
                for i in 0..n {
                    let (r, a) = (refs[rp + i], alt[ap + i]);
                    if r != a && regular(r) && regular(a) {
                        out.push(Event {
                            pos: rp + i,
                            ref_allele: vec![r],
                            alt_allele: vec![a],
                        });
                    }
                }
                rp += n;
                ap += n;
            }
            Op::I => {
                if rp > 0 && ci > 0 && ci < last {
                    let mut a = vec![refs[rp - 1]];
                    a.extend_from_slice(&alt[ap..ap + n]);
                    if a.iter().all(|&b| regular(b)) {
                        out.push(Event {
                            pos: rp - 1,
                            ref_allele: vec![refs[rp - 1]],
                            alt_allele: a,
                        });
                    }
                }
                ap += n;
            }
            Op::S => ap += n,
            Op::D => {
                if rp > 0 {
                    let d = refs[rp - 1..rp + n].to_vec();
                    if d.iter().all(|&b| regular(b)) {
                        out.push(Event {
                            pos: rp - 1,
                            ref_allele: d,
                            alt_allele: vec![refs[rp - 1]],
                        });
                    }
                }
                rp += n;
            }
            _ => {}
        }
    }
    // EventMap.addEvent: events sharing a start become one compound event.
    out.sort_by_key(|e| e.pos);
    let mut merged: Vec<Event> = Vec::new();
    for e in out {
        if let Some(prev) = merged.last_mut()
            && prev.pos == e.pos
        {
            *prev = compound(prev, &e);
            continue;
        }
        merged.push(e);
    }
    merged
}

/// GATK `EventMap.makeCompoundEvents`.
fn compound(e1: &Event, e2: &Event) -> Event {
    if e1.is_snp() || e2.is_snp() {
        let (snp, indel) = if e1.is_snp() { (e1, e2) } else { (e2, e1) };
        if snp.ref_allele == indel.ref_allele {
            let mut a = snp.alt_allele.clone();
            a.extend_from_slice(&indel.alt_allele[1..]);
            Event {
                pos: snp.pos,
                ref_allele: snp.ref_allele.clone(),
                alt_allele: a,
            }
        } else {
            Event {
                pos: snp.pos,
                ref_allele: indel.ref_allele.clone(),
                alt_allele: snp.alt_allele.clone(),
            }
        }
    } else {
        let ins = |e: &Event| e.ref_allele.len() == 1 && e.alt_allele.len() > 1;
        let (insertion, deletion) = if ins(e1) { (e1, e2) } else { (e2, e1) };
        // GATK `Event.makeMinimalRepresentation`: without the bases that both end on.
        let (mut r, mut a) = (deletion.ref_allele.clone(), insertion.alt_allele.clone());
        while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
            r.pop();
            a.pop();
        }
        Event {
            pos: e1.pos,
            ref_allele: r,
            alt_allele: a,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::gsw::{HAP_TO_REF, Overhang, calculate_cigar};

    fn cigar(refs: &[u8], alt: &[u8]) -> Option<Cigar> {
        calculate_cigar(refs, alt, HAP_TO_REF, Overhang::SoftClip)
    }

    #[test]
    fn snp_and_deletion() {
        let r = b"ACGTACGTTTGACCATGACGATCAGGACTAGACGATTACGACGATCGAT";
        let mut a = r.to_vec();
        a[10] = b'T';
        a.drain(30..33);
        let c = cigar(r, &a).unwrap();
        let ev = events(&c, r, &a);
        assert_eq!(ev.len(), 2);
        assert_eq!(ev[0].pos, 10);
        assert!(ev[1].is_deletion());
    }
    #[test]
    fn left_aligns_in_homopolymer() {
        let r = b"GATCGATCAAAAAAGCTAGCTAGCAATCGATCGTACGATCGA";
        let mut a = r.to_vec();
        a.remove(12);
        let c = cigar(r, &a).unwrap();
        let ev = events(&c, r, &a);
        assert_eq!(ev.len(), 1);
        assert_eq!(ev[0].pos, 7);
        assert_eq!(ev[0].ref_allele, b"CA");
    }
}
