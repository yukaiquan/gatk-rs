//! Realignment of reads to the reference through their best haplotype
//! (GATK `AlignmentUtils.createReadAlignedToRef`).
use super::align::Cigar;
use super::gsw;
use super::read::{Op, Read};

/// GATK `AlignmentUtils.applyCigarToCigar`.
fn apply_cigar_to_cigar(c12: &Cigar, c23: &Cigar) -> Cigar {
    use super::gsw::CigarBuilder;
    let cls = |o: Op| match o {
        Op::M | Op::Eq | Op::X => 0u8,
        Op::I | Op::S => 1,
        Op::D => 2,
        _ => 3,
    };
    let mut b = CigarBuilder::new();
    let (mut i12, mut i23, mut e12, mut e23) = (0usize, 0usize, 0u32, 0u32);
    while i12 < c12.len() && i23 < c23.len() {
        let (o12, l12) = c12[i12];
        let (o23, l23) = c23[i23];
        let (op13, a12, a23) = match (cls(o12), cls(o23)) {
            (0, 0) => (Some(Op::M), 1, 1),
            (0, 1) => (Some(Op::I), 1, 1),
            (0, 2) => (Some(Op::D), 0, 1),
            (2, 0) => (Some(Op::D), 1, 1),
            (2, 2) => (Some(Op::D), 0, 1),
            (2, 1) => (None, 1, 1),
            (1, 0) | (1, 2) | (1, 1) => (Some(Op::I), 1, 0),
            _ => panic!("no transformer for {o12:?} {o23:?}"),
        };
        if let Some(o) = op13 {
            b.add(o, 1);
        }
        e12 += a12;
        e23 += a23;
        if e12 == l12 {
            i12 += 1;
            e12 = 0;
        }
        if e23 == l23 {
            i23 += 1;
            e23 = 0;
        }
    }
    b.make().0
}

/// GATK `AlignmentUtils.readStartOnReferenceHaplotype`.
fn read_start_on_ref_hap(hap_vs_ref: &Cigar, read_start_on_hap: usize) -> usize {
    if read_start_on_hap == 0 {
        return 0;
    }
    let (mut r, mut h) = (0usize, 0usize);
    for &(o, n) in hap_vs_ref {
        if o.consumes_ref() {
            r += n as usize;
        }
        if o.consumes_read() {
            h += n as usize;
        }
        if h >= read_start_on_hap {
            let excess = if o.consumes_ref() {
                h - read_start_on_hap
            } else {
                0
            };
            return r - excess;
        }
    }
    panic!("cigar does not reach the read start");
}

/// GATK `AlignmentUtils.createReadAlignedToRef`: realign `read` to the
/// reference through `hap`, whose CIGAR against `tref` (the trimmed
/// reference haplotype starting at `tw0`) is `hap_cigar`.
pub fn realign(
    read: &Read,
    hap: &[u8],
    hap_cigar: &Cigar,
    tref: &[u8],
    tw0: i64,
    sw: gsw::SwParams,
) -> Read {
    use super::gsw::{CigarBuilder, Overhang};
    let lead_s = match read.cigar.first() {
        Some(&(Op::S, n)) => n as usize,
        _ => 0,
    };
    let trail_s = match read.cigar.last() {
        Some(&(Op::S, n)) if read.cigar.len() > 1 => n as usize,
        _ => 0,
    };
    let bases = &read.seq[lead_s..read.seq.len() - trail_s];
    if bases.is_empty() {
        return read.clone();
    }
    let (sw, off) = gsw::sw_align(hap, bases, sw, Overhang::SoftClip);
    let mut b = CigarBuilder::new();
    for &(o, n) in &sw {
        b.add(o, n);
    }
    let sw = b.make().0;
    let mut b = CigarBuilder::new();
    for &(o, n) in hap_cigar {
        b.add(o, n);
    }
    b.add(Op::M, 1000);
    let padded = b.make().0;
    let rs = read_start_on_ref_hap(&padded, off);
    let padded_read_len: usize = padded
        .iter()
        .filter(|x| x.0.consumes_read())
        .map(|x| x.1 as usize)
        .sum();
    let hap_to_ref = gsw::trim_cigar_by_bases(&padded, off, padded_read_len - 1).0;
    let read_to_ref = apply_cigar_to_cigar(&sw, &hap_to_ref);
    let (la, lead_del, _) = gsw::left_align_indels(&read_to_ref, tref, bases, rs);
    let mut r = read.clone();
    r.start = tw0 + rs as i64 + i64::from(lead_del);
    let mut cigar: Cigar = Vec::new();
    if lead_s > 0 {
        cigar.push((Op::S, lead_s as u32));
    }
    cigar.extend(la);
    if trail_s > 0 {
        cigar.push((Op::S, trail_s as u32));
    }
    r.cigar = cigar.into();
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::gsw::{self, Overhang};
    #[test]
    fn deletion_through_haplotype() {
        // Haplotype has a 2-base deletion relative to the reference.
        let tref = b"ACGTACGTTTGCATGCAAAAACCCCGGGG";
        let hap = b"ACGTACGTGCATGCAAAAACCCCGGGG";
        let hc = gsw::calculate_cigar(tref, hap, gsw::HAP_TO_REF, Overhang::SoftClip).unwrap();
        let read = Read {
            name: b"r".to_vec().into(),
            flags: 0,
            tid: 0,
            start: 100,
            mapq: 60,
            cigar: vec![(Op::M, 12)].into(),
            seq: b"CGTACGTGCATG".to_vec().into(),
            qual: vec![30; 12].into(),
            mate_tid: None,
            mate_start: -1,
            tlen: 0,
            hard_left: 0,
            hard_right: 0,
            indel_qual: None,
            tags: 0,
        };
        let r = realign(&read, hap, &hc, tref, 100, gsw::READ_TO_HAP);
        assert_eq!(r.start, 101);
        let total_m: u32 = r.cigar.iter().filter(|x| x.0 == Op::M).map(|x| x.1).sum();
        assert_eq!(total_m, 12);
        assert!(r.cigar.contains(&(Op::D, 2)), "{:?}", r.cigar);
    }
}
