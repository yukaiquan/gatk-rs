//! Realignment of reads to the reference through their best haplotype
//! (GATK `AlignmentUtils.createReadAlignedToRef`).
use super::align::{self, Cigar};
use super::read::{Op, Read};

/// Read-to-haplotype Smith-Waterman parameters (GATK
/// `ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS`).
pub const READ_TO_HAP: (i32, i32, i32, i32) = (10, -15, -30, -5);

/// GATK `SmithWatermanJavaAligner` with the SOFTCLIP overhang strategy.
/// Aligns `alt` against `refs`; returns the CIGAR over `alt` (with soft
/// clips) and the offset in `refs` of the first aligned base.
pub fn sw_softclip(refs: &[u8], alt: &[u8], p: (i32, i32, i32, i32)) -> (Cigar, usize) {
    if alt.is_empty() {
        return (Vec::new(), 0);
    }
    // Exact substring: last occurrence wins, as in GATK.
    if alt.len() <= refs.len()
        && let Some(i) = (0..=refs.len() - alt.len())
            .rev()
            .find(|&i| &refs[i..i + alt.len()] == alt)
    {
        return (vec![(Op::M, alt.len() as u32)], i);
    }
    let (w_match, w_mismatch, w_open, w_extend) = p;
    let nrow = refs.len() + 1;
    let ncol = alt.len() + 1;
    let low = i32::MIN / 2;
    let cutoff = -100_000_000;
    let mut sw = vec![0i32; nrow * ncol];
    let mut bt = vec![0i32; nrow * ncol];
    let mut best_gap_v = vec![low; ncol + 1];
    let mut gap_size_v = vec![0i32; ncol + 1];
    let mut best_gap_h = vec![low; nrow + 1];
    let mut gap_size_h = vec![0i32; nrow + 1];
    for i in 1..nrow {
        let a = refs[i - 1];
        for j in 1..ncol {
            let b = alt[j - 1];
            let diag = sw[(i - 1) * ncol + j - 1] + if a == b { w_match } else { w_mismatch };
            let prev_gap = sw[(i - 1) * ncol + j] + w_open;
            best_gap_v[j] += w_extend;
            if prev_gap > best_gap_v[j] {
                best_gap_v[j] = prev_gap;
                gap_size_v[j] = 1;
            } else {
                gap_size_v[j] += 1;
            }
            let down = best_gap_v[j];
            let kd = gap_size_v[j];
            let prev_gap_h = sw[i * ncol + j - 1] + w_open;
            best_gap_h[i] += w_extend;
            if prev_gap_h > best_gap_h[i] {
                best_gap_h[i] = prev_gap_h;
                gap_size_h[i] = 1;
            } else {
                gap_size_h[i] += 1;
            }
            let right = best_gap_h[i];
            let ki = gap_size_h[i];
            let k = i * ncol + j;
            if diag >= down && diag >= right {
                sw[k] = diag.max(cutoff);
                bt[k] = 0;
            } else if right >= down {
                sw[k] = right.max(cutoff);
                bt[k] = -ki;
            } else {
                sw[k] = down.max(cutoff);
                bt[k] = kd;
            }
        }
    }
    let ref_len = nrow - 1;
    let alt_len = ncol - 1;
    let mut max = i32::MIN;
    let (mut p1, mut p2) = (0usize, alt_len);
    let mut seg = 0u32;
    for i in 1..nrow {
        let s = sw[i * ncol + alt_len];
        if s >= max {
            p1 = i;
            max = s;
        }
    }
    for j in 1..ncol {
        let s = sw[ref_len * ncol + j];
        let closer = (ref_len as i64 - j as i64).abs() < (p1 as i64 - p2 as i64).abs();
        if s > max || (s == max && closer) {
            p1 = ref_len;
            p2 = j;
            max = s;
            seg = (alt_len - j) as u32;
        }
    }
    let mut lce: Vec<(Op, u32)> = Vec::new();
    if seg > 0 {
        lce.push((Op::S, seg));
        seg = 0;
    }
    let mut state = Op::M;
    loop {
        let btr = bt[p1 * ncol + p2];
        let (ns, step) = if btr > 0 {
            (Op::D, btr as usize)
        } else if btr < 0 {
            (Op::I, (-btr) as usize)
        } else {
            (Op::M, 1)
        };
        match ns {
            Op::M => {
                p1 -= 1;
                p2 -= 1;
            }
            Op::I => p2 -= step,
            _ => p1 -= step,
        }
        if ns == state {
            seg += step as u32;
        } else {
            lce.push((state, seg));
            seg = step as u32;
            state = ns;
        }
        if p1 == 0 || p2 == 0 {
            break;
        }
    }
    lce.push((state, seg));
    if p2 > 0 {
        lce.push((Op::S, p2 as u32));
    }
    lce.reverse();
    (consolidate(lce), p1)
}

fn consolidate(c: Vec<(Op, u32)>) -> Cigar {
    let mut out: Cigar = Vec::new();
    for (o, n) in c {
        if n == 0 {
            continue;
        }
        match out.last_mut() {
            Some((p, k)) if *p == o => *k += n,
            _ => out.push((o, n)),
        }
    }
    out
}

/// Reference offset of the haplotype base at `hap_off` (the next reference
/// base when it lies inside an insertion); bases past the end extend as M.
fn hap_to_ref(hap_cigar: &Cigar, hap_off: usize) -> usize {
    let (mut rp, mut hp) = (0usize, 0usize);
    for &(o, n) in hap_cigar {
        let n = n as usize;
        match o {
            Op::M | Op::Eq | Op::X => {
                if hap_off < hp + n {
                    return rp + hap_off - hp;
                }
                rp += n;
                hp += n;
            }
            Op::I => {
                if hap_off < hp + n {
                    return rp;
                }
                hp += n;
            }
            Op::D => rp += n,
            _ => {}
        }
    }
    rp + (hap_off - hp)
}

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
pub fn realign(read: &Read, hap: &[u8], hap_cigar: &Cigar, tref: &[u8], tw0: i64) -> Read {
    use super::gsw::{self, CigarBuilder, Overhang};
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
    let (sw, off) = gsw::sw_align(hap, bases, gsw::READ_TO_HAP, Overhang::SoftClip);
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
    r.cigar = cigar;
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_and_mismatch() {
        let (c, o) = sw_softclip(b"AACCGGTTAACCGGTT", b"CCGGTTAA", READ_TO_HAP);
        assert_eq!((c, o), (vec![(Op::M, 8)], 2));
        let (c, o) = sw_softclip(b"AAAACCGGTTACCGGTTTT", b"CCGGTAACCGGT", READ_TO_HAP);
        assert_eq!(o, 4);
        assert_eq!(c, vec![(Op::M, 12)]);
    }
    #[test]
    fn deletion_through_haplotype() {
        // Haplotype has a 2-base deletion relative to the reference.
        let tref = b"ACGTACGTTTGCATGCAAAAACCCCGGGG";
        let hap = b"ACGTACGTGCATGCAAAAACCCCGGGG";
        let hc = align::haplotype_cigar(tref, hap).unwrap();
        let read = Read {
            name: b"r".to_vec(),
            flags: 0,
            tid: 0,
            start: 100,
            mapq: 60,
            cigar: vec![(Op::M, 12)],
            seq: b"CGTACGTGCATG".to_vec(),
            qual: vec![30; 12],
            mate_tid: None,
            mate_start: -1,
            tlen: 0,
            hard_left: 0,
            hard_right: 0,
        };
        let r = realign(&read, hap, &hc, tref, 100);
        assert_eq!(r.start, 101);
        let total_m: u32 = r.cigar.iter().filter(|x| x.0 == Op::M).map(|x| x.1).sum();
        assert_eq!(total_m, 12);
        assert!(r.cigar.iter().any(|x| *x == (Op::D, 2)), "{:?}", r.cigar);
    }
}
