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

/// Realign `read` (clipped to the genotyping window) to the reference through
/// `hap`, whose alignment to `tref` (window starting at `tw0`) is `hap_cigar`.
pub fn realign(read: &Read, hap: &[u8], hap_cigar: &Cigar, tref: &[u8], tw0: i64) -> Read {
    let (sw, off) = sw_softclip(hap, &read.seq, READ_TO_HAP);
    if sw.is_empty() {
        return read.clone();
    }
    // Hap -> ref operations, one per hap base or reference-only base,
    // extended by M past the haplotype end (GATK pads with 1000M).
    let mut hap_ops: Vec<Op> = Vec::new();
    for &(o, n) in hap_cigar {
        for _ in 0..n {
            hap_ops.push(o);
        }
    }
    // Skip to the hap base at `off` (deletions before it are not used).
    let mut k = 0usize;
    let mut hp = 0usize;
    while k < hap_ops.len() && (hp < off || hap_ops[k] == Op::D) {
        if hap_ops[k] != Op::D {
            hp += 1;
        }
        k += 1;
    }
    let next_hap = |k: &mut usize, out: &mut Vec<Op>, emit_m: Op, emit_i: Option<Op>| {
        while *k < hap_ops.len() && hap_ops[*k] == Op::D {
            out.push(Op::D);
            *k += 1;
        }
        let o = if *k < hap_ops.len() {
            hap_ops[*k]
        } else {
            Op::M
        };
        *k += 1;
        match o {
            Op::I => {
                if let Some(x) = emit_i {
                    out.push(x);
                }
            }
            _ => out.push(emit_m),
        }
    };
    let mut ops: Vec<Op> = Vec::new();
    for &(o, n) in &sw {
        for _ in 0..n {
            match o {
                Op::S => ops.push(Op::S),
                Op::I => ops.push(Op::I),
                Op::M => next_hap(&mut k, &mut ops, Op::M, Some(Op::I)),
                Op::D => next_hap(&mut k, &mut ops, Op::D, None),
                _ => {}
            }
        }
    }
    let mut start = tw0 + hap_to_ref(hap_cigar, off) as i64;
    // Clean up: leading/trailing deletions are dropped (leading ones move the start).
    let mut c = align::compress(&ops);
    let lead_s = c.first().filter(|x| x.0 == Op::S).map(|x| x.1).unwrap_or(0);
    let lead_idx = usize::from(lead_s > 0);
    while c.len() > lead_idx && c[lead_idx].0 == Op::D {
        start += c[lead_idx].1 as i64;
        c.remove(lead_idx);
    }
    while let Some(i) = c.iter().rposition(|x| x.0 != Op::S) {
        if c[i].0 == Op::D {
            c.remove(i);
        } else {
            break;
        }
    }
    // Left-align indels within the aligned core.
    let lead = c.first().filter(|x| x.0 == Op::S).map(|x| x.1).unwrap_or(0) as usize;
    let trail = if c.len() > 1 {
        c.last().filter(|x| x.0 == Op::S).map(|x| x.1).unwrap_or(0) as usize
    } else {
        0
    };
    let core: Cigar = c.iter().copied().filter(|x| x.0 != Op::S).collect();
    if core.is_empty() {
        return read.clone();
    }
    let core_ref_len: usize = core
        .iter()
        .filter(|x| x.0.consumes_ref())
        .map(|x| x.1 as usize)
        .sum();
    let r0 = start - tw0;
    let core = if r0 >= 0 && (r0 as usize + core_ref_len) <= tref.len() {
        let refs = &tref[r0 as usize..r0 as usize + core_ref_len];
        let bases = &read.seq[lead..read.seq.len() - trail];
        align::left_align(&core, refs, bases)
    } else {
        core
    };
    let mut core = core;
    // Insertions at either end of the aligned core become soft clips
    // (GATK's CigarBuilder does the same).
    let mut lead = lead;
    let mut trail = trail;
    while core.first().is_some_and(|x| x.0 == Op::I) {
        lead += core.remove(0).1 as usize;
    }
    while core.last().is_some_and(|x| x.0 == Op::I) {
        trail += core.pop().unwrap().1 as usize;
    }
    let mut cigar: Cigar = Vec::new();
    if lead > 0 {
        cigar.push((Op::S, lead as u32));
    }
    cigar.extend(core);
    if trail > 0 {
        cigar.push((Op::S, trail as u32));
    }
    // A leading deletion produced by left alignment moves the start.
    let li = usize::from(lead > 0);
    while cigar.len() > li && cigar[li].0 == Op::D {
        start += cigar[li].1 as i64;
        cigar.remove(li);
    }
    let mut r = read.clone();
    r.start = start;
    r.cigar = consolidate(cigar);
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
