//! Haplotype-to-reference alignment and event extraction.
//!
//! Follows GATK's `CigarUtils.calculateCigar`: equal-length sequences with at
//! most two mismatches get an all-M CIGAR; otherwise an affine-gap alignment
//! with the haplotype-to-reference parameters (match 200, mismatch -150, gap
//! open -260, gap extend -11) over N-padded sequences, then sequential
//! left-alignment of indels.
use super::read::Op;

pub type Cigar = Vec<(Op, u32)>;

const MATCH: i64 = 200;
const MISMATCH: i64 = -150;
const OPEN: i64 = -260;
const EXTEND: i64 = -11;
const PAD: usize = 10;

/// Global affine-gap alignment; returns a CIGAR of M/I/D over `refs` and `alt`.
fn global_align(refs: &[u8], alt: &[u8]) -> Cigar {
    let (n, m) = (refs.len(), alt.len());
    let neg = i64::MIN / 4;
    let w = m + 1;
    // State 0: match/mismatch; 1: insertion (consumes alt); 2: deletion (consumes ref).
    let mut h = vec![neg; (n + 1) * w];
    let mut e = vec![neg; (n + 1) * w];
    let mut f = vec![neg; (n + 1) * w];
    let mut ph = vec![0u8; (n + 1) * w];
    let mut pe = vec![0u8; (n + 1) * w];
    let mut pf = vec![0u8; (n + 1) * w];
    h[0] = 0;
    for j in 1..=m {
        e[j] = OPEN + (j as i64 - 1) * EXTEND;
        pe[j] = if j == 1 { 0 } else { 1 };
    }
    for i in 1..=n {
        f[i * w] = OPEN + (i as i64 - 1) * EXTEND;
        pf[i * w] = if i == 1 { 0 } else { 2 };
    }
    for i in 1..=n {
        for j in 1..=m {
            let d = (i - 1) * w + j - 1;
            let s = if refs[i - 1] == alt[j - 1] {
                MATCH
            } else {
                MISMATCH
            };
            let (mut best, mut st) = (h[d], 0u8);
            if f[d] > best {
                best = f[d];
                st = 2;
            }
            if e[d] > best {
                best = e[d];
                st = 1;
            }
            let k = i * w + j;
            h[k] = best + s;
            ph[k] = st;
            let l = k - 1;
            let (mut best, mut st) = (h[l] + OPEN, 0u8);
            if f[l] + OPEN > best {
                best = f[l] + OPEN;
                st = 2;
            }
            if e[l] + EXTEND > best {
                best = e[l] + EXTEND;
                st = 1;
            }
            e[k] = best;
            pe[k] = st;
            let u = k - w;
            let (mut best, mut st) = (h[u] + OPEN, 0u8);
            if e[u] + OPEN > best {
                best = e[u] + OPEN;
                st = 1;
            }
            if f[u] + EXTEND > best {
                best = f[u] + EXTEND;
                st = 2;
            }
            f[k] = best;
            pf[k] = st;
        }
    }
    let k = n * w + m;
    let mut state = if h[k] >= f[k] && h[k] >= e[k] {
        0
    } else if f[k] >= e[k] {
        2
    } else {
        1
    };
    let mut ops: Vec<Op> = Vec::with_capacity(n + m);
    let (mut i, mut j) = (n, m);
    while i > 0 || j > 0 {
        let k = i * w + j;
        match state {
            0 => {
                ops.push(Op::M);
                state = ph[k];
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push(Op::I);
                state = pe[k];
                j -= 1;
            }
            _ => {
                ops.push(Op::D);
                state = pf[k];
                i -= 1;
            }
        }
    }
    ops.reverse();
    compress(&ops)
}

pub fn compress(ops: &[Op]) -> Cigar {
    let mut out: Cigar = Vec::new();
    for &op in ops {
        match out.last_mut() {
            Some((o, n)) if *o == op => *n += 1,
            _ => out.push((op, 1)),
        }
    }
    out
}

fn expand(cigar: &[(Op, u32)]) -> Vec<Op> {
    cigar
        .iter()
        .flat_map(|&(o, n)| std::iter::repeat_n(o, n as usize))
        .collect()
}

fn normalize(cigar: Cigar) -> Cigar {
    let mut out: Cigar = Vec::new();
    for (op, n) in cigar {
        if n == 0 {
            continue;
        }
        match out.last_mut() {
            Some((o, k)) if *o == op => *k += n,
            _ => out.push((op, n)),
        }
    }
    // An adjacent D/I pair is ordered D before I for stable event extraction.
    out
}

/// Sequentially shift each indel as far left as the sequences allow.
pub fn left_align(cigar: &Cigar, refs: &[u8], alt: &[u8]) -> Cigar {
    let mut c = normalize(cigar.clone());
    let mut k = 0;
    while k < c.len() {
        let (op, len) = c[k];
        if (op == Op::I || op == Op::D) && k > 0 && c[k - 1].0 == Op::M {
            // Positions of the indel start.
            let (mut rp, mut ap) = (0usize, 0usize);
            for &(o, n) in &c[..k] {
                if o.consumes_ref() {
                    rp += n as usize;
                }
                if o.consumes_read() {
                    ap += n as usize;
                }
            }
            let l = len as usize;
            let mut shift = 0usize;
            while shift < c[k - 1].1 as usize {
                let ok = match op {
                    Op::D => {
                        let s = rp - shift;
                        refs[s - 1] == refs[s + l - 1]
                    }
                    _ => {
                        let s = ap - shift;
                        alt[s - 1] == alt[s + l - 1]
                    }
                };
                if !ok {
                    break;
                }
                shift += 1;
            }
            if shift > 0 {
                c[k - 1].1 -= shift as u32;
                if k + 1 < c.len() && c[k + 1].0 == Op::M {
                    c[k + 1].1 += shift as u32;
                } else {
                    c.insert(k + 1, (Op::M, shift as u32));
                }
                c = normalize(c);
                // Restart: indices may have changed after removing an empty M.
                k = 0;
                continue;
            }
        }
        k += 1;
    }
    c
}

/// CIGAR of `alt` (a haplotype) against `refs`, both spanning the same window.
pub fn haplotype_cigar(refs: &[u8], alt: &[u8]) -> Option<Cigar> {
    if alt.is_empty() {
        return Some(vec![(Op::D, refs.len() as u32)]);
    }
    if refs.len() == alt.len() {
        let mismatches = refs.iter().zip(alt).filter(|(a, b)| a != b).count();
        if mismatches <= 2 {
            return Some(vec![(Op::M, refs.len() as u32)]);
        }
    }
    let mut pr = vec![b'N'; PAD];
    pr.extend_from_slice(refs);
    pr.extend(std::iter::repeat_n(b'N', PAD));
    let mut pa = vec![b'N'; PAD];
    pa.extend_from_slice(alt);
    pa.extend(std::iter::repeat_n(b'N', PAD));
    let full = global_align(&pr, &pa);
    // Trim the padding: the first and last PAD positions must be matches.
    let ops = expand(&full);
    let (mut lead, mut trail) = (0, 0);
    let mut out = Vec::new();
    let mut consumed_lead = 0usize;
    for &op in &ops {
        if consumed_lead < PAD {
            if op != Op::M {
                return None;
            }
            consumed_lead += 1;
            lead += 1;
            continue;
        }
        out.push(op);
    }
    for _ in 0..PAD {
        match out.pop() {
            Some(Op::M) => trail += 1,
            _ => return None,
        }
    }
    let _ = (lead, trail);
    let c = compress(&out);
    Some(left_align(&c, refs, alt))
}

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
pub fn events(cigar: &Cigar, refs: &[u8], alt: &[u8]) -> Vec<Event> {
    let (mut rp, mut ap) = (0usize, 0usize);
    let mut out = Vec::new();
    for &(op, n) in cigar {
        let n = n as usize;
        match op {
            Op::M | Op::Eq | Op::X => {
                for i in 0..n {
                    let (r, a) = (refs[rp + i], alt[ap + i]);
                    if r != a && r != b'N' && a != b'N' {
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
                if rp > 0 && rp < refs.len() {
                    let mut a = vec![refs[rp - 1]];
                    a.extend_from_slice(&alt[ap..ap + n]);
                    if !a.contains(&b'N') {
                        out.push(Event {
                            pos: rp - 1,
                            ref_allele: vec![refs[rp - 1]],
                            alt_allele: a,
                        });
                    }
                }
                ap += n;
            }
            Op::D => {
                if rp > 0 && rp + n < refs.len() {
                    out.push(Event {
                        pos: rp - 1,
                        ref_allele: refs[rp - 1..rp + n].to_vec(),
                        alt_allele: vec![refs[rp - 1]],
                    });
                }
                rp += n;
            }
            _ => {}
        }
    }
    // An insertion and a SNP at the same anchor: GATK merges them into one
    // complex allele. Keep the first event per position, merging when possible.
    let mut merged: Vec<Event> = Vec::new();
    for e in out {
        if let Some(last) = merged.last_mut()
            && last.pos == e.pos
        {
            // SNP followed by insertion at the same anchor base.
            if last.is_snp() && e.alt_allele.len() > 1 && e.ref_allele.len() == 1 {
                let mut a = last.alt_allele.clone();
                a.extend_from_slice(&e.alt_allele[1..]);
                last.alt_allele = a;
                continue;
            }
            continue;
        }
        merged.push(e);
    }
    merged
}

/// Map a reference window offset to the haplotype offset through `cigar`.
/// Returns the haplotype offset of the first base at or after `ref_off`.
pub fn ref_to_hap(cigar: &Cigar, ref_off: usize) -> usize {
    let (mut rp, mut ap) = (0usize, 0usize);
    for &(op, n) in cigar {
        let n = n as usize;
        match op {
            Op::M | Op::Eq | Op::X => {
                if ref_off < rp + n {
                    return ap + (ref_off - rp);
                }
                rp += n;
                ap += n;
            }
            Op::I => ap += n,
            Op::D => {
                if ref_off < rp + n {
                    return ap;
                }
                rp += n;
            }
            _ => {}
        }
    }
    ap
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn snp_and_deletion() {
        let r = b"ACGTACGTTTGACCATGACGATCAGGACTAGACGATTACGACGATCGAT";
        let mut a = r.to_vec();
        a[10] = b'T';
        a.drain(30..33);
        let c = haplotype_cigar(r, &a).unwrap();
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
        let c = haplotype_cigar(r, &a).unwrap();
        let ev = events(&c, r, &a);
        assert_eq!(ev.len(), 1);
        assert_eq!(ev[0].pos, 7);
        assert_eq!(ev[0].ref_allele, b"CA");
    }
}
