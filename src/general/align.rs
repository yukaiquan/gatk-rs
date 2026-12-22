//! Haplotype-to-reference alignment and event extraction.
//!
//! Follows GATK's `CigarUtils.calculateCigar`: equal-length sequences with at
//! most two mismatches get an all-M CIGAR; otherwise an affine-gap alignment
//! with the haplotype-to-reference parameters (match 200, mismatch -150, gap
//! open -260, gap extend -11) over N-padded sequences, then sequential
//! left-alignment of indels.
use super::read::Op;

pub type Cigar = Vec<(Op, u32)>;

const MATCH: i32 = 200;
const MISMATCH: i32 = -150;
const OPEN: i32 = -260;
const EXTEND: i32 = -11;
const PAD: usize = 10;

const NEG: i32 = i32::MIN / 4;

/// Aligns many haplotypes to one reference. The dynamic-programming matrices
/// are laid out one haplotype base per row and kept between calls, so a
/// haplotype that shares a prefix with the previous one (call in sorted
/// order) only fills the rows after the shared prefix. Each cell is computed
/// exactly as in the usual three-matrix affine-gap form; ties resolve H, then
/// F (deletion), then E (insertion).
pub struct HapAligner {
    /// N-padded reference.
    refs: Vec<u8>,
    h: Vec<i32>,
    e: Vec<i32>,
    f: Vec<i32>,
    /// Traceback per cell: bits 0-1 for H, 2-3 for E, 4-5 for F
    /// (0 = from H, 1 = from E, 2 = from F).
    tb: Vec<u8>,
    prev_alt: Vec<u8>,
    /// Rows 0..=valid hold `prev_alt[..valid]`.
    valid: usize,
}

impl HapAligner {
    pub fn new(refs: &[u8]) -> Self {
        let mut pr = vec![b'N'; PAD];
        pr.extend_from_slice(refs);
        pr.extend(std::iter::repeat_n(b'N', PAD));
        Self {
            refs: pr,
            h: Vec::new(),
            e: Vec::new(),
            f: Vec::new(),
            tb: Vec::new(),
            prev_alt: Vec::new(),
            valid: 0,
        }
    }

    /// Same result as `haplotype_cigar(refs, alt)`.
    pub fn cigar(&mut self, alt: &[u8]) -> Option<Cigar> {
        let refs = &self.refs[PAD..self.refs.len() - PAD];
        if alt.is_empty() {
            return Some(vec![(Op::D, refs.len() as u32)]);
        }
        if refs.len() == alt.len() {
            let mismatches = refs.iter().zip(alt).filter(|(a, b)| a != b).count();
            if mismatches <= 2 {
                return Some(vec![(Op::M, refs.len() as u32)]);
            }
        }
        let mut pa = vec![b'N'; PAD];
        pa.extend_from_slice(alt);
        pa.extend(std::iter::repeat_n(b'N', PAD));
        let full = self.align(&pa);
        let refs = &self.refs[PAD..self.refs.len() - PAD];
        trim_padding(full, refs, alt)
    }

    fn align(&mut self, alt: &[u8]) -> Cigar {
        let n = self.refs.len();
        let m = alt.len();
        let w = n + 1;
        let need = (m + 1) * w;
        if self.h.len() < need {
            self.h.resize(need, NEG);
            self.e.resize(need, NEG);
            self.f.resize(need, NEG);
            self.tb.resize(need, 0);
        }
        let (h, e, f, tb) = (&mut self.h, &mut self.e, &mut self.f, &mut self.tb);
        if self.valid == 0 {
            // Row 0 (no haplotype bases): deletions along the reference.
            h[0] = 0;
            e[0] = NEG;
            f[0] = NEG;
            tb[0] = 0;
            for i in 1..=n {
                h[i] = NEG;
                e[i] = NEG;
                f[i] = OPEN + (i as i32 - 1) * EXTEND;
                tb[i] = if i == 1 { 0 } else { 2 << 4 };
            }
        }
        let shared = self
            .prev_alt
            .iter()
            .zip(alt)
            .take(self.valid)
            .take_while(|(a, b)| a == b)
            .count();
        let refs = &self.refs;
        for j in shared + 1..=m {
            let aj = alt[j - 1];
            let (pr, cr) = ((j - 1) * w, j * w);
            h[cr] = NEG;
            f[cr] = NEG;
            e[cr] = OPEN + (j as i32 - 1) * EXTEND;
            tb[cr] = if j == 1 { 0 } else { 1 << 2 };
            for i in 1..=n {
                let d = pr + i - 1;
                let s = if refs[i - 1] == aj { MATCH } else { MISMATCH };
                let (mut best, mut st) = (h[d], 0u8);
                if f[d] > best {
                    best = f[d];
                    st = 2;
                }
                if e[d] > best {
                    best = e[d];
                    st = 1;
                }
                let k = cr + i;
                h[k] = best + s;
                let mut code = st;
                // Insertion (consumes a haplotype base): from the previous row.
                let l = pr + i;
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
                code |= st << 2;
                // Deletion (consumes a reference base): from the left.
                let u = k - 1;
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
                code |= st << 4;
                tb[k] = code;
            }
        }
        self.prev_alt.clear();
        self.prev_alt.extend_from_slice(alt);
        self.valid = m;
        let k = m * w + n;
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
            let code = tb[j * w + i];
            match state {
                0 => {
                    ops.push(Op::M);
                    state = code & 3;
                    i -= 1;
                    j -= 1;
                }
                1 => {
                    ops.push(Op::I);
                    state = (code >> 2) & 3;
                    j -= 1;
                }
                _ => {
                    ops.push(Op::D);
                    state = (code >> 4) & 3;
                    i -= 1;
                }
            }
        }
        ops.reverse();
        compress(&ops)
    }
}

/// Drop the N padding (the first and last PAD operations must be matches)
/// and left-align.
fn trim_padding(full: Cigar, refs: &[u8], alt: &[u8]) -> Option<Cigar> {
    let ops = expand(&full);
    let mut out = Vec::with_capacity(ops.len());
    for (k, &op) in ops.iter().enumerate() {
        if k < PAD {
            if op != Op::M {
                return None;
            }
            continue;
        }
        out.push(op);
    }
    for _ in 0..PAD {
        match out.pop() {
            Some(Op::M) => {}
            _ => return None,
        }
    }
    let c = compress(&out);
    Some(left_align(&c, refs, alt))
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
    HapAligner::new(refs).cigar(alt)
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
        Event {
            pos: e1.pos,
            ref_allele: deletion.ref_allele.clone(),
            alt_allele: insertion.alt_allele.clone(),
        }
    }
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

    /// The plain three-matrix alignment, filled reference-major from scratch.
    fn naive_global_align(refs: &[u8], alt: &[u8]) -> Cigar {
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
            e[j] = i64::from(OPEN) + (j as i64 - 1) * i64::from(EXTEND);
            pe[j] = if j == 1 { 0 } else { 1 };
        }
        for i in 1..=n {
            f[i * w] = i64::from(OPEN) + (i as i64 - 1) * i64::from(EXTEND);
            pf[i * w] = if i == 1 { 0 } else { 2 };
        }
        for i in 1..=n {
            for j in 1..=m {
                let d = (i - 1) * w + j - 1;
                let s = if refs[i - 1] == alt[j - 1] {
                    i64::from(MATCH)
                } else {
                    i64::from(MISMATCH)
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
                let (mut best, mut st) = (h[l] + i64::from(OPEN), 0u8);
                if f[l] + i64::from(OPEN) > best {
                    best = f[l] + i64::from(OPEN);
                    st = 2;
                }
                if e[l] + i64::from(EXTEND) > best {
                    best = e[l] + i64::from(EXTEND);
                    st = 1;
                }
                e[k] = best;
                pe[k] = st;
                let u = k - w;
                let (mut best, mut st) = (h[u] + i64::from(OPEN), 0u8);
                if e[u] + i64::from(OPEN) > best {
                    best = e[u] + i64::from(OPEN);
                    st = 1;
                }
                if f[u] + i64::from(EXTEND) > best {
                    best = f[u] + i64::from(EXTEND);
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

    fn naive_cigar(refs: &[u8], alt: &[u8]) -> Option<Cigar> {
        if alt.is_empty() {
            return Some(vec![(Op::D, refs.len() as u32)]);
        }
        if refs.len() == alt.len() && refs.iter().zip(alt).filter(|(a, b)| a != b).count() <= 2 {
            return Some(vec![(Op::M, refs.len() as u32)]);
        }
        let pad = |s: &[u8]| {
            let mut p = vec![b'N'; PAD];
            p.extend_from_slice(s);
            p.extend(std::iter::repeat_n(b'N', PAD));
            p
        };
        trim_padding(naive_global_align(&pad(refs), &pad(alt)), refs, alt)
    }

    #[test]
    fn prefix_reuse_matches_fresh_alignment() {
        // Haplotypes over one reference with SNPs and indels at a few sites,
        // in every combination, aligned in sorted order with row reuse.
        let mut x: u64 = 12345;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let r: Vec<u8> = (0..160).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
        let sites = [20usize, 45, 70, 96, 130];
        let mut haps: Vec<Vec<u8>> = Vec::new();
        for mask in 0..(1u32 << sites.len()) {
            let mut h = Vec::new();
            let mut last = 0;
            for (k, &p) in sites.iter().enumerate() {
                h.extend_from_slice(&r[last..p]);
                last = p;
                if mask & (1 << k) != 0 {
                    match k % 3 {
                        0 => {
                            h.push(if r[p] == b'A' { b'C' } else { b'A' });
                            last = p + 1;
                        }
                        1 => {
                            last = p + 3;
                        }
                        _ => h.extend_from_slice(b"GGT"),
                    }
                }
            }
            h.extend_from_slice(&r[last..]);
            haps.push(h);
        }
        haps.sort();
        let mut al = HapAligner::new(&r);
        for h in &haps {
            assert_eq!(al.cigar(h), naive_cigar(&r, h));
        }
    }
}
