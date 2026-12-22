//! Smith-Waterman alignment and CIGAR utilities ported from GATK 4.7
//! (`SmithWatermanJavaAligner`, `CigarUtils.calculateCigar`, `CigarBuilder`,
//! `AlignmentUtils.leftAlignIndels`, `trimCigarByBases`), operation for
//! operation, so that haplotype CIGARs and dangling-end merges match GATK.
use super::align::Cigar;
use super::read::Op;

/// Smith-Waterman scoring (match, mismatch, gap open, gap extend).
#[derive(Clone, Copy, Debug)]
pub struct SwParams {
    pub m: i32,
    pub x: i32,
    pub open: i32,
    pub extend: i32,
}

/// GATK `NEW_SW_PARAMETERS`: haplotype to reference.
pub const HAP_TO_REF: SwParams = SwParams {
    m: 200,
    x: -150,
    open: -260,
    extend: -11,
};
/// GATK `STANDARD_NGS`: dangling end recovery.
pub const STANDARD_NGS: SwParams = SwParams {
    m: 25,
    x: -50,
    open: -110,
    extend: -6,
};
/// GATK `ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS`: read to haplotype.
pub const READ_TO_HAP: SwParams = SwParams {
    m: 10,
    x: -15,
    open: -30,
    extend: -5,
};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Overhang {
    SoftClip,
    Indel,
    LeadingIndel,
    Ignore,
}

fn last_index_of(reference: &[u8], query: &[u8]) -> Option<usize> {
    let ql = query.len();
    if ql > reference.len() {
        return None;
    }
    (0..=reference.len() - ql)
        .rev()
        .find(|&r| reference[r..r + ql] == *query)
}

/// GATK `SmithWatermanJavaAligner.align`: returns the CIGAR of `alternate`
/// against `reference` and the alignment offset on the reference.
pub fn sw_align(reference: &[u8], alternate: &[u8], p: SwParams, ovh: Overhang) -> (Cigar, usize) {
    assert!(!reference.is_empty() && !alternate.is_empty());
    if matches!(ovh, Overhang::SoftClip | Overhang::Ignore)
        && let Some(i) = last_index_of(reference, alternate)
    {
        return (vec![(Op::M, alternate.len() as u32)], i);
    }
    let nrow = reference.len() + 1;
    let ncol = alternate.len() + 1;
    let mut sw = vec![0i32; nrow * ncol];
    let mut bt = vec![0i32; nrow * ncol];
    const MATRIX_MIN_CUTOFF: i32 = -100_000_000;
    let low = i32::MIN / 2;
    let mut best_gap_v = vec![low; ncol + 1];
    let mut gap_size_v = vec![0i32; ncol + 1];
    let mut best_gap_h = vec![low; nrow + 1];
    let mut gap_size_h = vec![0i32; nrow + 1];
    if matches!(ovh, Overhang::Indel | Overhang::LeadingIndel) {
        sw[1] = p.open;
        let mut cur = p.open;
        for i in 2..ncol {
            cur += p.extend;
            sw[i] = cur;
        }
        sw[ncol] = p.open;
        cur = p.open;
        for i in 2..nrow {
            cur += p.extend;
            sw[i * ncol] = cur;
        }
    }
    for i in 1..nrow {
        let a = reference[i - 1];
        for j in 1..ncol {
            let b = alternate[j - 1];
            let diag = sw[(i - 1) * ncol + j - 1] + if a == b { p.m } else { p.x };
            let mut prev_gap = sw[(i - 1) * ncol + j] + p.open;
            best_gap_v[j] += p.extend;
            if prev_gap > best_gap_v[j] {
                best_gap_v[j] = prev_gap;
                gap_size_v[j] = 1;
            } else {
                gap_size_v[j] += 1;
            }
            let down = best_gap_v[j];
            let kd = gap_size_v[j];
            prev_gap = sw[i * ncol + j - 1] + p.open;
            best_gap_h[i] += p.extend;
            if prev_gap > best_gap_h[i] {
                best_gap_h[i] = prev_gap;
                gap_size_h[i] = 1;
            } else {
                gap_size_h[i] += 1;
            }
            let right = best_gap_h[i];
            let ki = gap_size_h[i];
            let k = i * ncol + j;
            if diag >= down && diag >= right {
                sw[k] = MATRIX_MIN_CUTOFF.max(diag);
                bt[k] = 0;
            } else if right >= down {
                sw[k] = MATRIX_MIN_CUTOFF.max(right);
                bt[k] = -ki;
            } else {
                sw[k] = MATRIX_MIN_CUTOFF.max(down);
                bt[k] = kd;
            }
        }
    }
    // Traceback.
    let ref_len = nrow - 1;
    let alt_len = ncol - 1;
    let mut p1 = 0usize;
    let p2_init = alt_len;
    let mut p2 = p2_init;
    let mut maxscore = i32::MIN;
    let mut seg = 0usize;
    if ovh == Overhang::Indel {
        p1 = ref_len;
        p2 = alt_len;
    } else {
        for i in 1..nrow {
            let s = sw[i * ncol + alt_len];
            if s >= maxscore {
                p1 = i;
                maxscore = s;
            }
        }
        if ovh != Overhang::LeadingIndel {
            for j in 1..ncol {
                let s = sw[ref_len * ncol + j];
                let closer = (ref_len as i64 - j as i64).abs() < (p1 as i64 - p2 as i64).abs();
                if s > maxscore || (s == maxscore && closer) {
                    p1 = ref_len;
                    p2 = j;
                    maxscore = s;
                    seg = alt_len - j;
                }
            }
        }
    }
    let mut lce: Vec<(Op, u32)> = Vec::new();
    if seg > 0 && ovh == Overhang::SoftClip {
        lce.push((Op::S, seg as u32));
        seg = 0;
    }
    let mut state = Op::M;
    loop {
        let btr = bt[p1 * ncol + p2];
        let (new_state, step) = if btr > 0 {
            (Op::D, btr as usize)
        } else if btr < 0 {
            (Op::I, (-btr) as usize)
        } else {
            (Op::M, 1)
        };
        match new_state {
            Op::M => {
                p1 -= 1;
                p2 -= 1;
            }
            Op::I => p2 -= step,
            _ => p1 -= step,
        }
        if new_state == state {
            seg += step;
        } else {
            if seg > 0 {
                lce.push((state, seg as u32));
            }
            seg = step;
            state = new_state;
        }
        if !(p1 > 0 && p2 > 0) {
            break;
        }
    }
    let offset;
    match ovh {
        Overhang::SoftClip => {
            lce.push((state, seg as u32));
            if p2 > 0 {
                lce.push((Op::S, p2 as u32));
            }
            offset = p1;
        }
        Overhang::Ignore => {
            lce.push((state, (seg + p2) as u32));
            offset = p1 - p2;
        }
        _ => {
            lce.push((state, seg as u32));
            if p1 > 0 {
                lce.push((Op::D, p1 as u32));
            } else if p2 > 0 {
                lce.push((Op::I, p2 as u32));
            }
            offset = 0;
        }
    }
    lce.reverse();
    (lce, offset)
}

fn is_clipping(op: Op) -> bool {
    matches!(op, Op::S | Op::H)
}
fn is_indel(op: Op) -> bool {
    matches!(op, Op::I | Op::D)
}
fn is_alignment(op: Op) -> bool {
    matches!(op, Op::M | Op::Eq | Op::X)
}

/// GATK `CigarBuilder` with deletions at the ends removed.
pub struct CigarBuilder {
    remove_end_deletions: bool,
    elems: Vec<(Op, u32)>,
    last: Option<Op>,
    pub leading_del: u32,
    trailing_del: u32,
}

impl Default for CigarBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl CigarBuilder {
    pub fn new() -> Self {
        Self {
            remove_end_deletions: true,
            elems: Vec::new(),
            last: None,
            leading_del: 0,
            trailing_del: 0,
        }
    }
    /// `new CigarBuilder(false)`: deletions at the ends are kept.
    pub fn keep_end_deletions() -> Self {
        Self {
            remove_end_deletions: false,
            ..Self::new()
        }
    }
    pub fn add(&mut self, op: Op, len: u32) {
        if len == 0 {
            return;
        }
        let rm = self.remove_end_deletions;
        if rm && op == Op::D {
            match self.last {
                None => {
                    self.leading_del += len;
                    return;
                }
                Some(l) if is_clipping(l) => {
                    self.leading_del += len;
                    return;
                }
                Some(Op::I)
                    if self.elems.len() == 1 || is_clipping(self.elems[self.elems.len() - 2].0) =>
                {
                    self.leading_del += len;
                    return;
                }
                _ => {}
            }
        }
        if Some(op) == self.last {
            let n = self.elems.len() - 1;
            self.elems[n].1 += len;
            return;
        }
        let Some(last) = self.last else {
            self.elems.push((op, len));
            self.last = Some(op);
            return;
        };
        if is_clipping(op) {
            let n = self.elems.len();
            if rm && !last.consumes_read() && !is_clipping(last) {
                self.trailing_del += self.elems[n - 1].1;
                self.elems[n - 1] = (op, len);
                self.last = Some(op);
            } else if rm && self.last_two_del_ins() {
                self.trailing_del += self.elems[n - 2].1;
                self.elems[n - 2] = self.elems[n - 1];
                self.elems[n - 1] = (op, len);
            } else {
                self.elems.push((op, len));
                self.last = Some(op);
            }
        } else if op == Op::D && last == Op::I {
            let n = self.elems.len();
            if n > 1 && self.elems[n - 2].0 == Op::D {
                self.elems[n - 2].1 += len;
            } else {
                self.elems.insert(n - 1, (op, len));
            }
        } else {
            self.elems.push((op, len));
            self.last = Some(op);
        }
    }
    fn last_two_del_ins(&self) -> bool {
        self.last == Some(Op::I)
            && self.elems.len() > 1
            && self.elems[self.elems.len() - 2].0 == Op::D
    }
    /// The CIGAR plus leading and trailing deletion bases removed.
    pub fn make(mut self) -> (Cigar, u32, u32) {
        let mut in_make = 0;
        if self.remove_end_deletions && self.last == Some(Op::D) {
            in_make = self.elems.pop().unwrap().1;
        } else if self.remove_end_deletions && self.last_two_del_ins() {
            let n = self.elems.len();
            in_make = self.elems.remove(n - 2).1;
        }
        (self.elems, self.leading_del, self.trailing_del + in_make)
    }
}

fn len_on_ref(op: Op, n: u32) -> usize {
    if op.consumes_ref() { n as usize } else { 0 }
}
fn len_on_read(op: Op, n: u32) -> usize {
    if op.consumes_read() { n as usize } else { 0 }
}

/// GATK `AlignmentUtils.trimCigarByBases`.
pub fn trim_cigar_by_bases(cigar: &Cigar, start: usize, end: usize) -> (Cigar, u32, u32) {
    trim_cigar(cigar, start, end, false)
}

/// GATK `AlignmentUtils.trimCigarByReference`.
pub fn trim_cigar_by_reference(cigar: &Cigar, start: usize, end: usize) -> (Cigar, u32, u32) {
    trim_cigar(cigar, start, end, true)
}

fn trim_cigar(cigar: &Cigar, start: usize, end: usize, by_ref: bool) -> (Cigar, u32, u32) {
    let mut b = CigarBuilder::new();
    let mut elem_end = 0usize;
    for &(op, n) in cigar {
        let elem_start = elem_end;
        elem_end = elem_start
            + if by_ref {
                len_on_ref(op, n)
            } else {
                len_on_read(op, n)
            };
        if elem_end < start || (elem_end == start && elem_start < start) {
            continue;
        } else if elem_start > end && elem_end > end + 1 {
            break;
        }
        let overlap = if elem_end == elem_start {
            n as usize
        } else {
            (end + 1).min(elem_end) - start.max(elem_start)
        };
        b.add(op, overlap as u32);
    }
    b.make()
}

/// Half-open index range used by `leftAlignIndels`.
#[derive(Clone, Copy)]
struct Range {
    from: i64,
    to: i64,
}
impl Range {
    fn size(&self) -> i64 {
        self.to - self.from
    }
}

fn normalize_alleles(seqs: [&[u8]; 2], bounds: &mut [Range; 2], max_shift: i64) -> (i64, i64) {
    let mut start_shift = 0i64;
    let mut end_shift = 0i64;
    let mut min_size = bounds[0].size().min(bounds[1].size());
    let last_right_same =
        |b: &[Range; 2]| seqs[0][(b[0].to - 1) as usize] == seqs[1][(b[1].to - 1) as usize];
    let first_left_same =
        |b: &[Range; 2]| seqs[0][b[0].from as usize] == seqs[1][b[1].from as usize];
    let next_left_same =
        |b: &[Range; 2]| seqs[0][(b[0].from - 1) as usize] == seqs[1][(b[1].from - 1) as usize];
    while min_size > 0 && last_right_same(bounds) {
        for b in bounds.iter_mut() {
            b.to -= 1;
        }
        min_size -= 1;
        end_shift += 1;
    }
    while min_size > 0 && first_left_same(bounds) {
        for b in bounds.iter_mut() {
            b.from += 1;
        }
        min_size -= 1;
        start_shift -= 1;
    }
    while start_shift < max_shift && next_left_same(bounds) && last_right_same(bounds) {
        for b in bounds.iter_mut() {
            b.from -= 1;
            b.to -= 1;
        }
        start_shift += 1;
        end_shift += 1;
    }
    (start_shift, end_shift)
}

/// GATK `AlignmentUtils.leftAlignIndels`; returns the CIGAR and the
/// leading and trailing deletion bases removed.
pub fn left_align_indels(
    cigar: &Cigar,
    refs: &[u8],
    read: &[u8],
    read_start: usize,
) -> (Cigar, u32, u32) {
    if !cigar.iter().any(|&(op, _)| is_indel(op)) {
        return (cigar.clone(), 0, 0);
    }
    let ref_len: usize = cigar.iter().map(|&(o, n)| len_on_ref(o, n)).sum();
    let mut ref_r = Range {
        from: (read_start + ref_len) as i64,
        to: (read_start + ref_len) as i64,
    };
    let mut read_r = Range {
        from: read.len() as i64,
        to: read.len() as i64,
    };
    let mut out: Vec<(Op, u32)> = Vec::new();
    for n in (0..cigar.len()).rev() {
        let (op, len) = cigar[n];
        if is_indel(op) {
            ref_r.from -= len_on_ref(op, len) as i64;
            read_r.from -= len_on_read(op, len) as i64;
        } else if ref_r.size() == 0 && read_r.size() == 0 {
            out.push((op, len));
            ref_r.from -= len_on_ref(op, len) as i64;
            ref_r.to -= len_on_ref(op, len) as i64;
            read_r.from -= len_on_read(op, len) as i64;
            read_r.to -= len_on_read(op, len) as i64;
        } else {
            let max_shift = if is_alignment(op) { len as i64 } else { 0 };
            let mut b = [ref_r, read_r];
            let (sl, sr) = normalize_alleles([refs, read], &mut b, max_shift);
            ref_r = b[0];
            read_r = b[1];
            out.push((Op::M, sr as u32));
            let emit = n == 0 || sl < max_shift || !is_alignment(op);
            let new_match_left = if sl < 0 { -sl } else { 0 };
            let remaining = if sl < 0 { len as i64 } else { len as i64 - sl };
            if emit {
                out.push((Op::D, ref_r.size() as u32));
                out.push((Op::I, read_r.size() as u32));
                ref_r.to -= ref_r.size();
                read_r.to -= read_r.size();
                let rs = new_match_left + if op.consumes_ref() { remaining } else { 0 };
                let qs = new_match_left + if op.consumes_read() { remaining } else { 0 };
                ref_r.from -= rs;
                ref_r.to -= rs;
                read_r.from -= qs;
                read_r.to -= qs;
            }
            out.push((Op::M, new_match_left as u32));
            out.push((op, remaining as u32));
        }
    }
    out.push((Op::D, ref_r.size() as u32));
    out.push((Op::I, read_r.size() as u32));
    let mut b = CigarBuilder::new();
    for &(op, n) in out.iter().rev() {
        b.add(op, n);
    }
    b.make()
}

/// GATK `CigarUtils.calculateCigar`; `None` is an alignment failure.
pub fn calculate_cigar(refs: &[u8], alt: &[u8], p: SwParams, ovh: Overhang) -> Option<Cigar> {
    if alt.is_empty() {
        return Some(vec![(Op::D, refs.len() as u32)]);
    }
    if refs == alt {
        return Some(vec![(Op::M, refs.len() as u32)]);
    }
    const PAD: usize = 10;
    let mut pref = vec![b'N'; PAD];
    pref.extend_from_slice(refs);
    pref.extend(std::iter::repeat_n(b'N', PAD));
    let mut palt = vec![b'N'; PAD];
    palt.extend_from_slice(alt);
    palt.extend(std::iter::repeat_n(b'N', PAD));
    let (c, offset) = sw_align(&pref, &palt, p, ovh);
    if offset > 0 || c.iter().any(|&(o, _)| o == Op::S) {
        return None;
    }
    let base_end = palt.len() - PAD - 1;
    let (mut ns, lead, trail) = trim_cigar_by_bases(&c, PAD, base_end);
    if trail > 0 {
        ns.push((Op::D, trail));
    }
    let (la, la_lead, la_trail) = left_align_indels(&ns, refs, alt, lead as usize);
    let total_lead = lead + la_lead;
    if total_lead == 0 && la_trail == 0 {
        return Some(la);
    }
    let mut out = Vec::new();
    if total_lead > 0 {
        out.push((Op::D, total_lead));
    }
    out.extend(la);
    if la_trail > 0 {
        out.push((Op::D, la_trail));
    }
    Some(out)
}

/// GATK `AlignmentUtils.removeTrailingDeletions`.
pub fn remove_trailing_deletions(c: &Cigar) -> Cigar {
    match c.last() {
        Some(&(Op::D, _)) => c[..c.len() - 1].to_vec(),
        _ => c.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(c: &Cigar) -> String {
        c.iter().map(|(o, n)| format!("{n}{}", o.char())).collect()
    }

    #[test]
    fn haplotype_cigars() {
        let r = b"ACGTACGTTTTTGCATGCATGCAAACCC";
        assert_eq!(
            s(&calculate_cigar(r, r, HAP_TO_REF, Overhang::SoftClip).unwrap()),
            "28M"
        );
        // One T deleted from the run is left-aligned to its start.
        let a = b"ACGTACGTTTTGCATGCATGCAAACCC";
        assert_eq!(
            s(&calculate_cigar(r, a, HAP_TO_REF, Overhang::SoftClip).unwrap()),
            "7M1D20M"
        );
        let snp = b"ACGTACGTTTTTGCATGAATGCAAACCC";
        assert_eq!(
            s(&calculate_cigar(r, snp, HAP_TO_REF, Overhang::SoftClip).unwrap()),
            "28M"
        );
    }

    #[test]
    fn builder_moves_deletion_before_insertion() {
        let mut b = CigarBuilder::new();
        b.add(Op::M, 3);
        b.add(Op::I, 2);
        b.add(Op::D, 1);
        b.add(Op::M, 3);
        assert_eq!(s(&b.make().0), "3M1D2I3M");
    }
}
