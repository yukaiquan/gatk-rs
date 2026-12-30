//! Smith-Waterman alignment and CIGAR utilities ported from GATK 4.7
//! (`SmithWatermanJavaAligner`, `CigarUtils.calculateCigar`, `CigarBuilder`,
//! `AlignmentUtils.leftAlignIndels`, `trimCigarByBases`), operation for
//! operation, so that haplotype CIGARs and dangling-end merges match GATK.
//!
//! Modified translation of GATK 4.7.0.0, Copyright 2021 Broad Institute, Inc.,
//! under the Apache License 2.0; see NOTICE.
use super::align::Cigar;
use super::band::with_band;
use super::read::Op;

/// Smith-Waterman scoring (match, mismatch, gap open, gap extend).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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
    SwAligner::new(reference, p, ovh).align(alternate)
}

const MATRIX_MIN_CUTOFF: i32 = -100_000_000;
const LOW: i32 = i32::MIN / 2;

/// `SmithWatermanJavaAligner` against one fixed reference, for many
/// alternates. The matrices are filled one alternate column at a time
/// (GATK fills them reference row by row; every cell gets the same operands
/// either way) and kept, so an alternate that shares a prefix with the
/// previous one reuses those columns. Sorting the alternates makes the
/// shared prefixes long.
pub struct SwAligner {
    reference: Vec<u8>,
    p: SwParams,
    ovh: Overhang,
    /// Alternate whose first `valid` columns (after column 0) are filled.
    alt: Vec<u8>,
    valid: usize,
    /// Column-major, `nrow` cells per column: score, traceback, and the
    /// horizontal gap state after each column.
    sw: Vec<i32>,
    bt: Vec<i32>,
    gap_h: Vec<i32>,
    gap_size_h: Vec<i32>,
    /// AVX-512 fill, used instead of the column-major matrices above when
    /// the CPU has it (same cells).
    #[cfg(target_arch = "x86_64")]
    simd: Option<SwAvx512>,
    /// Use the scalar fill even where AVX-512 is available (tests).
    #[cfg(test)]
    scalar_only: bool,
}

impl SwAligner {
    pub fn new(reference: &[u8], p: SwParams, ovh: Overhang) -> Self {
        assert!(!reference.is_empty());
        Self {
            reference: reference.to_vec(),
            p,
            ovh,
            alt: Vec::new(),
            valid: 0,
            sw: Vec::new(),
            bt: Vec::new(),
            gap_h: Vec::new(),
            gap_size_h: Vec::new(),
            #[cfg(target_arch = "x86_64")]
            simd: None,
            #[cfg(test)]
            scalar_only: false,
        }
    }

    /// Set the matrices up, with column 0. Most alignments need none.
    fn prepare(&mut self) {
        if !self.sw.is_empty() {
            return;
        }
        let (p, nrow) = (self.p, self.reference.len() + 1);
        self.sw = vec![0; nrow];
        self.bt = vec![0; nrow];
        self.gap_h = vec![LOW; nrow];
        self.gap_size_h = vec![0; nrow];
        if matches!(self.ovh, Overhang::Indel | Overhang::LeadingIndel) && nrow > 1 {
            // Column 0 below row 0: open, open + extend, ...
            let mut cur = p.open;
            self.sw[1] = cur;
            for i in 2..nrow {
                cur += p.extend;
                self.sw[i] = cur;
            }
        }
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx512f") {
            self.simd = Some(SwAvx512::new(&self.reference, &self.sw[..nrow]));
        }
    }

    #[cfg(target_arch = "x86_64")]
    fn scalar_only(&self) -> bool {
        #[cfg(test)]
        return self.scalar_only;
        #[cfg(not(test))]
        false
    }

    /// Row-0 score of column `j` (j >= 1).
    fn top(&self, j: usize) -> i32 {
        if matches!(self.ovh, Overhang::Indel | Overhang::LeadingIndel) {
            self.p.open + (j as i32 - 1) * self.p.extend
        } else {
            0
        }
    }

    fn fill(&mut self, alternate: &[u8]) {
        let nrow = self.reference.len() + 1;
        let ncol = alternate.len() + 1;
        let shared = self
            .alt
            .iter()
            .zip(alternate)
            .take(self.valid)
            .take_while(|(a, b)| a == b)
            .count();
        let need = ncol * nrow;
        if self.sw.len() < need {
            self.sw.resize(need, 0);
            self.bt.resize(need, 0);
            self.gap_h.resize(need, 0);
            self.gap_size_h.resize(need, 0);
        }
        let p = self.p;
        for j in shared + 1..ncol {
            let b = alternate[j - 1];
            let (before, cur) = self.sw.split_at_mut(j * nrow);
            let prev = &before[(j - 1) * nrow..];
            let cur = &mut cur[..nrow];
            let (hb, hc) = self.gap_h.split_at_mut(j * nrow);
            let gap_h = &mut hc[..nrow];
            gap_h.copy_from_slice(&hb[(j - 1) * nrow..]);
            let (sb, sc) = self.gap_size_h.split_at_mut(j * nrow);
            let size_h = &mut sc[..nrow];
            size_h.copy_from_slice(&sb[(j - 1) * nrow..]);
            let bt = &mut self.bt[j * nrow..(j + 1) * nrow];
            cur[0] = if matches!(self.ovh, Overhang::Indel | Overhang::LeadingIndel) {
                p.open + (j as i32 - 1) * p.extend
            } else {
                0
            };
            bt[0] = 0;
            let mut gap_v = LOW;
            let mut size_v = 0i32;
            for i in 1..nrow {
                let a = self.reference[i - 1];
                let diag = prev[i - 1] + if a == b { p.m } else { p.x };
                let mut prev_gap = cur[i - 1] + p.open;
                gap_v += p.extend;
                if prev_gap > gap_v {
                    gap_v = prev_gap;
                    size_v = 1;
                } else {
                    size_v += 1;
                }
                let down = gap_v;
                let kd = size_v;
                prev_gap = prev[i] + p.open;
                gap_h[i] += p.extend;
                if prev_gap > gap_h[i] {
                    gap_h[i] = prev_gap;
                    size_h[i] = 1;
                } else {
                    size_h[i] += 1;
                }
                let right = gap_h[i];
                let ki = size_h[i];
                if diag >= down && diag >= right {
                    cur[i] = MATRIX_MIN_CUTOFF.max(diag);
                    bt[i] = 0;
                } else if right >= down {
                    cur[i] = MATRIX_MIN_CUTOFF.max(right);
                    bt[i] = -ki;
                } else {
                    cur[i] = MATRIX_MIN_CUTOFF.max(down);
                    bt[i] = kd;
                }
            }
        }
        self.alt.clear();
        self.alt.extend_from_slice(alternate);
        self.valid = alternate.len();
    }

    /// Align `alternate` to the reference: its CIGAR and the offset on the
    /// reference, as `SmithWatermanJavaAligner.align` returns them.
    pub fn align(&mut self, alternate: &[u8]) -> (Cigar, usize) {
        assert!(!alternate.is_empty());
        let reference = &self.reference;
        let ovh = self.ovh;
        if matches!(ovh, Overhang::SoftClip | Overhang::Ignore)
            && let Some(i) = last_index_of(reference, alternate)
        {
            return (vec![(Op::M, alternate.len() as u32)], i);
        }
        let (rows, columns) = (reference.len(), alternate.len());
        let banded = with_band(reference, alternate, self.p, ovh, |band| {
            trace_back(
                (rows, columns),
                ovh,
                |i, j| band.end_score(i, j),
                |i, j| band.back(i, j),
            )
        });
        banded.unwrap_or_else(|| self.align_full(alternate))
    }

    /// `align` with the whole matrix.
    fn align_full(&mut self, alternate: &[u8]) -> (Cigar, usize) {
        self.prepare();
        let ovh = self.ovh;
        #[cfg(target_arch = "x86_64")]
        let use_simd = self.simd.is_some() && !self.scalar_only();
        #[cfg(not(target_arch = "x86_64"))]
        let use_simd = false;
        if use_simd {
            #[cfg(target_arch = "x86_64")]
            {
                let (p, ovh) = (self.p, self.ovh);
                let simd = self.simd.as_mut().unwrap();
                // SAFETY: `simd` exists only where the CPU has AVX-512F.
                unsafe { simd.fill(&self.reference, p, ovh, alternate) };
            }
        } else {
            self.fill(alternate);
        }
        let nrow = self.reference.len() + 1;
        let ncol = alternate.len() + 1;
        let sw = |i: usize, j: usize| -> i32 {
            #[cfg(target_arch = "x86_64")]
            if use_simd {
                let s = self.simd.as_ref().unwrap();
                return s.sw[s.at(j, i)];
            }
            if j == 0 {
                self.sw[i]
            } else if i == 0 {
                self.top(j)
            } else {
                self.sw[j * nrow + i]
            }
        };
        let bt = |i: usize, j: usize| -> i32 {
            #[cfg(target_arch = "x86_64")]
            if use_simd {
                let s = self.simd.as_ref().unwrap();
                return s.bt[s.at(j, i)];
            }
            self.bt[j * nrow + i]
        };
        trace_back((nrow - 1, ncol - 1), ovh, sw, bt)
    }
}

/// The end of the best alignment and its CIGAR and offset, from the scores
/// `sw(i, j)` of the last row and column and the traceback `bt(i, j)`.
fn trace_back(
    (ref_len, alt_len): (usize, usize),
    ovh: Overhang,
    sw: impl Fn(usize, usize) -> i32,
    bt: impl Fn(usize, usize) -> i32,
) -> (Cigar, usize) {
    let mut p1 = 0usize;
    let p2_init = alt_len;
    let mut p2 = p2_init;
    let mut maxscore = i32::MIN;
    let mut seg = 0usize;
    if ovh == Overhang::Indel {
        p1 = ref_len;
        p2 = alt_len;
    } else {
        for i in 1..=ref_len {
            let s = sw(i, alt_len);
            if s >= maxscore {
                p1 = i;
                maxscore = s;
            }
        }
        if ovh != Overhang::LeadingIndel {
            for j in 1..=alt_len {
                let s = sw(ref_len, j);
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
        let btr = bt(p1, p2);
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
    let offset = match ovh {
        Overhang::SoftClip => {
            lce.push((state, seg as u32));
            if p2 > 0 {
                lce.push((Op::S, p2 as u32));
            }
            p1
        }
        Overhang::Ignore => {
            lce.push((state, (seg + p2) as u32));
            p1.wrapping_sub(p2)
        }
        _ => {
            lce.push((state, seg as u32));
            if p1 > 0 {
                lce.push((Op::D, p1 as u32));
            } else if p2 > 0 {
                lce.push((Op::I, p2 as u32));
            }
            0
        }
    };
    lce.reverse();
    (lce, offset)
}

/// AVX-512 fill for `SwAligner`: the same cells, 16 alternate columns at a
/// time. At step t lane l holds row t-l of column j0+l; the vertical gap
/// state stays in its lane, while the cell to the left, the diagonal cell
/// and the horizontal gap state of a row come from the lane before (lane 0
/// reads column j0-1 from memory). Integer operations, so the cells are
/// exactly the scalar ones. Cells are kept in a diagonal layout, cell (j, r)
/// at `(j + r) * c + j`, so each step is one masked store per matrix and the
/// columns of a shared prefix are reused as in the scalar fill.
#[cfg(target_arch = "x86_64")]
struct SwAvx512 {
    /// Reference bases reversed and padded: row r reads `nrow - 1 - r + W`.
    refrev: Vec<i32>,
    /// Column 0 (scores; its gap state is LOW/0).
    col0: Vec<i32>,
    c: usize,
    /// Column 0 of this reference is in `sw` (the buffers may come from an
    /// earlier aligner on this thread).
    col0_ready: bool,
    alt: Vec<u8>,
    valid: usize,
    /// Scores and traceback, cell (j, r) at `(j + r) * c + j`.
    sw: Vec<i32>,
    bt: Vec<i32>,
    /// Horizontal gap state of the block edges, `nrow` cells each: edge 0 is
    /// column 0, edge b + 1 the last column of block b.
    gap_h: Vec<i32>,
    gap_size_h: Vec<i32>,
}

/// Buffers of the last `SwAvx512` dropped on this thread, so the next
/// aligner (one per assembly region) neither allocates nor clears them.
/// Stale cells are never read: every cell is written before it is used.
#[cfg(target_arch = "x86_64")]
type SwBuffers = (usize, Vec<i32>, Vec<i32>, Vec<i32>, Vec<i32>);

#[cfg(target_arch = "x86_64")]
thread_local! {
    static SW_BUFFERS: std::cell::RefCell<Option<SwBuffers>> =
        const { std::cell::RefCell::new(None) };
}

#[cfg(target_arch = "x86_64")]
impl Drop for SwAvx512 {
    fn drop(&mut self) {
        let bufs = (
            self.c,
            std::mem::take(&mut self.sw),
            std::mem::take(&mut self.bt),
            std::mem::take(&mut self.gap_h),
            std::mem::take(&mut self.gap_size_h),
        );
        SW_BUFFERS.with(|b| *b.borrow_mut() = Some(bufs));
    }
}

#[cfg(target_arch = "x86_64")]
impl SwAvx512 {
    const W: usize = 16;

    fn new(reference: &[u8], col0: &[i32]) -> Self {
        let nrow = reference.len() + 1;
        let w = Self::W;
        let mut refrev = vec![-1i32; nrow + 2 * w];
        for r in 1..nrow {
            refrev[nrow - 1 - r + w] = i32::from(reference[r - 1]);
        }
        let (c, sw, bt, gap_h, gap_size_h) = SW_BUFFERS
            .with(|b| b.borrow_mut().take())
            .unwrap_or_default();
        Self {
            refrev,
            col0: col0.to_vec(),
            c,
            col0_ready: false,
            alt: Vec::new(),
            valid: 0,
            sw,
            bt,
            gap_h,
            gap_size_h,
        }
    }

    #[inline(always)]
    fn at(&self, j: usize, r: usize) -> usize {
        (j + r) * self.c + j
    }

    /// # Safety
    /// The CPU must support AVX-512F.
    #[target_feature(enable = "avx512f")]
    unsafe fn fill(&mut self, reference: &[u8], p: SwParams, ovh: Overhang, alternate: &[u8]) {
        use std::arch::x86_64::*;
        const W: usize = SwAvx512::W;
        let nrow = reference.len() + 1;
        let ncol = alternate.len() + 1;
        let shared = self
            .alt
            .iter()
            .zip(alternate)
            .take(self.valid)
            .take_while(|(a, b)| a == b)
            .count();
        // Blocks start at columns 1, W + 1, 2W + 1, ...; reuse whole blocks.
        let mut b_start = shared / W;
        if self.c < ncol + W {
            // A wider layout: start over (column 0 included).
            self.c = (ncol + W).max(self.c * 5 / 4);
            self.col0_ready = false;
        }
        let need = (nrow + self.c + 1) * self.c;
        if self.sw.len() < need {
            self.sw.resize(need, 0);
            self.bt.resize(need, 0);
        }
        if !self.col0_ready {
            for r in 0..nrow {
                let a = self.at(0, r);
                self.sw[a] = self.col0[r];
            }
            self.col0_ready = true;
            b_start = 0;
        }
        let nb = (ncol - 1).div_ceil(W);
        if self.gap_h.len() < (nb + 1) * nrow {
            self.gap_h.resize((nb + 1) * nrow, 0);
            self.gap_size_h.resize((nb + 1) * nrow, 0);
        }
        if b_start == 0 {
            // Edge 0 is column 0: no horizontal gap yet.
            self.gap_h[..nrow].fill(LOW);
            self.gap_size_h[..nrow].fill(0);
        }
        let indel = matches!(ovh, Overhang::Indel | Overhang::LeadingIndel);
        let top = |j: usize| -> i32 {
            if indel {
                p.open + (j as i32 - 1) * p.extend
            } else {
                0
            }
        };
        #[inline]
        #[target_feature(enable = "avx512f")]
        fn shift(v: __m512i, s: i32) -> __m512i {
            _mm512_alignr_epi32::<15>(v, _mm512_set1_epi32(s))
        }
        let vm = _mm512_set1_epi32(p.m);
        let vx = _mm512_set1_epi32(p.x);
        let vopen = _mm512_set1_epi32(p.open);
        let vext = _mm512_set1_epi32(p.extend);
        let one = _mm512_set1_epi32(1);
        let cutoff = _mm512_set1_epi32(MATRIX_MIN_CUTOFF);
        let zero = _mm512_setzero_si512();
        let c = self.c;
        let at = |j: usize, r: usize| (j + r) * c + j;
        for b in b_start..nb {
            let j0 = b * W + 1;
            let w = W.min(ncol - j0);
            let mut alt = [-2i32; W];
            let mut tops = [0i32; W];
            for l in 0..w {
                let j = j0 + l;
                alt[l] = i32::from(alternate[j - 1]);
                tops[l] = top(j);
                let a = at(j, 0);
                self.sw[a] = tops[l];
                self.bt[a] = 0;
            }
            // Raw pointers, so the loop keeps them in registers.
            let (psw, pbt) = (self.sw.as_mut_ptr(), self.bt.as_mut_ptr());
            let (pgh, pgs) = (self.gap_h.as_mut_ptr(), self.gap_size_h.as_mut_ptr());
            let prefrev = self.refrev.as_ptr();
            let ein = b * nrow;
            let eout = (b + 1) * nrow;
            // SAFETY: both arrays hold W i32 values.
            let (av, tv) = unsafe {
                (
                    _mm512_loadu_si512(alt.as_ptr().cast()),
                    _mm512_loadu_si512(tops.as_ptr().cast()),
                )
            };
            let mut c1 = tv;
            // Step t's diagonal input is step t - 1's left input (the
            // diagonal t - 2 shifted, with column j0 - 1 row t - 1).
            // SAFETY: column j0 - 1 row 0 is inside the layout.
            let mut prev_left = shift(c1, unsafe { *psw.add(at(j0 - 1, 0)) });
            let mut gv = _mm512_set1_epi32(LOW);
            let mut sv = zero;
            let mut h1 = _mm512_set1_epi32(LOW);
            let mut hs1 = zero;
            for t in 1..nrow - 1 + w {
                let bb = nrow - 1 + W - t;
                // SAFETY: `bb + W <= nrow + 2W`, the padded length; column
                // j0 - 1 rows t - 1 and t lie inside the layout, and its gap
                // state is edge b (read only while row t is a real row).
                let (rv, s1, g1, gs1) = unsafe {
                    let (g1, gs1) = if t < nrow {
                        (*pgh.add(ein + t), *pgs.add(ein + t))
                    } else {
                        (LOW, 0)
                    };
                    (
                        _mm512_loadu_si512(prefrev.add(bb).cast()),
                        *psw.add(at(j0 - 1, t)),
                        g1,
                        gs1,
                    )
                };
                // Column j0 - 1 feeds lane 0: rows t - 1 and t.
                let diag_in = prev_left;
                let left = shift(c1, s1);
                prev_left = left;
                let gh_in = shift(h1, g1);
                let gs_in = shift(hs1, gs1);
                let eq = _mm512_cmpeq_epi32_mask(rv, av);
                let diag = _mm512_add_epi32(diag_in, _mm512_mask_blend_epi32(eq, vx, vm));
                // Vertical gap (this column).
                let pg = _mm512_add_epi32(c1, vopen);
                let gv1 = _mm512_add_epi32(gv, vext);
                let open_v = _mm512_cmpgt_epi32_mask(pg, gv1);
                let ngv = _mm512_mask_blend_epi32(open_v, gv1, pg);
                let nsv = _mm512_mask_blend_epi32(open_v, _mm512_add_epi32(sv, one), one);
                // Horizontal gap (this row, from the column before).
                let pg2 = _mm512_add_epi32(left, vopen);
                let gh1 = _mm512_add_epi32(gh_in, vext);
                let open_h = _mm512_cmpgt_epi32_mask(pg2, gh1);
                let ngh = _mm512_mask_blend_epi32(open_h, gh1, pg2);
                let ngs = _mm512_mask_blend_epi32(open_h, _mm512_add_epi32(gs_in, one), one);
                let take_diag =
                    _mm512_cmpge_epi32_mask(diag, ngv) & _mm512_cmpge_epi32_mask(diag, ngh);
                let take_right = !take_diag & _mm512_cmpge_epi32_mask(ngh, ngv);
                let best = _mm512_mask_blend_epi32(
                    take_diag,
                    _mm512_mask_blend_epi32(take_right, ngv, ngh),
                    diag,
                );
                let cur = _mm512_max_epi32(cutoff, best);
                let btv = _mm512_mask_blend_epi32(
                    take_diag,
                    _mm512_mask_blend_epi32(take_right, nsv, _mm512_sub_epi32(zero, ngs)),
                    zero,
                );
                let lo = t.saturating_sub(nrow - 1);
                let hi = w.min(t);
                let mask: __mmask16 = (((1u32 << hi) - 1) & !((1u32 << lo) - 1)) as u16;
                let o = at(j0, t);
                // SAFETY: lanes in `mask` are cells (j0 + l, t - l) with
                // j0 + l < ncol and 1 <= t - l < nrow, inside the layout.
                unsafe {
                    _mm512_mask_storeu_epi32(psw.add(o).cast(), mask, cur);
                    _mm512_mask_storeu_epi32(pbt.add(o).cast(), mask, btv);
                }
                // Lane W - 1 is the block's last column: keep its gap state
                // as edge b + 1.
                if w == W && t >= W && t - (W - 1) < nrow {
                    let e = eout + t - (W - 1);
                    // SAFETY: only lane W - 1 is written, at `e`, inside the edges.
                    unsafe {
                        let k: __mmask16 = 1 << (W - 1);
                        _mm512_mask_storeu_epi32(
                            pgh.wrapping_add(e).wrapping_sub(W - 1).cast(),
                            k,
                            ngh,
                        );
                        _mm512_mask_storeu_epi32(
                            pgs.wrapping_add(e).wrapping_sub(W - 1).cast(),
                            k,
                            ngs,
                        );
                    }
                }
                if lo == 0 && hi == W {
                    // Every lane is active (most steps).
                    c1 = cur;
                    gv = ngv;
                    sv = nsv;
                    h1 = ngh;
                    hs1 = ngs;
                } else {
                    c1 = _mm512_mask_mov_epi32(c1, mask, cur);
                    gv = _mm512_mask_mov_epi32(gv, mask, ngv);
                    sv = _mm512_mask_mov_epi32(sv, mask, nsv);
                    h1 = _mm512_mask_mov_epi32(h1, mask, ngh);
                    hs1 = _mm512_mask_mov_epi32(hs1, mask, ngs);
                }
            }
        }
        self.alt.clear();
        self.alt.extend_from_slice(alternate);
        self.valid = alternate.len();
    }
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

const PAD: usize = 10;

/// `CigarUtils.calculateCigar` against one reference for many haplotypes,
/// reusing the Smith-Waterman columns of a shared prefix (see `SwAligner`).
pub struct CigarCalculator {
    refs: Vec<u8>,
    aligner: SwAligner,
}

impl CigarCalculator {
    pub fn new(refs: &[u8], p: SwParams, ovh: Overhang) -> Self {
        let mut pref = vec![b'N'; PAD];
        pref.extend_from_slice(refs);
        pref.extend(std::iter::repeat_n(b'N', PAD));
        Self {
            refs: refs.to_vec(),
            aligner: SwAligner::new(&pref, p, ovh),
        }
    }

    /// GATK `CigarUtils.calculateCigar`; `None` is an alignment failure.
    pub fn cigar(&mut self, alt: &[u8]) -> Option<Cigar> {
        let refs = &self.refs;
        if alt.is_empty() {
            return Some(vec![(Op::D, refs.len() as u32)]);
        }
        if refs.as_slice() == alt {
            return Some(vec![(Op::M, refs.len() as u32)]);
        }
        let mut palt = vec![b'N'; PAD];
        palt.extend_from_slice(alt);
        palt.extend(std::iter::repeat_n(b'N', PAD));
        let (c, offset) = self.aligner.align(&palt);
        finish_cigar(refs, alt, &palt, c, offset)
    }
}

/// GATK `CigarUtils.calculateCigar`; `None` is an alignment failure.
pub fn calculate_cigar(refs: &[u8], alt: &[u8], p: SwParams, ovh: Overhang) -> Option<Cigar> {
    CigarCalculator::new(refs, p, ovh).cigar(alt)
}

fn finish_cigar(refs: &[u8], alt: &[u8], palt: &[u8], c: Cigar, offset: usize) -> Option<Cigar> {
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

    /// The row-by-row aligner that `SwAligner` replaced, kept to check it.
    fn sw_align_rowwise(
        reference: &[u8],
        alternate: &[u8],
        p: SwParams,
        ovh: Overhang,
    ) -> (Cigar, usize) {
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
        let offset = match ovh {
            Overhang::SoftClip => {
                lce.push((state, seg as u32));
                if p2 > 0 {
                    lce.push((Op::S, p2 as u32));
                }
                p1
            }
            Overhang::Ignore => {
                lce.push((state, (seg + p2) as u32));
                p1.wrapping_sub(p2)
            }
            _ => {
                lce.push((state, seg as u32));
                if p1 > 0 {
                    lce.push((Op::D, p1 as u32));
                } else if p2 > 0 {
                    lce.push((Op::I, p2 as u32));
                }
                0
            }
        };
        lce.reverse();
        (lce, offset)
    }

    /// The column-by-column aligner (AVX-512 where the CPU has it, and the
    /// scalar fill), reused across sorted alternates with shared prefixes,
    /// gives the same alignments as the row-by-row one.
    #[test]
    fn sw_aligner_matches_rowwise() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let params = [HAP_TO_REF, STANDARD_NGS, READ_TO_HAP];
        let ovhs = [
            Overhang::SoftClip,
            Overhang::Indel,
            Overhang::LeadingIndel,
            Overhang::Ignore,
        ];
        for round in 0..300 {
            let n = 20 + rnd(80) as usize;
            let reference: Vec<u8> = (0..n).map(|_| b"ACGT"[rnd(4) as usize]).collect();
            let p = params[round % 3];
            let ovh = ovhs[(round / 3) % 4];
            let mut alts: Vec<Vec<u8>> = Vec::new();
            for _ in 0..12 {
                let mut a = reference.clone();
                for _ in 0..1 + rnd(4) {
                    let k = rnd(a.len() as u64) as usize;
                    match rnd(3) {
                        0 => a[k] = b"ACGT"[rnd(4) as usize],
                        1 => {
                            a.insert(k, b"ACGT"[rnd(4) as usize]);
                        }
                        _ if a.len() > 5 => {
                            a.remove(k);
                        }
                        _ => {}
                    }
                }
                alts.push(a);
            }
            alts.sort();
            let mut al = SwAligner::new(&reference, p, ovh);
            let mut scalar = SwAligner::new(&reference, p, ovh);
            scalar.scalar_only = true;
            for a in &alts {
                let want = sw_align_rowwise(&reference, a, p, ovh);
                assert_eq!(al.align(a), want);
                if last_index_of(&reference, a).is_none() {
                    assert_eq!(al.align_full(a), want);
                    assert_eq!(scalar.align_full(a), want);
                }
            }
        }
    }

    /// Alternates that are a few or many changes away from the reference, or only
    /// a part of it, with repeats that make many alignments equally good. The
    /// band must give the full matrix's choice among them, or leave it to that.
    #[test]
    fn banded_alignments_are_those_of_the_full_matrix() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        let mut in_band = [0; 3];
        for round in 0..6000 {
            let alphabet: &[u8] = [&b"ACGT"[..], b"ACGTN", b"AC", b"AAAAAC"][rnd(4)];
            let longest = [6, 200, 200][rnd(3)];
            let unit = 1 + rnd(longest);
            let unit: Vec<u8> = (0..unit).map(|_| alphabet[rnd(alphabet.len())]).collect();
            let n = 1 + rnd(300);
            let mut reference: Vec<u8> = unit.iter().cycle().take(n).copied().collect();
            for _ in 0..rnd(1 + n / 10) {
                reference[rnd(n)] = alphabet[rnd(alphabet.len())];
            }
            let mut a = reference.clone();
            let most = [3, 6, 40][rnd(3)];
            for _ in 0..rnd(most) {
                let k = rnd(a.len());
                let longest = [2, 12, 40][rnd(3)];
                let len = 1 + rnd(longest);
                match rnd(4) {
                    0 | 1 => a[k] = alphabet[rnd(alphabet.len())],
                    2 => {
                        let new: Vec<u8> =
                            (0..len).map(|_| alphabet[rnd(alphabet.len())]).collect();
                        a.splice(k..k, new);
                    }
                    _ if a.len() > len => {
                        a.drain(k..(k + len).min(a.len()));
                    }
                    _ => {}
                }
                if a.is_empty() {
                    a.push(b'A');
                }
            }
            if rnd(4) == 0 {
                a.truncate(1 + rnd(a.len()));
            }
            let p = match rnd(4) {
                3 => SwParams {
                    m: 1 + rnd(30) as i32,
                    x: 1 - rnd(40) as i32,
                    open: -(rnd(60) as i32),
                    extend: -(rnd(20) as i32),
                },
                k => [HAP_TO_REF, STANDARD_NGS, READ_TO_HAP][k],
            };
            let k = round % 3;
            let ovh = [Overhang::SoftClip, Overhang::LeadingIndel, Overhang::Ignore][k];
            let ends = (reference.len(), a.len());
            super::super::band::tests::PORTABLE.set(rnd(3) == 0);
            let banded = with_band(&reference, &a, p, ovh, |band| {
                trace_back(
                    ends,
                    ovh,
                    |i, j| band.end_score(i, j),
                    |i, j| band.back(i, j),
                )
            });
            if let Some(got) = banded {
                in_band[k] += 1;
                let mut full = SwAligner::new(&reference, p, ovh);
                full.scalar_only = true;
                assert_eq!(got, full.align_full(&a), "{p:?} {ovh:?}");
            }
        }
        assert!(in_band.iter().all(|&n| n > 500), "{in_band:?}");
    }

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
