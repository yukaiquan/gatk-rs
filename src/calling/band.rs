//! Smith-Waterman in a band around the main diagonal, for alternates that are
//! nearly the reference: haplotypes and dangling ends.
//!
//! The band gives the alignment of the full matrix, ties included, or none. A
//! path that leaves the band loses at least the matches of the bases it skips, so
//! its score has a limit; when the best score in the band is above that limit, all
//! paths with the best score are inside. The cells on them see the same operands as
//! in the full matrix, and every other operand is lower than the one they choose.
use super::gsw::{Overhang, SwParams};
use std::cell::RefCell;

/// Cells of one step that are computed together.
const LANES: usize = 16;
/// The widest band tried, in lanes for each of its two halves.
const MAX_LANES: usize = 64;
/// Below every score that a cell can have.
const LOW: i32 = i32::MIN / 2;
const MATRIX_MIN_CUTOFF: i32 = -100_000_000;
/// Scores of this size cannot overflow, and are below the cutoff's reach.
const MAX_PARAM: i32 = 10_000;
const MAX_LEN: usize = 5_000;

/// The state of the cells last computed on every second diagonal of the band,
/// with room for a diagonal before the first and two after the last.
#[derive(Clone, Default)]
struct Half {
    score: Vec<i32>,
    /// Best score that ends in a vertical or horizontal gap, and the gap's size.
    down: Vec<i32>,
    down_size: Vec<i32>,
    right: Vec<i32>,
    right_size: Vec<i32>,
}

impl Half {
    fn reset(&mut self, n: usize) {
        for (v, x) in [
            (&mut self.score, LOW),
            (&mut self.down, LOW),
            (&mut self.down_size, 0),
            (&mut self.right, LOW),
            (&mut self.right_size, 0),
        ] {
            v.clear();
            v.resize(n + LANES, x);
        }
    }
}

/// A filled band: cells (i, j) of the matrix (reference row, alternate column)
/// with `lo <= i - j < lo + 2 * n`.
#[derive(Default)]
pub struct Band {
    lo: i64,
    /// Diagonals in each half.
    n: usize,
    /// The halves with the diagonals `lo`, `lo + 2`, ... and `lo + 1`, `lo + 3`, ...
    halves: [Half; 2],
    /// Traceback, `n` cells for each `i + j`.
    back: Vec<i32>,
    /// The reference, and the alternate reversed, with room on both sides.
    reference: Vec<u8>,
    reversed: Vec<u8>,
    /// Do without the vector kernels (tests).
    #[cfg(test)]
    portable: bool,
}

#[cfg(test)]
pub mod tests {
    thread_local! {
        /// Fill bands without the vector kernels.
        pub static PORTABLE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
}

thread_local! {
    static BAND: RefCell<Band> = RefCell::default();
}

/// Call `done` with a band that holds every best alignment, if a narrow one does.
pub fn with_band<T>(
    reference: &[u8],
    alternate: &[u8],
    p: SwParams,
    ovh: Overhang,
    done: impl FnOnce(&Band) -> T,
) -> Option<T> {
    let sizes = [p.m, p.x, p.open, p.extend].map(|x| x.abs() <= MAX_PARAM);
    let usual = p.m > 0 && p.x <= p.m && p.open <= 0 && p.extend <= 0;
    let long = reference.len().max(alternate.len()) > MAX_LEN;
    if !usual || long || sizes.contains(&false) || ovh == Overhang::Indel {
        return None;
    }
    BAND.with(|band| {
        let band = &mut *band.borrow_mut();
        #[cfg(test)]
        (band.portable = tests::PORTABLE.get());
        let limit = Limit::new(reference.len(), alternate.len(), p, ovh);
        // The ends of the alignment are free, or its start is in the corner.
        let shift = if ovh == Overhang::LeadingIndel {
            0
        } else {
            reference.len() as i64 - alternate.len() as i64
        };
        let (mut first, mut last) = (shift.min(0), shift.max(0));
        for _ in 0..2 {
            let n = ((last - first) as usize / 2 + 1).next_multiple_of(LANES);
            if n > MAX_LANES {
                return None;
            }
            let spare = 2 * n as i64 - (last - first + 1);
            let lo = first - spare / 2;
            band.fill(reference, alternate, p, ovh, lo, n);
            let best = band.best(reference.len(), alternate.len(), ovh);
            (first, last) = limit.reach(best);
            if lo <= first && last < lo + 2 * n as i64 {
                return Some(done(band));
            }
        }
        None
    })
}

/// How good a path can be that touches a diagonal.
struct Limit {
    rows: i64,
    columns: i64,
    p: SwParams,
    corner: bool,
}

impl Limit {
    fn new(rows: usize, columns: usize, p: SwParams, ovh: Overhang) -> Self {
        Self {
            rows: rows as i64,
            columns: columns as i64,
            p,
            corner: ovh == Overhang::LeadingIndel,
        }
    }

    /// The limit on diagonal `d` (`i - j`); it only falls away from 0.
    fn of(&self, d: i64) -> i64 {
        // Up to cell (i, j) at most min(i, j) bases match, and after it at most
        // as many as are left of the shorter sequence.
        let matches = (self.rows - d.max(0)).min(self.columns + d.min(0));
        let mut limit = matches * i64::from(self.p.m);
        if self.corner && d != 0 {
            // From the corner there is no way here but gaps.
            let further = i64::from(self.p.open.max(self.p.extend));
            limit += i64::from(self.p.open) + (d.abs() - 1) * further;
        }
        limit
    }

    /// The first and last diagonal that a path with a score of `best` or more
    /// can touch.
    fn reach(&self, best: i32) -> (i64, i64) {
        let best = i64::from(best);
        let past = 2 * MAX_LANES as i64;
        let last = (0..past).find(|&d| self.of(d + 1) < best).unwrap_or(past);
        let first = (0..past).find(|&d| self.of(-d - 1) < best).unwrap_or(past);
        (-first, last)
    }
}

impl Band {
    fn fill(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: SwParams,
        ovh: Overhang,
        lo: i64,
        n: usize,
    ) {
        (self.lo, self.n) = (lo, n);
        // A cell outside of the matrix compares bases that never match.
        let room = 2 * n + 1;
        self.reference.clear();
        self.reference.resize(room, 0);
        self.reference.extend_from_slice(reference);
        self.reference.resize(reference.len() + 2 * room, 0);
        self.reversed.clear();
        self.reversed.resize(room, 1);
        self.reversed.extend(alternate.iter().rev());
        self.reversed.resize(alternate.len() + 2 * room, 1);
        // Row 0 and column 0.
        for (odd, half) in self.halves.iter_mut().enumerate() {
            half.reset(n);
            for k in 0..n {
                let from_corner = (lo + 2 * k as i64 + odd as i64).abs() as i32;
                half.score[k + 1] = if ovh == Overhang::LeadingIndel && from_corner > 0 {
                    p.open + (from_corner - 1) * p.extend
                } else {
                    0
                };
            }
        }
        let steps = reference.len() + alternate.len() + 1;
        if self.back.len() < steps * n {
            self.back.resize(steps * n, 0);
        }
        #[cfg(test)]
        if self.portable {
            return self.run(reference.len(), alternate.len(), p);
        }
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("avx512f") {
                let ends = (reference.len(), alternate.len());
                // SAFETY: the CPU has the feature, and the band has `n` lanes.
                return unsafe {
                    match n / LANES {
                        1 => self.run_avx512::<1>(ends, p),
                        2 => self.run_avx512::<2>(ends, p),
                        3 => self.run_avx512::<3>(ends, p),
                        _ => self.run_avx512::<4>(ends, p),
                    }
                };
            }
            if std::arch::is_x86_feature_detected!("avx2") {
                // SAFETY: the CPU has the feature.
                return unsafe { self.run_avx2(reference.len(), alternate.len(), p) };
            }
        }
        self.run(reference.len(), alternate.len(), p);
    }

    /// The same as `run`, for a band of `V` vectors in each half. The state stays
    /// in registers: read back from memory one lane off from where it was written,
    /// it would come late.
    ///
    /// # Safety
    /// The CPU must support AVX-512F, and `n` be `V * LANES`.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f")]
    unsafe fn run_avx512<const V: usize>(&mut self, ends: (usize, usize), p: SwParams) {
        use std::arch::x86_64::*;
        type Lane<const V: usize> = [__m512i; V];
        /// The lanes one below, with `LOW` or 0 before the first.
        #[inline]
        #[target_feature(enable = "avx512f")]
        fn below<const V: usize>(v: &Lane<V>, i: usize, low: __m512i) -> __m512i {
            let before = if i == 0 { low } else { v[i - 1] };
            _mm512_alignr_epi32::<15>(v[i], before)
        }
        #[inline]
        #[target_feature(enable = "avx512f")]
        fn above<const V: usize>(v: &Lane<V>, i: usize, low: __m512i) -> __m512i {
            let after = if i + 1 == V { low } else { v[i + 1] };
            _mm512_alignr_epi32::<1>(after, v[i])
        }
        assert_eq!(self.n, V * LANES);
        let (lo, n) = (self.lo, self.n);
        let (rows, columns) = (ends.0 as i64, ends.1 as i64);
        let room = (2 * n + 1) as i64;
        let steps = (rows + columns + 1) as usize;
        assert!(self.back.len() >= steps * n);
        let (low, zero) = (_mm512_set1_epi32(LOW), _mm512_setzero_si512());
        let one = _mm512_set1_epi32(1);
        let (same, differs) = (_mm512_set1_epi32(p.m), _mm512_set1_epi32(p.x));
        let (opens, extends) = (_mm512_set1_epi32(p.open), _mm512_set1_epi32(p.extend));
        let cutoff = _mm512_set1_epi32(MATRIX_MIN_CUTOFF);
        // Of the diagonals lo, lo + 2, ... and lo + 1, lo + 3, ...
        let mut score = [[zero; V]; 2];
        for (half, score) in self.halves.iter().zip(&mut score) {
            for (i, x) in score.iter_mut().enumerate() {
                let lanes: &Lanes = half.score[1 + i * LANES..].first_chunk().unwrap();
                // SAFETY: `lanes` are 16 values.
                *x = unsafe { _mm512_loadu_si512(lanes.as_ptr().cast()) };
            }
        }
        let (mut down, mut down_size) = ([[low; V]; 2], [[zero; V]; 2]);
        let (mut right, mut right_size) = ([[low; V]; 2], [[zero; V]; 2]);
        for t in 2..=rows + columns {
            let own = ((t - lo) & 1) as usize;
            let other = 1 - own;
            let d0 = lo + own as i64;
            let (i0, j0) = ((t + d0) >> 1, (t - d0) >> 1);
            let from = (1 - i0).max(j0 - columns).max(0);
            let to = (rows - i0).min(j0 - 1).min(n as i64 - 1) + 1;
            if from >= to {
                continue;
            }
            let lanes = (u64::MAX >> (64 - (to - from))) << from;
            let refs = &self.reference[(room + i0 - 1) as usize..][..n];
            let alts = &self.reversed[(room + columns - j0) as usize..][..n];
            let back = &mut self.back[t as usize * n..][..n];
            for i in 0..V {
                let mask = (lanes >> (i * LANES)) as __mmask16;
                // SAFETY: each slice has `n` items, `LANES` for each `i`.
                let (r, a) = unsafe {
                    (
                        _mm_loadu_si128(refs.as_ptr().add(i * LANES).cast()),
                        _mm_loadu_si128(alts.as_ptr().add(i * LANES).cast()),
                    )
                };
                let equal =
                    _mm512_cmpeq_epi32_mask(_mm512_cvtepu8_epi32(r), _mm512_cvtepu8_epi32(a));
                let diagonal =
                    _mm512_add_epi32(score[own][i], _mm512_mask_blend_epi32(equal, differs, same));
                // The cell above is on the diagonal before, the one to the left on
                // the one after; one of them is in the same lane.
                let (up, up_gap, up_size) = if own == 0 {
                    (
                        below(&score[other], i, low),
                        below(&down[other], i, low),
                        below(&down_size[other], i, zero),
                    )
                } else {
                    (score[other][i], down[other][i], down_size[other][i])
                };
                let (left, left_gap, left_size) = if own == 0 {
                    (score[other][i], right[other][i], right_size[other][i])
                } else {
                    (
                        above(&score[other], i, low),
                        above(&right[other], i, low),
                        above(&right_size[other], i, zero),
                    )
                };
                let (open, longer) = (
                    _mm512_add_epi32(up, opens),
                    _mm512_add_epi32(up_gap, extends),
                );
                let new = _mm512_cmpgt_epi32_mask(open, longer);
                let d = _mm512_max_epi32(open, longer);
                let ds = _mm512_mask_blend_epi32(new, _mm512_add_epi32(up_size, one), one);
                let (open, longer) = (
                    _mm512_add_epi32(left, opens),
                    _mm512_add_epi32(left_gap, extends),
                );
                let new = _mm512_cmpgt_epi32_mask(open, longer);
                let r = _mm512_max_epi32(open, longer);
                let rs = _mm512_mask_blend_epi32(new, _mm512_add_epi32(left_size, one), one);
                let to_right = _mm512_cmpge_epi32_mask(r, d);
                let gap = _mm512_max_epi32(r, d);
                let gap_back = _mm512_mask_sub_epi32(ds, to_right, zero, rs);
                let straight = _mm512_cmpge_epi32_mask(diagonal, gap);
                let best = _mm512_max_epi32(_mm512_max_epi32(diagonal, gap), cutoff);
                let step = _mm512_mask_mov_epi32(gap_back, straight, zero);
                // SAFETY: `back` has `n` items.
                unsafe {
                    _mm512_mask_storeu_epi32(back.as_mut_ptr().add(i * LANES), mask, step);
                }
                score[own][i] = _mm512_mask_mov_epi32(score[own][i], mask, best);
                down[own][i] = _mm512_mask_mov_epi32(down[own][i], mask, d);
                down_size[own][i] = _mm512_mask_mov_epi32(down_size[own][i], mask, ds);
                right[own][i] = _mm512_mask_mov_epi32(right[own][i], mask, r);
                right_size[own][i] = _mm512_mask_mov_epi32(right_size[own][i], mask, rs);
            }
        }
        for (half, score) in self.halves.iter_mut().zip(&score) {
            for (i, x) in score.iter().enumerate() {
                let lanes: &mut Lanes = half.score[1 + i * LANES..].first_chunk_mut().unwrap();
                // SAFETY: `lanes` are 16 values.
                unsafe { _mm512_storeu_si512(lanes.as_mut_ptr().cast(), *x) };
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn run_avx2(&mut self, rows: usize, columns: usize, p: SwParams) {
        self.run(rows, columns, p);
    }

    /// Fill the cells one antidiagonal (`i + j = t`) after the other. The cell
    /// above is on the diagonal before, the cell to the left on the one after.
    #[inline(always)]
    fn run(&mut self, rows: usize, columns: usize, p: SwParams) {
        let (lo, n) = (self.lo, self.n);
        let (rows, columns) = (rows as i64, columns as i64);
        let room = (2 * n + 1) as i64;
        for t in 2..=rows + columns {
            let odd = ((t - lo) & 1) as usize;
            // Lane k is on diagonal d0 + 2k, in row i0 + k and column j0 - k.
            let d0 = lo + odd as i64;
            let (i0, j0) = ((t + d0) >> 1, (t - d0) >> 1);
            // The lanes with rows and columns that are in the matrix.
            let from = (1 - i0).max(j0 - columns).max(0);
            let to = (rows - i0).min(j0 - 1).min(n as i64 - 1) + 1;
            if from >= to {
                continue;
            }
            let (from, to) = (from as usize, to as usize);
            let [even_half, odd_half] = &mut self.halves;
            let (own, other) = if odd == 0 {
                (even_half, &*odd_half)
            } else {
                (odd_half, &*even_half)
            };
            // Where the diagonals before and after lane 0 are in the other half.
            let (up, left) = (odd, odd + 1);
            let back = &mut self.back[t as usize * n..][..n];
            let refs = &self.reference[(room + i0 - 1) as usize..][..n];
            let alts = &self.reversed[(room + columns - j0) as usize..][..n];
            for at in (from / LANES * LANES..to).step_by(LANES) {
                let refs: &[u8; LANES] = refs[at..].first_chunk().unwrap();
                let alts: &[u8; LANES] = alts[at..].first_chunk().unwrap();
                let new = cells(own, other, (at, up, left), refs, alts, p);
                let (a, b) = (from.max(at) - at, to.min(at + LANES) - at);
                if a == 0 && b == LANES {
                    new.put(own, back, at, 0..LANES);
                } else {
                    new.put(own, back, at, a..b);
                }
            }
        }
    }

    /// The score of cell (i, j) on the last row or column.
    pub fn end_score(&self, i: usize, j: usize) -> i32 {
        let k = i as i64 - j as i64 - self.lo;
        if (0..2 * self.n as i64).contains(&k) {
            self.halves[(k & 1) as usize].score[(k >> 1) as usize + 1]
        } else {
            LOW
        }
    }

    /// The traceback of cell (i, j).
    pub fn back(&self, i: usize, j: usize) -> i32 {
        let k = (i as i64 - j as i64 - self.lo) >> 1;
        self.back[(i + j) * self.n + k as usize]
    }

    /// The best score at an end that the overhang strategy allows.
    fn best(&self, rows: usize, columns: usize, ovh: Overhang) -> i32 {
        let column = (1..=rows).map(|i| self.end_score(i, columns));
        let row = (1..=columns).map(|j| self.end_score(rows, j));
        let row = row.filter(|_| ovh != Overhang::LeadingIndel);
        column.chain(row).max().unwrap_or(LOW)
    }
}

type Lanes = [i32; LANES];

/// Newly computed cells.
struct Cells {
    score: Lanes,
    down: Lanes,
    down_size: Lanes,
    right: Lanes,
    right_size: Lanes,
    back: Lanes,
}

impl Cells {
    #[inline(always)]
    fn put(&self, half: &mut Half, back: &mut [i32], at: usize, lanes: std::ops::Range<usize>) {
        let to = at + 1 + lanes.start..at + 1 + lanes.end;
        half.score[to.clone()].copy_from_slice(&self.score[lanes.clone()]);
        half.down[to.clone()].copy_from_slice(&self.down[lanes.clone()]);
        half.down_size[to.clone()].copy_from_slice(&self.down_size[lanes.clone()]);
        half.right[to.clone()].copy_from_slice(&self.right[lanes.clone()]);
        half.right_size[to].copy_from_slice(&self.right_size[lanes.clone()]);
        back[at + lanes.start..at + lanes.end].copy_from_slice(&self.back[lanes]);
    }
}

/// `LANES` cells from lane `at` on, with the operations of `SwAligner::fill`.
#[inline(always)]
fn cells(
    own: &Half,
    other: &Half,
    (at, up, left): (usize, usize, usize),
    refs: &[u8; LANES],
    alts: &[u8; LANES],
    p: SwParams,
) -> Cells {
    #[inline(always)]
    fn get(v: &[i32], at: usize) -> &Lanes {
        v[at..].first_chunk().unwrap()
    }
    let before = get(&own.score, at + 1);
    let (above, above_gap) = (get(&other.score, at + up), get(&other.down, at + up));
    let above_size = get(&other.down_size, at + up);
    let (beside, beside_gap) = (get(&other.score, at + left), get(&other.right, at + left));
    let beside_size = get(&other.right_size, at + left);
    let mut new = Cells {
        score: [0; LANES],
        down: [0; LANES],
        down_size: [0; LANES],
        right: [0; LANES],
        right_size: [0; LANES],
        back: [0; LANES],
    };
    for l in 0..LANES {
        let diagonal = before[l] + if refs[l] == alts[l] { p.m } else { p.x };
        let (open, longer) = (above[l] + p.open, above_gap[l] + p.extend);
        let down = if open > longer { open } else { longer };
        let down_size = if open > longer { 1 } else { above_size[l] + 1 };
        let (open, longer) = (beside[l] + p.open, beside_gap[l] + p.extend);
        let right = if open > longer { open } else { longer };
        let right_size = if open > longer { 1 } else { beside_size[l] + 1 };
        let gap = if right >= down { right } else { down };
        let gap_back = if right >= down {
            -right_size
        } else {
            down_size
        };
        let score = if diagonal >= gap { diagonal } else { gap };
        new.score[l] = score.max(MATRIX_MIN_CUTOFF);
        new.back[l] = if diagonal >= gap { 0 } else { gap_back };
        (new.down[l], new.down_size[l]) = (down, down_size);
        (new.right[l], new.right_size[l]) = (right, right_size);
    }
    new
}
