//! Bit-exact model of the Intel GKL 0.9.1 PairHMM that GATK 4.7 uses on
//! AVX-512 machines (`compute_full_prob_avx512s`, with the double-precision
//! kernel as fallback when the float result is below 1e-28).
//!
//! The vector kernel walks anti-diagonals, but every cell is computed from
//! its neighbours with the same operations in the same order, so a scalar
//! column walk gives the same bits. The compiled kernel fuses some products
//! into FMAs; the formulas below follow its machine code:
//!
//! ```text
//! M = fma(Y', gapM, fma(X', gapM, M'·mm)) · prior    (', previous row and column)
//! X = fma(X↑, xx, M↑·mx)                             (↑, previous row)
//! Y = fma(Y←, yy, M←·my)                             (←, previous column)
//! ```
//!
//! The last row is summed column by column (M and X separately, then added),
//! and the float result is reported as `log10f(sum) - log10f(2^120)`.
//!
//! GKL is Copyright (c) 2016-2024 Intel Corporation, under the MIT License; see
//! docs/third-party-notices/GKL-0.9.1-LICENSE.txt.
use std::sync::OnceLock;

const MAX_QUAL: usize = 254;
const JACOBIAN_TOLERANCE: f64 = 8.0;
const JACOBIAN_STEP: f64 = 0.0001;
const JACOBIAN_SIZE: usize = (JACOBIAN_TOLERANCE / JACOBIAN_STEP) as usize + 1;
const MIN_ACCEPTED: f32 = 1e-28;

struct Tables<T> {
    ph2pr: [T; 128],
    mm: Vec<T>,
    initial: T,
    log10_initial: T,
}

fn black<T>(x: T) -> T {
    std::hint::black_box(x)
}

fn float_tables() -> &'static Tables<f32> {
    static T: OnceLock<Tables<f32>> = OnceLock::new();
    T.get_or_init(|| {
        let jac: Vec<f32> = (0..JACOBIAN_SIZE)
            .map(|k| {
                let x = black(-(k as f64) * JACOBIAN_STEP);
                (1.0 + 10f64.powf(x)).log10() as f32
            })
            .collect();
        let inv_step = (1.0 / JACOBIAN_STEP) as f32;
        let approx = |a: f32, b: f32| -> f32 {
            let (small, big) = if a > b { (b, a) } else { (a, b) };
            if small.is_infinite() || big.is_infinite() {
                return big;
            }
            let diff = big - small;
            if diff >= JACOBIAN_TOLERANCE as f32 {
                return big;
            }
            let d = diff * inv_step;
            let ind = if d > 0.0 {
                (d + 0.5) as i32
            } else {
                (d - 0.5) as i32
            };
            big + jac[ind as usize]
        };
        let mut mm = Vec::with_capacity(((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1);
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let s = approx(
                    black(-0.1f64 as f32) * i as f32,
                    black(-0.1f64 as f32) * j as f32,
                );
                let p = (-(1.0f64.min(10f64.powf(f64::from(s))))).ln_1p() * 0.434294;
                mm.push(10f64.powf(p) as f32);
            }
        }
        let mut ph2pr = [0f32; 128];
        for (x, v) in ph2pr.iter_mut().enumerate() {
            *v = 10f32.powf(black(-(x as f32) / 10.0));
        }
        let initial = 2f32.powi(120);
        Tables {
            ph2pr,
            mm,
            initial,
            log10_initial: black(initial).log10(),
        }
    })
}

fn double_tables() -> &'static Tables<f64> {
    static T: OnceLock<Tables<f64>> = OnceLock::new();
    T.get_or_init(|| {
        let jac: Vec<f64> = (0..JACOBIAN_SIZE)
            .map(|k| {
                let x = black(-(k as f64) * JACOBIAN_STEP);
                (1.0 + 10f64.powf(x)).log10()
            })
            .collect();
        let inv_step = 1.0 / JACOBIAN_STEP;
        let approx = |a: f64, b: f64| -> f64 {
            let (small, big) = if a > b { (b, a) } else { (a, b) };
            if small.is_infinite() || big.is_infinite() {
                return big;
            }
            let diff = big - small;
            if diff >= JACOBIAN_TOLERANCE {
                return big;
            }
            let d = diff * inv_step;
            let ind = if d > 0.0 {
                (d + 0.5) as i32
            } else {
                (d - 0.5) as i32
            };
            big + jac[ind as usize]
        };
        let mut mm = Vec::with_capacity(((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1);
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let s = approx(black(-0.1f64) * i as f64, black(-0.1f64) * j as f64);
                let p = (-(1.0f64.min(10f64.powf(s)))).ln_1p() * 0.434294;
                mm.push(10f64.powf(p));
            }
        }
        let mut ph2pr = [0f64; 128];
        for (x, v) in ph2pr.iter_mut().enumerate() {
            *v = 10f64.powf(black(-(x as f64) / 10.0));
        }
        let initial = 2f64.powi(1020);
        Tables {
            ph2pr,
            mm,
            initial,
            log10_initial: black(initial).log10(),
        }
    })
}

/// GKL `ConvertChar`: A, C, T, G, N; anything else reads as A.
fn code(b: u8) -> u8 {
    match b {
        b'C' => 1,
        b'T' => 2,
        b'G' => 3,
        b'N' => 4,
        _ => 0,
    }
}

/// One bit per base code, all bits for N: two bases hit when their bits
/// share one (the same base, or either is N).
#[cfg(target_arch = "x86_64")]
fn base_bits(c: u8) -> i32 {
    if c == 4 { 0x1f } else { 1 << c }
}

trait Num: Copy + Default {
    fn mul(self, o: Self) -> Self;
    fn add(self, o: Self) -> Self;
    fn fma(self, b: Self, c: Self) -> Self;
}
impl Num for f32 {
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        self * o
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        self + o
    }
    #[inline(always)]
    fn fma(self, b: Self, c: Self) -> Self {
        self.mul_add(b, c)
    }
}
impl Num for f64 {
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        self * o
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        self + o
    }
    #[inline(always)]
    fn fma(self, b: Self, c: Self) -> Self {
        self.mul_add(b, c)
    }
}

/// Flush-to-zero for the lifetime of the guard. GATK runs the GKL PairHMM
/// with FTZ on (`IntelPairHmm`: "Flush-to-zero (FTZ) is enabled"), so
/// results that would be subnormal become zero, as in GKL. It also keeps
/// the scalar kernel off the slow subnormal path, where it spent most of
/// its time.
struct FlushToZero {
    #[cfg(target_arch = "x86_64")]
    saved: u32,
}

impl FlushToZero {
    const FTZ: u32 = 1 << 15;

    #[inline(always)]
    fn on() -> Self {
        #[cfg(target_arch = "x86_64")]
        {
            let mut saved: u32 = 0;
            // SAFETY: stmxcsr/ldmxcsr only read and write the SSE control
            // register of this thread; the guard restores it on drop.
            unsafe {
                std::arch::asm!("stmxcsr [{}]", in(reg) &mut saved, options(nostack, preserves_flags));
                let v = saved | Self::FTZ;
                std::arch::asm!("ldmxcsr [{}]", in(reg) &v, options(nostack, preserves_flags));
            }
            Self { saved }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            Self {}
        }
    }
}

impl Drop for FlushToZero {
    #[inline(always)]
    fn drop(&mut self) {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: restores the value saved in `on`.
        unsafe {
            std::arch::asm!("ldmxcsr [{}]", in(reg) &self.saved, options(nostack, preserves_flags));
        }
    }
}

/// Per-read probabilities for one precision.
#[derive(Default)]
struct ReadProbs<T> {
    mm: Vec<T>,
    gapm: Vec<T>,
    mx: Vec<T>,
    xx: Vec<T>,
    my: Vec<T>,
    yy: Vec<T>,
    /// Emission for a match (1 - e) and a mismatch (e / 3).
    hit: Vec<T>,
    miss: Vec<T>,
}

/// Column-cached matrices for one precision.
#[derive(Default)]
struct Matrices<T> {
    m: Vec<T>,
    x: Vec<T>,
    y: Vec<T>,
    hap: Vec<u8>,
    valid: usize,
    prior: [Vec<T>; 5],
}

impl<T: Num> Matrices<T> {
    /// `fill` with hardware FMA where the CPU has it (same results; the
    /// software `fma` is only slower), with flush-to-zero on as GKL runs it.
    fn run(&mut self, p: &ReadProbs<T>, codes: &[u8], hap: &[u8], init_y: T) -> T {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("fma") {
                // SAFETY: the CPU supports FMA.
                return unsafe { self.fill_fma(p, codes, hap, init_y) };
            }
        }
        let _ftz = FlushToZero::on();
        self.fill(p, codes, hap, init_y)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "fma")]
    unsafe fn fill_fma(&mut self, p: &ReadProbs<T>, codes: &[u8], hap: &[u8], init_y: T) -> T {
        let _ftz = FlushToZero::on();
        self.fill(p, codes, hap, init_y)
    }

    /// Fill the columns of `hap` (reusing the shared prefix with the previous
    /// haplotype of the same length) and return the summed last row.
    #[inline(always)]
    fn fill(&mut self, p: &ReadProbs<T>, codes: &[u8], hap: &[u8], init_y: T) -> T {
        let rows = codes.len();
        let n = hap.len();
        let stride = rows + 1;
        let need = (n + 1) * stride;
        if self.m.len() < need {
            self.m.resize(need, T::default());
            self.x.resize(need, T::default());
            self.y.resize(need, T::default());
        }
        let shared = if self.hap.len() == n {
            self.hap
                .iter()
                .zip(hap)
                .take(self.valid)
                .take_while(|(a, b)| a == b)
                .count()
        } else {
            0
        };
        if shared == 0 {
            for r in 0..stride {
                self.m[r] = T::default();
                self.x[r] = T::default();
                self.y[r] = T::default();
            }
            self.y[0] = init_y;
        }
        let zero = T::default();
        // Emission per read row for each haplotype base code.
        for c in 0..5u8 {
            if self.prior[c as usize].len() != rows {
                self.prior[c as usize] = codes
                    .iter()
                    .enumerate()
                    .map(|(k, &rc)| {
                        if rc == c || rc == 4 || c == 4 {
                            p.hit[k]
                        } else {
                            p.miss[k]
                        }
                    })
                    .collect();
            }
        }
        let (mm, gapm, mx, xx, my, yy) = (
            &p.mm[..rows],
            &p.gapm[..rows],
            &p.mx[..rows],
            &p.xx[..rows],
            &p.my[..rows],
            &p.yy[..rows],
        );
        // Blocks of up to LANES columns are filled as a skewed wavefront:
        // at step t, lane l computes row t-l of column j0+l. The lanes are
        // independent at each step, so the insertion chains of several
        // columns run side by side; every cell sees the same operands as in
        // a plain column walk.
        const LANES: usize = 8;
        let mut j0 = shared + 1;
        while j0 <= n {
            let w = LANES.min(n + 1 - j0);
            for l in 0..w {
                let c = (j0 + l) * stride;
                self.m[c] = zero;
                self.x[c] = zero;
                self.y[c] = init_y;
            }
            let mut pri: [&[T]; LANES] = [&[]; LANES];
            for (l, slot) in pri.iter_mut().enumerate().take(w) {
                *slot = &self.prior[code(hap[j0 + l - 1]) as usize][..rows];
            }
            // Values of each lane at steps t-1 and t-2 (row 0 to start).
            let mut m1 = [zero; LANES];
            let mut x1 = [zero; LANES];
            let mut y1 = [init_y; LANES];
            let mut m2 = [zero; LANES];
            let mut x2 = [zero; LANES];
            let mut y2 = [init_y; LANES];
            let pc = (j0 - 1) * stride;
            for t in 1..rows + w {
                let lo = t.saturating_sub(rows);
                let hi = w.min(t);
                let (mut nm, mut nx, mut ny) = (m1, x1, y1);
                for l in lo..hi {
                    let r = t - l;
                    let k = r - 1;
                    let (lm2, lx2, ly2, lm1, ly1) = if l == 0 {
                        (
                            self.m[pc + r - 1],
                            self.x[pc + r - 1],
                            self.y[pc + r - 1],
                            self.m[pc + r],
                            self.y[pc + r],
                        )
                    } else {
                        (m2[l - 1], x2[l - 1], y2[l - 1], m1[l - 1], y1[l - 1])
                    };
                    let a = lm2.mul(mm[k]);
                    let a = lx2.fma(gapm[k], a);
                    let a = ly2.fma(gapm[k], a);
                    let mv = a.mul(pri[l][k]);
                    let xv = x1[l].fma(xx[k], m1[l].mul(mx[k]));
                    let yv = ly1.fma(yy[k], lm1.mul(my[k]));
                    let c = (j0 + l) * stride + r;
                    self.m[c] = mv;
                    self.x[c] = xv;
                    self.y[c] = yv;
                    nm[l] = mv;
                    nx[l] = xv;
                    ny[l] = yv;
                }
                m2 = m1;
                x2 = x1;
                y2 = y1;
                m1 = nm;
                x1 = nx;
                y1 = ny;
            }
            j0 += w;
        }
        self.hap.clear();
        self.hap.extend_from_slice(hap);
        self.valid = n;
        let mut sm = zero;
        let mut sx = zero;
        for j in 1..=n {
            sm = sm.add(self.m[j * stride + rows]);
            sx = sx.add(self.x[j * stride + rows]);
        }
        sm.add(sx)
    }
}

/// AVX-512 float kernel: the same cells as `Matrices::fill`, 16 columns at
/// a time. At step t, lane l holds row t-l of column j0+l; each lane does
/// the same multiplies and FMAs, in the same order, as the scalar kernel,
/// so every cell has the same bits (GKL's own kernel is also a vectorized
/// anti-diagonal walk). Blocks of 16 columns start at fixed columns, and
/// only what later work reads is kept: each block's last column (it feeds
/// lane 0 of the next block) and the last row. A haplotype of the same
/// length that shares a prefix with the previous one reuses the blocks
/// inside the prefix.
#[cfg(target_arch = "x86_64")]
#[derive(Default)]
struct Avx512Matrices {
    /// Per-read arrays reversed along the read and padded by `W` zeros on
    /// both sides: row k sits at `rows - 1 - k + W`.
    mm: Vec<f32>,
    gapm: Vec<f32>,
    mx: Vec<f32>,
    xx: Vec<f32>,
    my: Vec<f32>,
    yy: Vec<f32>,
    hit: Vec<f32>,
    miss: Vec<f32>,
    codes: Vec<i32>,
    ready: bool,
    /// Columns at block edges, `rows + 1` cells each: edge 0 is column 0,
    /// edge b + 1 the last column of block b (columns `b * W + 1 ..= b * W + W`).
    em: Vec<f32>,
    ex: Vec<f32>,
    ey: Vec<f32>,
    /// Last row of M and X, by column.
    lm: Vec<f32>,
    lx: Vec<f32>,
    hap: Vec<u8>,
    valid: usize,
}

#[cfg(target_arch = "x86_64")]
impl Avx512Matrices {
    const W: usize = 16;

    fn reset(&mut self) {
        self.ready = false;
        self.hap.clear();
        self.valid = 0;
    }

    fn prepare(&mut self, p: &ReadProbs<f32>, codes: &[u8]) {
        let rows = codes.len();
        let w = Self::W;
        let rev = |v: &[f32], out: &mut Vec<f32>| {
            out.clear();
            out.resize(rows + 2 * w, 0.0);
            for k in 0..rows {
                out[rows - 1 - k + w] = v[k];
            }
        };
        rev(&p.mm[..rows], &mut self.mm);
        rev(&p.gapm[..rows], &mut self.gapm);
        rev(&p.mx[..rows], &mut self.mx);
        rev(&p.xx[..rows], &mut self.xx);
        rev(&p.my[..rows], &mut self.my);
        rev(&p.yy[..rows], &mut self.yy);
        rev(&p.hit[..rows], &mut self.hit);
        rev(&p.miss[..rows], &mut self.miss);
        self.codes.clear();
        self.codes.resize(rows + 2 * w, 0);
        for (k, &c) in codes.iter().enumerate() {
            self.codes[rows - 1 - k + w] = base_bits(c);
        }
        self.ready = true;
    }

    /// Same result as `Matrices::<f32>::fill` for the same read and haplotype.
    ///
    /// # Safety
    /// The CPU must support AVX-512F.
    #[target_feature(enable = "avx512f")]
    unsafe fn run(&mut self, p: &ReadProbs<f32>, codes: &[u8], hap: &[u8], init_y: f32) -> f32 {
        use std::arch::x86_64::*;
        const W: usize = Avx512Matrices::W;
        let _ftz = FlushToZero::on();
        if !self.ready {
            self.prepare(p, codes);
        }
        let rows = codes.len();
        let n = hap.len();
        let stride = rows + 1;
        let nb = n.div_ceil(W);
        let shared = if self.hap.len() == n {
            self.hap
                .iter()
                .zip(hap)
                .take(self.valid)
                .take_while(|(a, b)| a == b)
                .count()
        } else {
            0
        };
        if self.em.len() < (nb + 1) * stride {
            self.em.resize((nb + 1) * stride, 0.0);
            self.ex.resize((nb + 1) * stride, 0.0);
            self.ey.resize((nb + 1) * stride, 0.0);
        }
        if self.lm.len() < n + 1 + W {
            self.lm.resize(n + 1 + W, 0.0);
            self.lx.resize(n + 1 + W, 0.0);
        }
        // Blocks start at columns 1, W + 1, 2W + 1, ...; reuse whole blocks.
        let b_start = shared / W;
        if b_start == 0 {
            self.em[..stride].fill(0.0);
            self.ex[..stride].fill(0.0);
            self.ey[..stride].fill(0.0);
            self.ey[0] = init_y;
        }
        // Shift lanes up by one, lane 0 taking `s`.
        #[inline]
        #[target_feature(enable = "avx512f")]
        fn shift(v: __m512, s: f32) -> __m512 {
            _mm512_castsi512_ps(_mm512_alignr_epi32::<15>(
                _mm512_castps_si512(v),
                _mm512_castps_si512(_mm512_set1_ps(s)),
            ))
        }
        // Raw pointers, so the loop keeps them in registers (the masked
        // stores below would otherwise make the compiler reload them).
        let (pmm, pgapm, pmx, pxx) = (
            self.mm.as_ptr(),
            self.gapm.as_ptr(),
            self.mx.as_ptr(),
            self.xx.as_ptr(),
        );
        let (pmy, pyy, phit, pmiss) = (
            self.my.as_ptr(),
            self.yy.as_ptr(),
            self.hit.as_ptr(),
            self.miss.as_ptr(),
        );
        let pcodes = self.codes.as_ptr();
        let (pem, pex, pey) = (
            self.em.as_mut_ptr(),
            self.ex.as_mut_ptr(),
            self.ey.as_mut_ptr(),
        );
        let (plm, plx) = (self.lm.as_mut_ptr(), self.lx.as_mut_ptr());
        let zero = _mm512_setzero_ps();
        for b in b_start..nb {
            let j0 = b * W + 1;
            let w = W.min(n + 1 - j0);
            let ein = b * stride;
            let eout = (b + 1) * stride;
            if w == W {
                // SAFETY: `eout < (nb + 1) * stride`, the edge length.
                unsafe {
                    *pem.add(eout) = 0.0;
                    *pex.add(eout) = 0.0;
                    *pey.add(eout) = init_y;
                }
            }
            let mut hc = [0i32; W];
            for l in 0..w {
                hc[l] = base_bits(code(hap[j0 + l - 1]));
            }
            // SAFETY: `hc` holds W i32 values.
            let hv = unsafe { _mm512_loadu_si512(hc.as_ptr().cast()) };
            let (mut m1, mut x1, mut y1) = (zero, zero, _mm512_set1_ps(init_y));
            let mut x2 = x1;
            // M and Y of the step before, already shifted: the shifted
            // diagonal t - 2 that step t needs is step t - 1's shifted t - 1.
            // SAFETY: row 0 of edge b.
            let (mut lm2, mut ly2) =
                unsafe { (shift(m1, *pem.add(ein)), shift(y1, *pey.add(ein))) };
            for t in 1..rows + w {
                let bb = rows + W - t;
                // SAFETY: `bb + W <= rows + 2W`, the padded array length;
                // edge reads stay inside edge b (rows 0..=rows).
                let (mm, gapm, mx, xx, my, yy, hit, miss, rc, pm1, py1, px2) = unsafe {
                    let (pm1, py1) = if t <= rows {
                        (*pem.add(ein + t), *pey.add(ein + t))
                    } else {
                        (0.0, 0.0)
                    };
                    let px2 = if t - 1 <= rows {
                        *pex.add(ein + t - 1)
                    } else {
                        0.0
                    };
                    (
                        _mm512_loadu_ps(pmm.add(bb)),
                        _mm512_loadu_ps(pgapm.add(bb)),
                        _mm512_loadu_ps(pmx.add(bb)),
                        _mm512_loadu_ps(pxx.add(bb)),
                        _mm512_loadu_ps(pmy.add(bb)),
                        _mm512_loadu_ps(pyy.add(bb)),
                        _mm512_loadu_ps(phit.add(bb)),
                        _mm512_loadu_ps(pmiss.add(bb)),
                        _mm512_loadu_si512(pcodes.add(bb).cast()),
                        pm1,
                        py1,
                        px2,
                    )
                };
                let lm1 = shift(m1, pm1);
                let ly1 = shift(y1, py1);
                let lx2 = shift(x2, px2);
                let a = _mm512_mul_ps(lm2, mm);
                let a = _mm512_fmadd_ps(lx2, gapm, a);
                let a = _mm512_fmadd_ps(ly2, gapm, a);
                // A hit when the bases match or either is N (`base_bits`).
                let hits = _mm512_test_epi32_mask(rc, hv);
                let pri = _mm512_mask_blend_ps(hits, miss, hit);
                let mv = _mm512_mul_ps(a, pri);
                let xv = _mm512_fmadd_ps(x1, xx, _mm512_mul_ps(m1, mx));
                let yv = _mm512_fmadd_ps(ly1, yy, _mm512_mul_ps(lm1, my));
                let lo = t.saturating_sub(rows);
                let hi = w.min(t);
                let mask: __mmask16 = (((1u32 << hi) - 1) & !((1u32 << lo) - 1)) as u16;
                // Lane W - 1 is the block's last column: keep it as edge b + 1.
                if w == W && t >= W && t - (W - 1) <= rows {
                    let at = eout + t - (W - 1);
                    // SAFETY: only lane W - 1 is written, at `at`, inside the edges.
                    unsafe {
                        let k: __mmask16 = 1 << (W - 1);
                        _mm512_mask_storeu_ps(pem.wrapping_add(at).wrapping_sub(W - 1), k, mv);
                        _mm512_mask_storeu_ps(pex.wrapping_add(at).wrapping_sub(W - 1), k, xv);
                        _mm512_mask_storeu_ps(pey.wrapping_add(at).wrapping_sub(W - 1), k, yv);
                    }
                }
                // The lane at the last row: keep its M and X.
                if t >= rows && t - rows < w {
                    let l = t - rows;
                    // SAFETY: only lane l is written, at `j0 + l <= n`.
                    unsafe {
                        let k: __mmask16 = 1 << l;
                        _mm512_mask_storeu_ps(plm.add(j0), k, mv);
                        _mm512_mask_storeu_ps(plx.add(j0), k, xv);
                    }
                }
                lm2 = lm1;
                ly2 = ly1;
                x2 = x1;
                if lo == 0 && hi == W {
                    // Every lane is active (most steps).
                    m1 = mv;
                    x1 = xv;
                    y1 = yv;
                } else {
                    m1 = _mm512_mask_mov_ps(m1, mask, mv);
                    x1 = _mm512_mask_mov_ps(x1, mask, xv);
                    y1 = _mm512_mask_mov_ps(y1, mask, yv);
                }
            }
        }
        self.hap.clear();
        self.hap.extend_from_slice(hap);
        self.valid = n;
        let mut sm = 0f32;
        let mut sx = 0f32;
        for j in 1..=n {
            sm += self.lm[j];
            sx += self.lx[j];
        }
        sm + sx
    }
}

/// AVX2 float kernel: as `Avx512Matrices`, 8 columns at a time, for CPUs
/// without AVX-512.
#[cfg(target_arch = "x86_64")]
#[derive(Default)]
struct Avx2Matrices {
    /// Per-read arrays reversed along the read and padded by `W` zeros on
    /// both sides: row k sits at `rows - 1 - k + W`.
    mm: Vec<f32>,
    gapm: Vec<f32>,
    mx: Vec<f32>,
    xx: Vec<f32>,
    my: Vec<f32>,
    yy: Vec<f32>,
    hit: Vec<f32>,
    miss: Vec<f32>,
    codes: Vec<i32>,
    ready: bool,
    /// Columns at block edges, `rows + 1` cells each: edge 0 is column 0,
    /// edge b + 1 the last column of block b (columns `b * W + 1 ..= b * W + W`).
    em: Vec<f32>,
    ex: Vec<f32>,
    ey: Vec<f32>,
    /// Last row of M and X, by column.
    lm: Vec<f32>,
    lx: Vec<f32>,
    hap: Vec<u8>,
    valid: usize,
}

#[cfg(target_arch = "x86_64")]
impl Avx2Matrices {
    const W: usize = 8;

    fn reset(&mut self) {
        self.ready = false;
        self.hap.clear();
        self.valid = 0;
    }

    fn prepare(&mut self, p: &ReadProbs<f32>, codes: &[u8]) {
        let rows = codes.len();
        let w = Self::W;
        let rev = |v: &[f32], out: &mut Vec<f32>| {
            out.clear();
            out.resize(rows + 2 * w, 0.0);
            for k in 0..rows {
                out[rows - 1 - k + w] = v[k];
            }
        };
        rev(&p.mm[..rows], &mut self.mm);
        rev(&p.gapm[..rows], &mut self.gapm);
        rev(&p.mx[..rows], &mut self.mx);
        rev(&p.xx[..rows], &mut self.xx);
        rev(&p.my[..rows], &mut self.my);
        rev(&p.yy[..rows], &mut self.yy);
        rev(&p.hit[..rows], &mut self.hit);
        rev(&p.miss[..rows], &mut self.miss);
        self.codes.clear();
        self.codes.resize(rows + 2 * w, 0);
        for (k, &c) in codes.iter().enumerate() {
            self.codes[rows - 1 - k + w] = base_bits(c);
        }
        self.ready = true;
    }

    /// Same result as `Matrices::<f32>::fill` for the same read and haplotype.
    ///
    /// # Safety
    /// The CPU must support AVX2 and FMA.
    #[target_feature(enable = "avx2,fma")]
    unsafe fn run(&mut self, p: &ReadProbs<f32>, codes: &[u8], hap: &[u8], init_y: f32) -> f32 {
        use std::arch::x86_64::*;
        const W: usize = Avx2Matrices::W;
        let _ftz = FlushToZero::on();
        if !self.ready {
            self.prepare(p, codes);
        }
        let rows = codes.len();
        let n = hap.len();
        let stride = rows + 1;
        let nb = n.div_ceil(W);
        let shared = if self.hap.len() == n {
            self.hap
                .iter()
                .zip(hap)
                .take(self.valid)
                .take_while(|(a, b)| a == b)
                .count()
        } else {
            0
        };
        if self.em.len() < (nb + 1) * stride {
            self.em.resize((nb + 1) * stride, 0.0);
            self.ex.resize((nb + 1) * stride, 0.0);
            self.ey.resize((nb + 1) * stride, 0.0);
        }
        if self.lm.len() < n + 1 + W {
            self.lm.resize(n + 1 + W, 0.0);
            self.lx.resize(n + 1 + W, 0.0);
        }
        // Blocks start at columns 1, W + 1, 2W + 1, ...; reuse whole blocks.
        let b_start = shared / W;
        if b_start == 0 {
            self.em[..stride].fill(0.0);
            self.ex[..stride].fill(0.0);
            self.ey[..stride].fill(0.0);
            self.ey[0] = init_y;
        }
        // Shift lanes up by one, lane 0 taking `s`.
        #[inline]
        #[target_feature(enable = "avx2")]
        fn shift(v: __m256, s: f32) -> __m256 {
            let up = _mm256_permutevar8x32_ps(v, _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6));
            _mm256_blend_ps::<1>(up, _mm256_set1_ps(s))
        }
        let lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        // Raw pointers, so the loop keeps them in registers (the masked
        // stores below would otherwise make the compiler reload them).
        let (pmm, pgapm, pmx, pxx) = (
            self.mm.as_ptr(),
            self.gapm.as_ptr(),
            self.mx.as_ptr(),
            self.xx.as_ptr(),
        );
        let (pmy, pyy, phit, pmiss) = (
            self.my.as_ptr(),
            self.yy.as_ptr(),
            self.hit.as_ptr(),
            self.miss.as_ptr(),
        );
        let pcodes = self.codes.as_ptr();
        let (pem, pex, pey) = (
            self.em.as_mut_ptr(),
            self.ex.as_mut_ptr(),
            self.ey.as_mut_ptr(),
        );
        let (plm, plx) = (self.lm.as_mut_ptr(), self.lx.as_mut_ptr());
        let zero = _mm256_setzero_ps();
        for b in b_start..nb {
            let j0 = b * W + 1;
            let w = W.min(n + 1 - j0);
            let ein = b * stride;
            let eout = (b + 1) * stride;
            if w == W {
                // SAFETY: `eout < (nb + 1) * stride`, the edge length.
                unsafe {
                    *pem.add(eout) = 0.0;
                    *pex.add(eout) = 0.0;
                    *pey.add(eout) = init_y;
                }
            }
            let mut hc = [0i32; W];
            for l in 0..w {
                hc[l] = base_bits(code(hap[j0 + l - 1]));
            }
            // SAFETY: `hc` holds W i32 values.
            let hv = unsafe { _mm256_loadu_si256(hc.as_ptr().cast()) };
            let (mut m1, mut x1, mut y1) = (zero, zero, _mm256_set1_ps(init_y));
            let mut x2 = x1;
            // M and Y of the step before, already shifted: the shifted
            // diagonal t - 2 that step t needs is step t - 1's shifted t - 1.
            // SAFETY: row 0 of edge b.
            let (mut lm2, mut ly2) =
                unsafe { (shift(m1, *pem.add(ein)), shift(y1, *pey.add(ein))) };
            for t in 1..rows + w {
                let bb = rows + W - t;
                // SAFETY: `bb + W <= rows + 2W`, the padded array length;
                // edge reads stay inside edge b (rows 0..=rows).
                let (mm, gapm, mx, xx, my, yy, hit, miss, rc, pm1, py1, px2) = unsafe {
                    let (pm1, py1) = if t <= rows {
                        (*pem.add(ein + t), *pey.add(ein + t))
                    } else {
                        (0.0, 0.0)
                    };
                    let px2 = if t - 1 <= rows {
                        *pex.add(ein + t - 1)
                    } else {
                        0.0
                    };
                    (
                        _mm256_loadu_ps(pmm.add(bb)),
                        _mm256_loadu_ps(pgapm.add(bb)),
                        _mm256_loadu_ps(pmx.add(bb)),
                        _mm256_loadu_ps(pxx.add(bb)),
                        _mm256_loadu_ps(pmy.add(bb)),
                        _mm256_loadu_ps(pyy.add(bb)),
                        _mm256_loadu_ps(phit.add(bb)),
                        _mm256_loadu_ps(pmiss.add(bb)),
                        _mm256_loadu_si256(pcodes.add(bb).cast()),
                        pm1,
                        py1,
                        px2,
                    )
                };
                let lm1 = shift(m1, pm1);
                let ly1 = shift(y1, py1);
                let lx2 = shift(x2, px2);
                let a = _mm256_mul_ps(lm2, mm);
                let a = _mm256_fmadd_ps(lx2, gapm, a);
                let a = _mm256_fmadd_ps(ly2, gapm, a);
                // A hit when the bases match or either is N (`base_bits`).
                let none = _mm256_cmpeq_epi32(_mm256_and_si256(rc, hv), _mm256_setzero_si256());
                let pri = _mm256_blendv_ps(hit, miss, _mm256_castsi256_ps(none));
                let mv = _mm256_mul_ps(a, pri);
                let xv = _mm256_fmadd_ps(x1, xx, _mm256_mul_ps(m1, mx));
                let yv = _mm256_fmadd_ps(ly1, yy, _mm256_mul_ps(lm1, my));
                let lo = t.saturating_sub(rows);
                let hi = w.min(t);
                // Lane l is active when lo <= l < hi.
                let mask = _mm256_castsi256_ps(_mm256_and_si256(
                    _mm256_cmpgt_epi32(_mm256_set1_epi32(hi as i32), lanes),
                    _mm256_cmpgt_epi32(lanes, _mm256_set1_epi32(lo as i32 - 1)),
                ));
                // Lane W - 1 is the block's last column: keep it as edge b + 1.
                if w == W && t >= W && t - (W - 1) <= rows {
                    let at = eout + t - (W - 1);
                    // SAFETY: only lane W - 1 is written, at `at`, inside the edges.
                    unsafe {
                        let k = _mm256_cmpeq_epi32(lanes, _mm256_set1_epi32(W as i32 - 1));
                        _mm256_maskstore_ps(pem.wrapping_add(at).wrapping_sub(W - 1), k, mv);
                        _mm256_maskstore_ps(pex.wrapping_add(at).wrapping_sub(W - 1), k, xv);
                        _mm256_maskstore_ps(pey.wrapping_add(at).wrapping_sub(W - 1), k, yv);
                    }
                }
                // The lane at the last row: keep its M and X.
                if t >= rows && t - rows < w {
                    let l = t - rows;
                    // SAFETY: only lane l is written, at `j0 + l <= n`.
                    unsafe {
                        let k = _mm256_cmpeq_epi32(lanes, _mm256_set1_epi32(l as i32));
                        _mm256_maskstore_ps(plm.add(j0), k, mv);
                        _mm256_maskstore_ps(plx.add(j0), k, xv);
                    }
                }
                lm2 = lm1;
                ly2 = ly1;
                x2 = x1;
                if lo == 0 && hi == W {
                    // Every lane is active (most steps).
                    m1 = mv;
                    x1 = xv;
                    y1 = yv;
                } else {
                    m1 = _mm256_blendv_ps(m1, mv, mask);
                    x1 = _mm256_blendv_ps(x1, xv, mask);
                    y1 = _mm256_blendv_ps(y1, yv, mask);
                }
            }
        }
        self.hap.clear();
        self.hap.extend_from_slice(hap);
        self.valid = n;
        let mut sm = 0f32;
        let mut sx = 0f32;
        for j in 1..=n {
            sm += self.lm[j];
            sx += self.lx[j];
        }
        sm + sx
    }
}

/// Which float kernel to use: the best the CPU has, or a narrower one
/// (for tests; all give the same bits).
#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
enum Kernel {
    #[default]
    Auto,
    #[cfg_attr(not(test), allow(dead_code))]
    Avx2,
    Scalar,
}

/// GKL PairHMM for one read against many haplotypes.
#[derive(Default)]
pub struct GklPairHmm {
    codes: Vec<u8>,
    pf: ReadProbs<f32>,
    pd: ReadProbs<f64>,
    mf: Matrices<f32>,
    md: Matrices<f64>,
    #[cfg(target_arch = "x86_64")]
    simd: Avx512Matrices,
    #[cfg(target_arch = "x86_64")]
    simd2: Avx2Matrices,
    /// Kernel choice; `Auto` outside tests.
    kernel: Kernel,
}

impl GklPairHmm {
    pub fn new() -> Self {
        Self::default()
    }

    /// Precompute the read's transition and emission probabilities.
    pub fn load_read(&mut self, bases: &[u8], quals: &[u8], ins: &[u8], del: &[u8], gcp: &[u8]) {
        let tf = float_tables();
        let td = double_tables();
        self.codes = bases.iter().map(|&b| code(b)).collect();
        fn fill<T: Copy + std::ops::Sub<Output = T> + std::ops::Div<Output = T> + From<u8>>(
            p: &mut ReadProbs<T>,
            t: &Tables<T>,
            quals: &[u8],
            ins: &[u8],
            del: &[u8],
            gcp: &[u8],
        ) {
            for v in [
                &mut p.mm,
                &mut p.gapm,
                &mut p.mx,
                &mut p.xx,
                &mut p.my,
                &mut p.yy,
                &mut p.hit,
                &mut p.miss,
            ] {
                v.clear();
            }
            let one = T::from(1u8);
            let three = T::from(3u8);
            for k in 0..quals.len() {
                let (i, d, c) = (
                    (ins[k] & 127) as usize,
                    (del[k] & 127) as usize,
                    (gcp[k] & 127) as usize,
                );
                let (lo, hi) = if i <= d { (i, d) } else { (d, i) };
                p.mm.push(t.mm[((hi * (hi + 1)) >> 1) + lo]);
                p.gapm.push(one - t.ph2pr[c]);
                p.mx.push(t.ph2pr[i]);
                p.xx.push(t.ph2pr[c]);
                p.my.push(t.ph2pr[d]);
                p.yy.push(t.ph2pr[c]);
                let e = t.ph2pr[(quals[k] & 127) as usize];
                p.hit.push(one - e);
                p.miss.push(e / three);
            }
        }
        fill(&mut self.pf, tf, quals, ins, del, gcp);
        fill(&mut self.pd, td, quals, ins, del, gcp);
        for m in [&mut self.mf.prior] {
            for v in m.iter_mut() {
                v.clear();
            }
        }
        for v in self.md.prior.iter_mut() {
            v.clear();
        }
        self.mf.valid = 0;
        self.mf.hap.clear();
        self.md.valid = 0;
        self.md.hap.clear();
        #[cfg(target_arch = "x86_64")]
        {
            self.simd.reset();
            self.simd2.reset();
        }
    }

    /// The float kernel: AVX-512 where the CPU has it, else scalar; both
    /// give the same bits.
    fn float_run(&mut self, hap: &[u8], init_f: f32) -> f32 {
        #[cfg(target_arch = "x86_64")]
        {
            if self.kernel == Kernel::Auto
                && std::arch::is_x86_feature_detected!("avx512f")
                && std::arch::is_x86_feature_detected!("fma")
            {
                // SAFETY: the CPU supports AVX-512F.
                return unsafe { self.simd.run(&self.pf, &self.codes, hap, init_f) };
            }
            if self.kernel != Kernel::Scalar
                && std::arch::is_x86_feature_detected!("avx2")
                && std::arch::is_x86_feature_detected!("fma")
            {
                // SAFETY: the CPU supports AVX2 and FMA.
                return unsafe { self.simd2.run(&self.pf, &self.codes, hap, init_f) };
            }
        }
        self.mf.run(&self.pf, &self.codes, hap, init_f)
    }

    /// log10 P(read | haplotype) as GATK's native PairHMM reports it.
    pub fn log10_likelihood(&mut self, hap: &[u8]) -> f64 {
        if hap.is_empty() || self.codes.is_empty() {
            return f64::NEG_INFINITY;
        }
        let tf = float_tables();
        let init_f = tf.initial / hap.len() as f32;
        let r = self.float_run(hap, init_f);
        if r < MIN_ACCEPTED {
            let td = double_tables();
            let init_d = td.initial / hap.len() as f64;
            // The double matrices are not kept in step with the float ones.
            self.md.valid = 0;
            self.md.hap.clear();
            let rd = self.md.run(&self.pd, &self.codes, hap, init_d);
            return rd.log10() - td.log10_initial;
        }
        f64::from(r.log10() - tf.log10_initial)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The AVX-512 and AVX2 kernels give the same bits as the scalar one, also when
    /// it reuses the columns of a shared prefix.
    #[test]
    fn simd_matches_scalar() {
        #[cfg(target_arch = "x86_64")]
        if !(std::arch::is_x86_feature_detected!("avx512f")
            && std::arch::is_x86_feature_detected!("fma"))
        {
            return;
        }
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let mut fast = GklPairHmm::new();
        let mut slow = GklPairHmm::new();
        slow.kernel = Kernel::Scalar;
        let mut mid = GklPairHmm::new();
        mid.kernel = Kernel::Avx2;
        let mut checked = 0;
        for _ in 0..200 {
            let hl = 20 + rnd(300) as usize;
            let base: Vec<u8> = (0..hl)
                .map(|_| {
                    let k = if rnd(20) == 0 { 5 } else { 4 };
                    b"ACGTN"[rnd(k) as usize]
                })
                .collect();
            let rl = 1 + rnd(160) as usize;
            let st = rnd(hl as u64) as usize;
            let mut read: Vec<u8> = base[st..]
                .iter()
                .chain(base.iter())
                .take(rl)
                .copied()
                .collect();
            for _ in 0..rnd(6) {
                let k = rnd(read.len() as u64) as usize;
                read[k] = b"ACGTN"[rnd(5) as usize];
            }
            let q: Vec<u8> = (0..rl).map(|_| 2 + rnd(40) as u8).collect();
            let ins: Vec<u8> = (0..rl).map(|_| 10 + rnd(40) as u8).collect();
            let del: Vec<u8> = (0..rl).map(|_| 10 + rnd(40) as u8).collect();
            let gcp = vec![10u8; rl];
            fast.load_read(&read, &q, &ins, &del, &gcp);
            slow.load_read(&read, &q, &ins, &del, &gcp);
            mid.load_read(&read, &q, &ins, &del, &gcp);
            let mut haps: Vec<Vec<u8>> = Vec::new();
            for _ in 0..8 {
                let mut h = base.clone();
                for _ in 0..rnd(4) {
                    let k = rnd(h.len() as u64) as usize;
                    match rnd(3) {
                        0 => h[k] = b"ACGT"[rnd(4) as usize],
                        1 => h.insert(k, b"ACGT"[rnd(4) as usize]),
                        _ => {
                            if h.len() > 2 {
                                h.remove(k);
                            }
                        }
                    }
                }
                haps.push(h);
            }
            haps.sort_by(|a, b| (a.len(), a).cmp(&(b.len(), b)));
            for h in &haps {
                let a = fast.log10_likelihood(h);
                let b = slow.log10_likelihood(h);
                assert_eq!(a.to_bits(), b.to_bits(), "read {rl} hap {}", h.len());
                let c = mid.log10_likelihood(h);
                assert_eq!(c.to_bits(), b.to_bits(), "avx2 read {rl} hap {}", h.len());
                checked += 1;
            }
        }
        assert_eq!(checked, 1600);
    }
}
