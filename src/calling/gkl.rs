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

impl<T> ReadProbs<T>
where
    T: Copy + std::ops::Sub<Output = T> + std::ops::Div<Output = T> + From<u8>,
{
    /// From the base, insertion, deletion and gap continuation qualities.
    fn fill(&mut self, t: &Tables<T>, [quals, ins, del, gcp]: &[Vec<u8>; 4]) {
        let one = T::from(1u8);
        let three = T::from(3u8);
        let of = |q: u8| t.ph2pr[usize::from(q & 127)];
        let set = |v: &mut Vec<T>, qualities: &[u8], f: &dyn Fn(T) -> T| {
            v.clear();
            v.extend(qualities.iter().map(|&q| f(of(q))));
        };
        self.mm.clear();
        self.mm.extend(ins.iter().zip(del).map(|(&i, &d)| {
            let (i, d) = (usize::from(i & 127), usize::from(d & 127));
            let (lo, hi) = (i.min(d), i.max(d));
            t.mm[((hi * (hi + 1)) >> 1) + lo]
        }));
        set(&mut self.gapm, gcp, &|c| one - c);
        set(&mut self.mx, ins, &|i| i);
        set(&mut self.xx, gcp, &|c| c);
        set(&mut self.my, del, &|d| d);
        set(&mut self.yy, gcp, &|c| c);
        set(&mut self.hit, quals, &|e| one - e);
        set(&mut self.miss, quals, &|e| e / three);
    }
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

/// A vector kernel: the same cells as `Matrices::fill`, `W` columns at a time.
/// At step t, lane l holds row t-l of column j0+l; each lane does the same
/// multiplies and FMAs, in the same order, as the scalar kernel, so every cell
/// has the same bits (GKL's own kernels are also vectorized anti-diagonal
/// walks). Blocks of `W` columns start at fixed columns, and only what later
/// work reads is kept: each block's last column (it feeds lane 0 of the next
/// block) and the last row. A haplotype of the same length that shares a prefix
/// with the previous one reuses the blocks inside the prefix.
///
/// `$lanes` is the module with the instructions, `$t` the number type and
/// `$int` an integer of its size.
#[cfg(target_arch = "x86_64")]
macro_rules! vector_kernel {
    ($name:ident, $lanes:ident, $t:ty, $int:ty, $features:literal) => {
        #[derive(Default)]
        struct $name {
            /// Per-read arrays reversed along the read and padded by `W` zeros on
            /// both sides: row k sits at `rows - 1 - k + W`.
            mm: Vec<$t>,
            gapm: Vec<$t>,
            mx: Vec<$t>,
            xx: Vec<$t>,
            my: Vec<$t>,
            yy: Vec<$t>,
            hit: Vec<$t>,
            miss: Vec<$t>,
            codes: Vec<$int>,
            ready: bool,
            /// Columns at block edges, `rows + 1` cells each: edge 0 is column 0,
            /// edge b + 1 the last column of block b (columns `b * W + 1 ..= b * W + W`).
            em: Vec<$t>,
            ex: Vec<$t>,
            ey: Vec<$t>,
            /// Last row of M and X, by column.
            lm: Vec<$t>,
            lx: Vec<$t>,
            hap: Vec<u8>,
            valid: usize,
        }

        impl $name {
            const W: usize = $lanes::W;

            fn reset(&mut self) {
                self.ready = false;
                self.hap.clear();
                self.valid = 0;
            }

            fn prepare(&mut self, p: &ReadProbs<$t>, codes: &[u8]) {
                let rows = codes.len();
                let w = Self::W;
                let rev = |v: &[$t], out: &mut Vec<$t>| {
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
                    self.codes[rows - 1 - k + w] = <$int>::from(base_bits(c));
                }
                self.ready = true;
            }

            /// Same result as `Matrices::fill` for the same read and haplotype.
            ///
            /// # Safety
            /// The CPU must support the target features.
            #[target_feature(enable = $features)]
            unsafe fn run(
                &mut self,
                p: &ReadProbs<$t>,
                codes: &[u8],
                hap: &[u8],
                init_y: $t,
            ) -> $t {
                use $lanes::*;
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
                let zero = set1(0.0);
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
                    let mut hc = [0; W];
                    for l in 0..w {
                        hc[l] = <$int>::from(base_bits(code(hap[j0 + l - 1])));
                    }
                    // SAFETY: `hc` holds W values.
                    let hv = unsafe { load_bits(hc.as_ptr()) };
                    let (mut m1, mut x1, mut y1) = (zero, zero, set1(init_y));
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
                                load(pmm.add(bb)),
                                load(pgapm.add(bb)),
                                load(pmx.add(bb)),
                                load(pxx.add(bb)),
                                load(pmy.add(bb)),
                                load(pyy.add(bb)),
                                load(phit.add(bb)),
                                load(pmiss.add(bb)),
                                load_bits(pcodes.add(bb)),
                                pm1,
                                py1,
                                px2,
                            )
                        };
                        let lm1 = shift(m1, pm1);
                        let ly1 = shift(y1, py1);
                        let lx2 = shift(x2, px2);
                        let a = mul(lm2, mm);
                        let a = fma(lx2, gapm, a);
                        let a = fma(ly2, gapm, a);
                        // A hit when the bases match or either is N (`base_bits`).
                        let pri = emission(rc, hv, hit, miss);
                        let mv = mul(a, pri);
                        let xv = fma(x1, xx, mul(m1, mx));
                        let yv = fma(ly1, yy, mul(lm1, my));
                        let lo = t.saturating_sub(rows);
                        let hi = w.min(t);
                        // Lane W - 1 is the block's last column: keep it as edge b + 1.
                        if w == W && t >= W && t - (W - 1) <= rows {
                            let at = eout + t - (W - 1);
                            // SAFETY: only lane W - 1 is written, at `at`, inside the edges.
                            unsafe {
                                store_lane(pem.wrapping_add(at).wrapping_sub(W - 1), W - 1, mv);
                                store_lane(pex.wrapping_add(at).wrapping_sub(W - 1), W - 1, xv);
                                store_lane(pey.wrapping_add(at).wrapping_sub(W - 1), W - 1, yv);
                            }
                        }
                        // The lane at the last row: keep its M and X.
                        if t >= rows && t - rows < w {
                            let l = t - rows;
                            // SAFETY: only lane l is written, at `j0 + l <= n`.
                            unsafe {
                                store_lane(plm.add(j0), l, mv);
                                store_lane(plx.add(j0), l, xv);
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
                            m1 = active(lo, hi, m1, mv);
                            x1 = active(lo, hi, x1, xv);
                            y1 = active(lo, hi, y1, yv);
                        }
                    }
                }
                self.hap.clear();
                self.hap.extend_from_slice(hap);
                self.valid = n;
                let mut sm: $t = 0.0;
                let mut sx: $t = 0.0;
                for j in 1..=n {
                    sm += self.lm[j];
                    sx += self.lx[j];
                }
                sm + sx
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
vector_kernel!(Avx512Float, avx512_f32, f32, i32, "avx512f");
#[cfg(target_arch = "x86_64")]
vector_kernel!(Avx512Double, avx512_f64, f64, i64, "avx512f");
#[cfg(target_arch = "x86_64")]
vector_kernel!(Avx2Float, avx2_f32, f32, i32, "avx2,fma");
#[cfg(target_arch = "x86_64")]
vector_kernel!(Avx2Double, avx2_f64, f64, i64, "avx2,fma");

/// 16 lanes of `f32` with AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512_f32 {
    use std::arch::x86_64::*;

    pub const W: usize = 16;

    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn set1(x: f32) -> __m512 {
        _mm512_set1_ps(x)
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn load(p: *const f32) -> __m512 {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm512_loadu_ps(p) }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn load_bits(p: *const i32) -> __m512i {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm512_loadu_si512(p.cast()) }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn mul(a: __m512, b: __m512) -> __m512 {
        _mm512_mul_ps(a, b)
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn fma(a: __m512, b: __m512, c: __m512) -> __m512 {
        _mm512_fmadd_ps(a, b, c)
    }
    /// Lanes moved up by one, lane 0 taking `s`.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn shift(v: __m512, s: f32) -> __m512 {
        _mm512_castsi512_ps(_mm512_alignr_epi32::<15>(
            _mm512_castps_si512(v),
            _mm512_castps_si512(_mm512_set1_ps(s)),
        ))
    }
    /// `hit` where the base bits share one, else `miss`.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn emission(read: __m512i, hap: __m512i, hit: __m512, miss: __m512) -> __m512 {
        _mm512_mask_blend_ps(_mm512_test_epi32_mask(read, hap), miss, hit)
    }
    /// `new` in the lanes lo <= l < hi, `old` in the others.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn active(lo: usize, hi: usize, old: __m512, new: __m512) -> __m512 {
        let mask = ((1u32 << hi) - 1) & !((1u32 << lo) - 1);
        _mm512_mask_mov_ps(old, mask as u16, new)
    }
    /// Write lane `l` of `v` to `p + l`, and nothing else.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn store_lane(p: *mut f32, l: usize, v: __m512) {
        // SAFETY: the caller gives a writable `p + l`.
        unsafe { _mm512_mask_storeu_ps(p, 1 << l, v) }
    }
}

/// 8 lanes of `f64` with AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512_f64 {
    use std::arch::x86_64::*;

    pub const W: usize = 8;

    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn set1(x: f64) -> __m512d {
        _mm512_set1_pd(x)
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn load(p: *const f64) -> __m512d {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm512_loadu_pd(p) }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn load_bits(p: *const i64) -> __m512i {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm512_loadu_si512(p.cast()) }
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn mul(a: __m512d, b: __m512d) -> __m512d {
        _mm512_mul_pd(a, b)
    }
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn fma(a: __m512d, b: __m512d, c: __m512d) -> __m512d {
        _mm512_fmadd_pd(a, b, c)
    }
    /// Lanes moved up by one, lane 0 taking `s`.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn shift(v: __m512d, s: f64) -> __m512d {
        _mm512_castsi512_pd(_mm512_alignr_epi64::<7>(
            _mm512_castpd_si512(v),
            _mm512_castpd_si512(_mm512_set1_pd(s)),
        ))
    }
    /// `hit` where the base bits share one, else `miss`.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn emission(read: __m512i, hap: __m512i, hit: __m512d, miss: __m512d) -> __m512d {
        _mm512_mask_blend_pd(_mm512_test_epi64_mask(read, hap), miss, hit)
    }
    /// `new` in the lanes lo <= l < hi, `old` in the others.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub fn active(lo: usize, hi: usize, old: __m512d, new: __m512d) -> __m512d {
        let mask = ((1u32 << hi) - 1) & !((1u32 << lo) - 1);
        _mm512_mask_mov_pd(old, mask as u8, new)
    }
    /// Write lane `l` of `v` to `p + l`, and nothing else.
    #[inline]
    #[target_feature(enable = "avx512f")]
    pub unsafe fn store_lane(p: *mut f64, l: usize, v: __m512d) {
        // SAFETY: the caller gives a writable `p + l`.
        unsafe { _mm512_mask_storeu_pd(p, 1 << l, v) }
    }
}

/// 8 lanes of `f32` with AVX2 and FMA, for CPUs without AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx2_f32 {
    use std::arch::x86_64::*;

    pub const W: usize = 8;

    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn lanes() -> __m256i {
        _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn set1(x: f32) -> __m256 {
        _mm256_set1_ps(x)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn load(p: *const f32) -> __m256 {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm256_loadu_ps(p) }
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn load_bits(p: *const i32) -> __m256i {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm256_loadu_si256(p.cast()) }
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn mul(a: __m256, b: __m256) -> __m256 {
        _mm256_mul_ps(a, b)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn fma(a: __m256, b: __m256, c: __m256) -> __m256 {
        _mm256_fmadd_ps(a, b, c)
    }
    /// Lanes moved up by one, lane 0 taking `s`.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn shift(v: __m256, s: f32) -> __m256 {
        let up = _mm256_permutevar8x32_ps(v, _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6));
        _mm256_blend_ps::<1>(up, _mm256_set1_ps(s))
    }
    /// `hit` where the base bits share one, else `miss`.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn emission(read: __m256i, hap: __m256i, hit: __m256, miss: __m256) -> __m256 {
        let none = _mm256_cmpeq_epi32(_mm256_and_si256(read, hap), _mm256_setzero_si256());
        _mm256_blendv_ps(hit, miss, _mm256_castsi256_ps(none))
    }
    /// `new` in the lanes lo <= l < hi, `old` in the others.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn active(lo: usize, hi: usize, old: __m256, new: __m256) -> __m256 {
        let mask = _mm256_and_si256(
            _mm256_cmpgt_epi32(_mm256_set1_epi32(hi as i32), lanes()),
            _mm256_cmpgt_epi32(lanes(), _mm256_set1_epi32(lo as i32 - 1)),
        );
        _mm256_blendv_ps(old, new, _mm256_castsi256_ps(mask))
    }
    /// Write lane `l` of `v` to `p + l`, and nothing else.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn store_lane(p: *mut f32, l: usize, v: __m256) {
        let k = _mm256_cmpeq_epi32(lanes(), _mm256_set1_epi32(l as i32));
        // SAFETY: the caller gives a writable `p + l`.
        unsafe { _mm256_maskstore_ps(p, k, v) }
    }
}

/// 4 lanes of `f64` with AVX2 and FMA, for CPUs without AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx2_f64 {
    use std::arch::x86_64::*;

    pub const W: usize = 4;

    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn lanes() -> __m256i {
        _mm256_setr_epi64x(0, 1, 2, 3)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn set1(x: f64) -> __m256d {
        _mm256_set1_pd(x)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn load(p: *const f64) -> __m256d {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm256_loadu_pd(p) }
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn load_bits(p: *const i64) -> __m256i {
        // SAFETY: the caller gives W readable values.
        unsafe { _mm256_loadu_si256(p.cast()) }
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn mul(a: __m256d, b: __m256d) -> __m256d {
        _mm256_mul_pd(a, b)
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn fma(a: __m256d, b: __m256d, c: __m256d) -> __m256d {
        _mm256_fmadd_pd(a, b, c)
    }
    /// Lanes moved up by one, lane 0 taking `s`.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn shift(v: __m256d, s: f64) -> __m256d {
        let up = _mm256_permute4x64_pd::<0b10_01_00_11>(v);
        _mm256_blend_pd::<1>(up, _mm256_set1_pd(s))
    }
    /// `hit` where the base bits share one, else `miss`.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn emission(read: __m256i, hap: __m256i, hit: __m256d, miss: __m256d) -> __m256d {
        let none = _mm256_cmpeq_epi64(_mm256_and_si256(read, hap), _mm256_setzero_si256());
        _mm256_blendv_pd(hit, miss, _mm256_castsi256_pd(none))
    }
    /// `new` in the lanes lo <= l < hi, `old` in the others.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub fn active(lo: usize, hi: usize, old: __m256d, new: __m256d) -> __m256d {
        let mask = _mm256_and_si256(
            _mm256_cmpgt_epi64(_mm256_set1_epi64x(hi as i64), lanes()),
            _mm256_cmpgt_epi64(lanes(), _mm256_set1_epi64x(lo as i64 - 1)),
        );
        _mm256_blendv_pd(old, new, _mm256_castsi256_pd(mask))
    }
    /// Write lane `l` of `v` to `p + l`, and nothing else.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn store_lane(p: *mut f64, l: usize, v: __m256d) {
        let k = _mm256_cmpeq_epi64(lanes(), _mm256_set1_epi64x(l as i64));
        // SAFETY: the caller gives a writable `p + l`.
        unsafe { _mm256_maskstore_pd(p, k, v) }
    }
}

/// Which kernels to use: the best the CPU has, or a narrower one
/// (for tests; all give the same bits).
#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
enum Kernel {
    #[default]
    Auto,
    #[cfg_attr(not(test), allow(dead_code))]
    Avx2,
    Scalar,
}

#[cfg(target_arch = "x86_64")]
enum Vectors {
    Avx512,
    Avx2,
}

/// GKL PairHMM for one read against many haplotypes.
#[derive(Default)]
pub struct GklPairHmm {
    codes: Vec<u8>,
    /// Base, insertion, deletion and gap continuation qualities.
    quals: [Vec<u8>; 4],
    pf: ReadProbs<f32>,
    /// Filled only for a read that needs double precision (`double_ready`).
    pd: ReadProbs<f64>,
    double_ready: bool,
    mf: Matrices<f32>,
    md: Matrices<f64>,
    #[cfg(target_arch = "x86_64")]
    f512: Avx512Float,
    #[cfg(target_arch = "x86_64")]
    d512: Avx512Double,
    #[cfg(target_arch = "x86_64")]
    f2: Avx2Float,
    #[cfg(target_arch = "x86_64")]
    d2: Avx2Double,
    /// Kernel choice; `Auto` outside tests.
    kernel: Kernel,
}

impl GklPairHmm {
    pub fn new() -> Self {
        Self::default()
    }

    /// Precompute the read's transition and emission probabilities.
    pub fn load_read(&mut self, bases: &[u8], quals: &[u8], ins: &[u8], del: &[u8], gcp: &[u8]) {
        self.codes.clear();
        self.codes.extend(bases.iter().map(|&b| code(b)));
        for (own, given) in self.quals.iter_mut().zip([quals, ins, del, gcp]) {
            own.clear();
            own.extend_from_slice(given);
        }
        self.pf.fill(float_tables(), &self.quals);
        self.double_ready = false;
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
            self.f512.reset();
            self.d512.reset();
            self.f2.reset();
            self.d2.reset();
        }
    }

    /// The vector instructions to use, `None` for the scalar kernels. All give
    /// the same bits.
    #[cfg(target_arch = "x86_64")]
    fn vectors(&self) -> Option<Vectors> {
        use std::arch::is_x86_feature_detected as has;
        if self.kernel == Kernel::Auto && has!("avx512f") && has!("fma") {
            return Some(Vectors::Avx512);
        }
        if self.kernel != Kernel::Scalar && has!("avx2") && has!("fma") {
            return Some(Vectors::Avx2);
        }
        None
    }

    fn float_run(&mut self, hap: &[u8], init: f32) -> f32 {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: `vectors` checked that the CPU has the instructions.
        match self.vectors() {
            Some(Vectors::Avx512) => {
                return unsafe { self.f512.run(&self.pf, &self.codes, hap, init) };
            }
            Some(Vectors::Avx2) => {
                return unsafe { self.f2.run(&self.pf, &self.codes, hap, init) };
            }
            None => {}
        }
        self.mf.run(&self.pf, &self.codes, hap, init)
    }

    /// Reads far from every haplotype need this for most of them. Each kernel
    /// reuses the prefix shared with the last haplotype it ran itself.
    fn double_run(&mut self, hap: &[u8], init: f64) -> f64 {
        if !self.double_ready {
            self.pd.fill(double_tables(), &self.quals);
            self.double_ready = true;
        }
        #[cfg(target_arch = "x86_64")]
        // SAFETY: `vectors` checked that the CPU has the instructions.
        match self.vectors() {
            Some(Vectors::Avx512) => {
                return unsafe { self.d512.run(&self.pd, &self.codes, hap, init) };
            }
            Some(Vectors::Avx2) => {
                return unsafe { self.d2.run(&self.pd, &self.codes, hap, init) };
            }
            None => {}
        }
        self.md.run(&self.pd, &self.codes, hap, init)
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
            let rd = self.double_run(hap, init_d);
            return rd.log10() - td.log10_initial;
        }
        f64::from(r.log10() - tf.log10_initial)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The AVX-512 and AVX2 kernels give the same bits as the scalar one, also when
    /// it reuses the columns of a shared prefix, in float and in double precision.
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
        let (mut checked, mut doubles) = (0, 0);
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
            // A third of the reads is far from the haplotypes, so that the
            // float result underflows and the double kernels run.
            let far = rnd(3) == 0;
            for _ in 0..if far { 10 + rnd(40) } else { rnd(6) } {
                let k = rnd(read.len() as u64) as usize;
                read[k] = b"ACGTN"[rnd(5) as usize];
            }
            let low = if far { 25 } else { 2 };
            let q: Vec<u8> = (0..rl)
                .map(|_| low + rnd(16 + 24 * u64::from(!far)) as u8)
                .collect();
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
                // Below MIN_ACCEPTED, less the 2^120 the matrices start from.
                doubles += u32::from(b < -65.0);
            }
        }
        assert_eq!(checked, 1600);
        assert!(doubles > 100, "{doubles} pairs in double precision");
    }
}
