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

/// GKL PairHMM for one read against many haplotypes.
#[derive(Default)]
pub struct GklPairHmm {
    codes: Vec<u8>,
    pf: ReadProbs<f32>,
    pd: ReadProbs<f64>,
    mf: Matrices<f32>,
    md: Matrices<f64>,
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
    }

    /// log10 P(read | haplotype) as GATK's native PairHMM reports it.
    pub fn log10_likelihood(&mut self, hap: &[u8]) -> f64 {
        if hap.is_empty() || self.codes.is_empty() {
            return f64::NEG_INFINITY;
        }
        let tf = float_tables();
        let init_f = tf.initial / hap.len() as f32;
        let r = self.mf.run(&self.pf, &self.codes, hap, init_f);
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
