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
    /// software `fma` is only slower).
    fn run(&mut self, p: &ReadProbs<T>, codes: &[u8], hap: &[u8], init_y: T) -> T {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("fma") {
                // SAFETY: the CPU supports FMA.
                return unsafe { self.fill_fma(p, codes, hap, init_y) };
            }
        }
        self.fill(p, codes, hap, init_y)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "fma")]
    unsafe fn fill_fma(&mut self, p: &ReadProbs<T>, codes: &[u8], hap: &[u8], init_y: T) -> T {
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
        for j in shared + 1..=n {
            let prior = &self.prior[code(hap[j - 1]) as usize][..rows];
            let (pm, cm) = self.m[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            let (px, cx) = self.x[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            let (py, cy) = self.y[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            cm[0] = zero;
            cx[0] = zero;
            cy[0] = init_y;
            // Match and deletion states depend only on the previous column.
            {
                let (pm0, px0, py0) = (&pm[..rows], &px[..rows], &py[..rows]);
                let (pm1, py1) = (&pm[1..=rows], &py[1..=rows]);
                let (cm1, cy1) = (&mut cm[1..=rows], &mut cy[1..=rows]);
                for k in 0..rows {
                    let t = pm0[k].mul(mm[k]);
                    let t = px0[k].fma(gapm[k], t);
                    let t = py0[k].fma(gapm[k], t);
                    cm1[k] = t.mul(prior[k]);
                    cy1[k] = py1[k].fma(yy[k], pm1[k].mul(my[k]));
                }
            }
            // The insertion state runs down the column.
            let mut xv = zero;
            for k in 0..rows {
                xv = xv.fma(xx[k], cm[k].mul(mx[k]));
                cx[k + 1] = xv;
            }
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
