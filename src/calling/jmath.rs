//! Java's floating-point library functions, bit for bit.
//!
//! GATK runs on Java, whose `Math.log`, `Math.log10`, `Math.exp` and
//! `Math.pow` on x86-64 are Intel's math library functions, not fdlibm and not
//! glibc. They differ from Rust's `f64` methods in the last bit for roughly
//! 0.01% to 2% of inputs, which is enough to reorder tied k-best assembly
//! paths or move a likelihood across a rounding boundary. [`super::intel_libm`]
//! holds Intel's own permissively licensed release of them; on other
//! architectures these fall back to Rust's own functions.

/// `Double.compare(x, y)`: 0.0 is above -0.0, and a NaN, whatever its sign, equal to
/// itself and above all else.
pub fn compare(x: f64, y: f64) -> std::cmp::Ordering {
    match (x.is_nan(), y.is_nan()) {
        (false, false) => x.total_cmp(&y),
        (x, y) => x.cmp(&y),
    }
}

/// `Math.log10(x)`.
pub fn log10(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        super::intel_libm::log10(x)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.log10()
    }
}

/// `Math.log(x)`.
pub fn ln(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        super::intel_libm::log(x)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.ln()
    }
}

/// `Math.exp(x)`.
pub fn exp(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        super::intel_libm::exp(x)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.exp()
    }
}

/// `Math.pow(x, y)`.
///
/// Measured against Java, squares are `x * x` and square roots are correctly
/// rounded. Java's documentation asks for NaN where C's `pow` gives 1: a NaN
/// exponent, or an infinite one with a base of 1 or -1.
pub fn pow(x: f64, y: f64) -> f64 {
    if y == 2.0 {
        return x * x;
    }
    if y == 0.5 && x > 0.0 {
        return x.sqrt();
    }
    if y.is_nan() || (y.is_infinite() && x.abs() == 1.0) {
        return f64::NAN;
    }
    #[cfg(target_arch = "x86_64")]
    {
        super::intel_libm::pow(x, y)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.powf(y)
    }
}

/// `Math.pow(10, y)`, the same as [`pow`] and faster for the exponents of
/// likelihoods, from -64 to 0.
#[inline]
pub fn pow10(y: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    if (-64.0..=-1e-9).contains(&y) {
        return pow10_small(y);
    }
    pow(10.0, y)
}

/// The steps of Intel's `pow` for a base of 10. Those that depend only on the
/// base make its log2, which is a constant here: Intel's code starts it from
/// `rcpps`, but rounds that so that every processor gets the same for 10.
#[cfg(target_arch = "x86_64")]
#[inline]
fn pow10_small(y: f64) -> f64 {
    use super::intel_libm::{POW_E_COEFF, POW_T_EXP};
    /// log2(10) in two parts.
    const LOG2: [f64; 2] = [
        f64::from_bits(0x400a934f_08000000),
        f64::from_bits(0x3e479a37_15fc9258),
    ];
    const LN2: f64 = f64::from_bits(0x3fe62e42_fefa39ef);
    /// Added to a number, it leaves the number in units of 1/256 in the low bits.
    const SHIFTER: f64 = f64::from_bits(0x42b80000_00000000);
    let double = |t: &[u32], i: usize| u64::from(t[i + 1]) << 32 | u64::from(t[i]);
    let c = |i: usize| f64::from_bits(double(&POW_E_COEFF, 2 * i));
    // y * log2(10) = n / 256 + z
    let high = f64::from_bits(y.to_bits() & 0xffff_fff8_0000_0000);
    let main = high * LOG2[0];
    let shifted = SHIFTER + main;
    let n = shifted.to_bits() as u32;
    let rest = (main - (shifted - SHIFTER)) + (y - high) * LOG2[0];
    let z = y * LOG2[1] + rest;
    // 2^(n / 256), in two parts
    let row = 4 * (n & 0xff) as usize;
    let power = u64::from((n << 12) & 0xfff0_0000) << 32;
    let t = f64::from_bits(double(&POW_T_EXP, row).wrapping_add(power));
    let t_low = f64::from_bits(double(&POW_T_EXP, row + 2).wrapping_add(power));
    // times 2^z
    let z2 = z * z;
    let odd = z2 * (c(3) + c(1) * z);
    let even = (z2 * z2) * (c(2) + c(0) * z);
    ((even * t + (LN2 * z * t + t_low)) + odd * t) + t
}

/// The high word of a double's bits.
fn high(x: f64) -> i32 {
    (x.to_bits() >> 32) as i32
}

/// `x` with `add` added to its high word, which scales it by a power of 2.
fn add_high(x: f64, add: i32) -> f64 {
    let bits = x.to_bits();
    let word = ((bits >> 32) as i32).wrapping_add(add) as u32;
    f64::from_bits(u64::from(word) << 32 | (bits & 0xffff_ffff))
}

const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);

/// `Math.log1p(x)`, which Java takes from fdlibm on every machine.
pub fn log1p(x: f64) -> f64 {
    const LP: [f64; 7] = [
        f64::from_bits(0x3fe5_5555_5555_5593),
        f64::from_bits(0x3fd9_9999_9997_fa04),
        f64::from_bits(0x3fd2_4924_9422_9359),
        f64::from_bits(0x3fcc_71c5_1d8e_78af),
        f64::from_bits(0x3fc7_4664_96cb_03de),
        f64::from_bits(0x3fc3_9a09_d078_c69f),
        f64::from_bits(0x3fc2_f112_df3e_5244),
    ];
    let hx = high(x);
    let ax = hx & 0x7fff_ffff;
    let (mut f, mut hu, mut k, mut c) = (0.0, 0, 1, 0.0);
    if hx < 0x3fda_827a {
        if ax >= 0x3ff0_0000 {
            return if x == -1.0 {
                f64::NEG_INFINITY
            } else {
                f64::NAN
            };
        }
        if ax < 0x3e20_0000 {
            return if ax < 0x3c90_0000 { x } else { x - x * x * 0.5 };
        }
        if hx > 0 || hx <= 0xbfd2_bec3_u32 as i32 {
            (k, f, hu) = (0, x, 1);
        }
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    if k != 0 {
        let mut u;
        if hx < 0x4340_0000 {
            u = 1.0 + x;
            hu = high(u);
            k = (hu >> 20) - 1023;
            c = if k > 0 { 1.0 - (u - x) } else { x - (u - 1.0) } / u;
        } else {
            u = x;
            hu = high(u);
            k = (hu >> 20) - 1023;
            c = 0.0;
        }
        hu &= 0x000f_ffff;
        let low = u.to_bits() & 0xffff_ffff;
        if hu < 0x6a09e {
            u = f64::from_bits(u64::from((hu | 0x3ff0_0000) as u32) << 32 | low);
        } else {
            k += 1;
            u = f64::from_bits(u64::from((hu | 0x3fe0_0000) as u32) << 32 | low);
            hu = (0x0010_0000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    let hfsq = 0.5 * f * f;
    let kd = f64::from(k);
    if hu == 0 {
        if f == 0.0 {
            return if k == 0 {
                0.0
            } else {
                kd * LN2_HI + (c + kd * LN2_LO)
            };
        }
        let r = hfsq * (1.0 - 0.666_666_666_666_666_7 * f);
        return match k {
            0 => f - r,
            _ => kd * LN2_HI - ((r - (kd * LN2_LO + c)) - f),
        };
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let r = z
        * (LP[0] + z * (LP[1] + z * (LP[2] + z * (LP[3] + z * (LP[4] + z * (LP[5] + z * LP[6]))))));
    match k {
        0 => f - (hfsq - s * (hfsq + r)),
        _ => kd * LN2_HI - ((hfsq - (s * (hfsq + r) + (kd * LN2_LO + c))) - f),
    }
}

/// `Math.expm1(x)`, which Java takes from fdlibm on every machine.
pub fn expm1(x: f64) -> f64 {
    const Q: [f64; 5] = [
        f64::from_bits(0xbfa1_1111_1111_10f4),
        f64::from_bits(0x3f5a_01a0_19fe_5585),
        f64::from_bits(0xbf14_ce19_9eaa_dbb7),
        f64::from_bits(0x3ed0_cfca_86e6_5239),
        f64::from_bits(0xbe8a_fdb7_6e09_c32d),
    ];
    let hx = high(x) & 0x7fff_ffff;
    let negative = x.is_sign_negative();
    if hx >= 0x4043_687a {
        if hx >= 0x4086_2e42 {
            if x.is_nan() {
                return x;
            }
            if x.is_infinite() {
                return if negative { -1.0 } else { x };
            }
            if x > 709.782_712_893_384 {
                return f64::INFINITY;
            }
        }
        if negative {
            return -1.0;
        }
    }
    let (mut c, mut k) = (0.0, 0);
    let mut x = x;
    if hx > 0x3fd6_2e42 {
        let (hi, lo);
        if hx < 0x3ff0_a2b2 {
            (hi, lo, k) = match negative {
                false => (x - LN2_HI, LN2_LO, 1),
                true => (x + LN2_HI, -LN2_LO, -1),
            };
        } else {
            let half = if negative { -0.5 } else { 0.5 };
            k = (std::f64::consts::LOG2_E * x + half) as i32;
            let t = f64::from(k);
            (hi, lo) = (x - t * LN2_HI, t * LN2_LO);
        }
        x = hi - lo;
        c = (hi - x) - lo;
    } else if hx < 0x3c90_0000 {
        return x;
    }
    let hfx = 0.5 * x;
    let hxs = x * hfx;
    let r1 = 1.0 + hxs * (Q[0] + hxs * (Q[1] + hxs * (Q[2] + hxs * (Q[3] + hxs * Q[4]))));
    let t = 3.0 - r1 * hfx;
    let mut e = hxs * ((r1 - t) / (6.0 - x * t));
    if k == 0 {
        return x - (x * e - hxs);
    }
    e = x * (e - c) - c;
    e -= hxs;
    match k {
        -1 => return 0.5 * (x - e) - 0.5,
        1 if x < -0.25 => return -2.0 * (e - (x + 0.5)),
        1 => return 1.0 + 2.0 * (x - e),
        _ => {}
    }
    if k <= -2 || k > 56 {
        return add_high(1.0 - (e - x), k << 20) - 1.0;
    }
    if k < 20 {
        let t = f64::from_bits(u64::from((0x3ff0_0000 - (0x0020_0000 >> k)) as u32) << 32);
        return add_high(t - (e - x), k << 20);
    }
    let t = f64::from_bits(u64::from(((0x3ff - k) << 20) as u32) << 32);
    add_high((x - (e + t)) + 1.0, k << 20)
}

/// `StrictMath.log(x)`, which Java defines as the result of fdlibm's `log`.
/// `java.util.Random.nextGaussian` uses it.
///
/// Translated from fdlibm's `e_log.c`, which carries this notice:
///
/// ```text
/// ====================================================
/// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
///
/// Developed at SunSoft, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this
/// software is freely granted, provided that this notice
/// is preserved.
/// ====================================================
/// ```
pub fn strict_log(x: f64) -> f64 {
    const LN2_HI: f64 = f64::from_bits(0x3fe62e42_fee00000);
    const LN2_LO: f64 = f64::from_bits(0x3dea39ef_35793c76);
    const TWO54: f64 = f64::from_bits(0x43500000_00000000);
    // Lg1 to Lg7
    const LG: [f64; 7] = [
        f64::from_bits(0x3fe55555_55555593),
        f64::from_bits(0x3fd99999_9997fa04),
        f64::from_bits(0x3fd24924_94229359),
        f64::from_bits(0x3fcc71c5_1d8e78af),
        f64::from_bits(0x3fc74664_96cb03de),
        f64::from_bits(0x3fc39a09_d078c69f),
        f64::from_bits(0x3fc2f112_df3e5244),
    ];
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return x;
    }
    // x = 2^k * (1 + f) with 1 + f in [sqrt(1/2), sqrt(2))
    let (x, k) = if x < f64::MIN_POSITIVE {
        (x * TWO54, -54)
    } else {
        (x, 0)
    };
    let bits = x.to_bits();
    let high = (bits >> 32) as i32 & 0x000f_ffff;
    let up = (high + 0x9_5f64) & 0x10_0000;
    let k = k + (bits >> 52) as i32 - 1023 + (up >> 20);
    let mantissa = ((high | (up ^ 0x3ff0_0000)) as u64) << 32 | (bits & 0xffff_ffff);
    let f = f64::from_bits(mantissa) - 1.0;
    let k = f64::from(k);
    if (0x000f_ffff & (2 + high)) < 3 {
        // |f| < 2^-20
        if f == 0.0 {
            return if k == 0.0 {
                0.0
            } else {
                k * LN2_HI + k * LN2_LO
            };
        }
        let r = f * f * (0.5 - 0.333_333_333_333_333_33 * f);
        return if k == 0.0 {
            f - r
        } else {
            k * LN2_HI - ((r - k * LN2_LO) - f)
        };
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let w = z * z;
    let even = w * (LG[1] + w * (LG[3] + w * LG[5]));
    let odd = z * (LG[0] + w * (LG[2] + w * (LG[4] + w * LG[6])));
    let r = odd + even;
    if ((high - 0x6_147a) | (0x6_b851 - high)) > 0 {
        let hfsq = 0.5 * f * f;
        if k == 0.0 {
            f - (hfsq - s * (hfsq + r))
        } else {
            k * LN2_HI - ((hfsq - (s * (hfsq + r) + k * LN2_LO)) - f)
        }
    } else if k == 0.0 {
        f - s * (f - r)
    } else {
        k * LN2_HI - ((s * (f - r) - k * LN2_LO) - f)
    }
}

/// The seed of GATK's tool-wide random generator (`Utils.getRandomGenerator`).
pub const GATK_SEED: i64 = 47382911;

/// `java.util.Random`, enough for `nextInt(bound)` and `nextGaussian`. Java's
/// API documentation fixes the algorithm of each method, so that every Java
/// implementation gives the same numbers; this follows that documentation.
pub struct JavaRandom {
    seed: u64,
    next_next: Option<f64>,
}

impl JavaRandom {
    const MULT: u64 = 0x5DEECE66D;
    const MASK: u64 = (1 << 48) - 1;

    pub fn new(seed: i64) -> Self {
        Self {
            seed: (seed as u64 ^ Self::MULT) & Self::MASK,
            next_next: None,
        }
    }

    fn next(&mut self, bits: u32) -> u64 {
        self.seed = (self.seed.wrapping_mul(Self::MULT).wrapping_add(0xB)) & Self::MASK;
        self.seed >> (48 - bits)
    }

    /// `nextInt(bound)` for a bound above 0.
    pub fn next_int(&mut self, bound: u32) -> u32 {
        let bound = u64::from(bound);
        let r = self.next(31);
        if bound.is_power_of_two() {
            return ((bound * r) >> 31) as u32;
        }
        let mut u = r;
        loop {
            let r = u % bound;
            // Java's test for a draw from the incomplete last range, where
            // `u - r + (bound - 1)` overflows an int.
            if u - r + (bound - 1) < 1 << 31 {
                return r as u32;
            }
            u = self.next(31);
        }
    }

    fn next_double(&mut self) -> f64 {
        let hi = self.next(26);
        let lo = self.next(27);
        ((hi << 27) + lo) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    pub fn next_gaussian(&mut self) -> f64 {
        if let Some(v) = self.next_next.take() {
            return v;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let m = (-2.0 * strict_log(s) / s).sqrt();
                self.next_next = Some(v2 * m);
                return v1 * m;
            }
        }
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
mod tests {
    use super::*;

    // Inputs where Java's result differs from Rust's own function, taken
    // from Java 21 on x86-64.
    fn check1(f: fn(f64) -> f64, cases: &[(u64, u64)]) {
        for &(x, y) in cases {
            let got = f(f64::from_bits(x));
            assert_eq!(got.to_bits(), y, "x={:e}", f64::from_bits(x));
        }
    }

    #[test]
    fn log10_matches_java() {
        check1(
            log10,
            &[
                (0x4026000000000000, 0x3ff0a98b6050c56f), // log10(11)
                (0x3fe2d8d2fd92c183, 0xbfcd6da3e0258f24),
                (0x410ad95f51defd01, 0x40155e8918377dc1),
                (0x411aee068a822047, 0x4016941fe1499f57),
                (0x3fe31d9130b7200a, 0xbfcca44fc3d74797),
            ],
        );
    }

    #[test]
    fn log1p_and_expm1_match_java() {
        let half = (-0.5f64).to_bits();
        let both = [
            (0xbfd11854019f2b38, 0xbfd3e37bbd8eb50d),
            (0xbfd6441f075d0959, 0xbfdb5d4b9e414dbb),
            (0xbfd7b156726a5cac, 0xbfdd9729246e3108),
            (0xbfd3c7e04dfddf6b, 0xbfd7a98ba8e09153),
            (0xbfd0bb71faea59fe, 0xbfd3653c63eadb1a),
        ];
        check1(log1p, &both);
        check1(log1p, &[(half, (-std::f64::consts::LN_2).to_bits())]);
        let both = [
            (0xbfd595e775147ca0, 0xbfd25286e671679a),
            (0xbfd0bd1cedc1b019, 0xbfcd75200b2d530c),
            (0xbfd3fc3a0022e9b3, 0xbfd12a72d1c0baa0),
            (0xbfd792565d5d88a5, 0xbfd3b7d4674e84bd),
            (0x402b128d570f9cf8, 0x412714d44d25564b),
        ];
        check1(expm1, &both);
        assert_eq!(expm1(f64::NEG_INFINITY), -1.0);
        assert!(log1p(-2.0).is_nan());
    }

    #[test]
    fn ln_matches_java() {
        check1(
            ln,
            &[
                (0x3fe64803703f8463, 0xbfd72acfd8104ac5),
                (0x3fc3be33469948e0, 0xbffde860a45e3334),
                (0x3fece726ea85f88b, 0xbfba0f159014cce7),
                (0x3fe20093fc87f1aa, 0xbfe2685aff273c95),
            ],
        );
    }

    #[test]
    fn exp_matches_java() {
        check1(
            exp,
            &[
                (0xc085eb160edbbd11, 0x00b1517d716245dd),
                (0x3fe5f03676ba0900, 0x3fffc22f793b31c0),
                (0xc0291937ae12cdf3, 0x3ecdc24f06908497),
                (0x406eca4aec9be4f0, 0x5624a28b492e0b68),
            ],
        );
    }

    #[test]
    fn pow_matches_java() {
        for &(x, y, z) in &[
            (
                0x3fe868c85c419374u64,
                0x4087680000000000u64,
                0x2da54325c1e2c4aau64,
            ),
            (0x173802c0a001129c, 0x3fdfdb0127869928, 0x2bab2a6bc1355d84),
            (0xc01ef576aa36b5f2, 0xc026000000000000, 0xbde70590249deb40),
            (0x404c1db49cb3899e, 0xbfee954f2f394234, 0x3f95c44bdbacba8c),
            (0x3feffffefe898eac, 0x414f9a3d65f5e682, 0x3fc18f33b609e3ca),
        ] {
            let got = pow(f64::from_bits(x), f64::from_bits(y));
            assert_eq!(got.to_bits(), z);
        }
        assert_eq!(pow(3.0, 2.0), 9.0);
        assert!(pow(-2.0, 0.5).is_nan());
        assert_eq!(pow(0.0, -1.0), f64::INFINITY);
    }

    #[test]
    fn strict_log_matches_fdlibm() {
        check1(
            strict_log,
            &[
                (0x3fddf2f006273288, 0xbfe84ce80778a718),
                (0x3fd70c1c992553a6, 0xbff05762485525b6),
                (0x3fea534999379014, 0xbfc8fc70ada8a6f6),
                (0x3fbb45d9052bc140, 0xc001ea0ec8917db2),
            ],
        );
    }

    #[test]
    fn pow10_is_pow() {
        let same = |y: f64| assert_eq!(pow10(y).to_bits(), pow(10.0, y).to_bits(), "{y}");
        let edges = [
            0.0, -0.0, -1e-300, -1e-9, -0.5, -2.0, -16.0, -63.999, -64.0, -65.0, -400.0,
        ];
        edges
            .into_iter()
            .chain([0.5, 1.0, 2.0, 3.25, 400.0])
            .for_each(same);
        [f64::NAN, f64::INFINITY, f64::NEG_INFINITY]
            .into_iter()
            .for_each(same);
        // PLs, and numbers of every size.
        (0..700).for_each(|pl| same(f64::from(pl) / -10.0));
        let mut state = 1u64;
        for _ in 0..CASES {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let part = state as f64 / u64::MAX as f64;
            same(part * -64.0);
            same(-(part * 40.0 - 30.0).exp2());
        }
    }
    const CASES: usize = if cfg!(debug_assertions) {
        100_000
    } else {
        10_000_000
    };
}
