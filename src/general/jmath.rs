//! Java's floating-point library functions, bit for bit.
//!
//! GATK runs on HotSpot, where `Math.log`, `Math.log10`, `Math.exp` and
//! `Math.pow` are Intel LIBM stubs, not fdlibm and not glibc. They differ
//! from Rust's `f64` methods in the last bit for roughly 0.01% to 2% of
//! inputs, which is enough to reorder tied k-best assembly paths or move a
//! likelihood across a rounding boundary. The stubs are translated in
//! [`super::jstub`]; on other architectures these fall back to Rust's own
//! functions.

/// `Math.log10(x)`.
pub fn log10(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        super::jstub::log10(x)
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
        super::jstub::ln(x)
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
        super::jstub::exp(x)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.exp()
    }
}

/// `Math.pow(x, y)`.
pub fn pow(x: f64, y: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        super::jstub::pow(x, y)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.powf(y)
    }
}

/// `StrictMath.log(x)`: JDK 21's `FdLibm.Log`, a port of fdlibm's
/// `e_log.c`. `java.util.Random.nextGaussian` uses it.
pub fn strict_log(x: f64) -> f64 {
    const LN2_HI: f64 = f64::from_bits(0x3fe62e42fee00000);
    const LN2_LO: f64 = f64::from_bits(0x3dea39ef35793c76);
    const LG1: f64 = f64::from_bits(0x3fe5555555555593);
    const LG2: f64 = f64::from_bits(0x3fd999999997fa04);
    const LG3: f64 = f64::from_bits(0x3fd2492494229359);
    const LG4: f64 = f64::from_bits(0x3fcc71c51d8e78af);
    const LG5: f64 = f64::from_bits(0x3fc7466496cb03de);
    const LG6: f64 = f64::from_bits(0x3fc39a09d078c69f);
    const LG7: f64 = f64::from_bits(0x3fc2f112df3e5244);
    const TWO54: f64 = 18014398509481984.0;
    let hi = |v: f64| (v.to_bits() >> 32) as i32;
    let mut x = x;
    let mut hx = hi(x);
    let lx = x.to_bits() as u32 as i32;
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & 0x7fff_ffff) | lx) == 0 {
            return -TWO54 / 0.0;
        }
        if hx < 0 {
            return (x - x) / 0.0;
        }
        k -= 54;
        x *= TWO54;
        hx = hi(x);
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    hx &= 0x000f_ffff;
    let i = (hx + 0x9_5f64) & 0x10_0000;
    x = f64::from_bits(
        (((hx | (i ^ 0x3ff0_0000)) as u32 as u64) << 32) | (x.to_bits() & 0xffff_ffff),
    );
    k += i >> 20;
    let f = x - 1.0;
    if (0x000f_ffff & (2 + hx)) < 3 {
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            let dk = k as f64;
            return dk * LN2_HI + dk * LN2_LO;
        }
        let r = f * f * (0.5 - 0.33333333333333333 * f);
        if k == 0 {
            return f - r;
        }
        let dk = k as f64;
        return dk * LN2_HI - ((r - dk * LN2_LO) - f);
    }
    let s = f / (2.0 + f);
    let dk = k as f64;
    let z = s * s;
    let mut i = hx - 0x6_147a;
    let w = z * z;
    let j = 0x6b851 - hx;
    let t1 = w * (LG2 + w * (LG4 + w * LG6));
    let t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    i |= j;
    let r = t2 + t1;
    if i > 0 {
        let hfsq = 0.5 * f * f;
        if k == 0 {
            f - (hfsq - s * (hfsq + r))
        } else {
            dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
        }
    } else if k == 0 {
        f - s * (f - r)
    } else {
        dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
    }
}

/// The seed of GATK's tool-wide random generator (`Utils.getRandomGenerator`).
pub const GATK_SEED: i64 = 47382911;

/// `java.util.Random`, enough for `nextInt(bound)` and `nextGaussian`.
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

    // Inputs where HotSpot's result differs from Rust's own function, taken
    // from Java 21 on x86-64.
    fn check1(f: fn(f64) -> f64, cases: &[(u64, u64)]) {
        for &(x, y) in cases {
            let got = f(f64::from_bits(x));
            assert_eq!(got.to_bits(), y, "x={:e}", f64::from_bits(x));
        }
    }

    #[test]
    fn log10_matches_hotspot() {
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
    fn ln_matches_hotspot() {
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
    fn exp_matches_hotspot() {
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
    fn pow_matches_hotspot() {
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
}
