//! The SSE instructions of [`super::intel_libm`] in plain Rust, for processors that
//! have none. Each gives the bits that an Intel processor gives, so that Java's
//! functions have one result everywhere. Only a NaN can have other bits.
//!
//! A register is two halves of 64 bits, the low one first.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(transparent)]
pub struct __m128i([u64; 2]);
pub type __m128d = __m128i;
pub type __m128 = __m128i;

const fn pair(words: [u32; 2]) -> u64 {
    (words[1] as u64) << 32 | words[0] as u64
}
const fn words(half: u64) -> [u32; 2] {
    [half as u32, (half >> 32) as u32]
}
impl __m128i {
    #[inline(always)]
    fn low(self) -> f64 {
        f64::from_bits(self.0[0])
    }
    #[inline(always)]
    fn with_low(self, x: f64) -> Self {
        Self([x.to_bits(), self.0[1]])
    }
    #[inline(always)]
    fn halves(self, other: Self, f: impl Fn(u64, u64) -> u64) -> Self {
        Self([f(self.0[0], other.0[0]), f(self.0[1], other.0[1])])
    }
    #[inline(always)]
    fn doubles(self, other: Self, f: impl Fn(f64, f64) -> f64) -> Self {
        self.halves(other, |a, b| {
            f(f64::from_bits(a), f64::from_bits(b)).to_bits()
        })
    }
    #[inline(always)]
    fn each_word(self, f: impl Fn(u32) -> u32) -> Self {
        Self(self.0.map(|half| pair(words(half).map(&f))))
    }
    #[inline(always)]
    fn words(self, other: Self, f: impl Fn(u32, u32) -> u32) -> Self {
        self.halves(other, |a, b| {
            let (a, b) = (words(a), words(b));
            pair([f(a[0], b[0]), f(a[1], b[1])])
        })
    }
}

/// `rcpps` of one number: an Intel processor rounds the reciprocal of the middle of
/// one of 2048 steps to 13 bits.
#[inline(always)]
fn reciprocal(x: u32) -> u32 {
    let (sign, exponent, step) = (x & 1 << 31, x >> 23 & 0xff, x >> 12 & 0x7ff);
    match exponent {
        0 => sign | 0x7f80_0000,
        0xff if x << 9 != 0 => x | 1 << 22,
        253.. => sign,
        _ => {
            // 2^13 / (1 + (step + 1/2) / 2^11), rounded; it is never halfway.
            let middle = 2 * step + 4097;
            let r = ((1 << 26) + middle) / (2 * middle);
            // r is in (2^12, 2^13): 1.f times 2^(126 - exponent)
            sign | (253 - exponent) << 23 | (r - (1 << 12)) << 11
        }
    }
}

macro_rules! instructions {
    ($($name:ident($($arg:ident: $t:ty),*) -> $out:ty = $body:expr;)*) => {
        $(#[inline(always)]
        pub fn $name($($arg: $t),*) -> $out { $body })*
    };
}

instructions! {
    _mm_castpd_si128(a: __m128i) -> __m128i = a;
    _mm_castps_si128(a: __m128i) -> __m128i = a;
    _mm_castsi128_pd(a: __m128i) -> __m128i = a;
    _mm_castsi128_ps(a: __m128i) -> __m128i = a;
    _mm_setzero_si128() -> __m128i = __m128i([0; 2]);
    _mm_set_sd(x: f64) -> __m128i = __m128i([x.to_bits(), 0]);
    _mm_move_epi64(a: __m128i) -> __m128i = __m128i([a.0[0], 0]);
    _mm_cvtsd_f64(a: __m128i) -> f64 = a.low();
    _mm_cvtsi128_si32(a: __m128i) -> i32 = a.0[0] as i32;
    _mm_cvtsi128_si64(a: __m128i) -> i64 = a.0[0] as i64;
    _mm_cvtsi32_si128(x: i32) -> __m128i = __m128i([u64::from(x as u32), 0]);
    _mm_cvtsi64_si128(x: i64) -> __m128i = __m128i([x as u64, 0]);
    _mm_cvtsi32_sd(a: __m128i, x: i32) -> __m128i = a.with_low(f64::from(x));
    _mm_add_sd(a: __m128i, b: __m128i) -> __m128i = a.with_low(a.low() + b.low());
    _mm_sub_sd(a: __m128i, b: __m128i) -> __m128i = a.with_low(a.low() - b.low());
    _mm_mul_sd(a: __m128i, b: __m128i) -> __m128i = a.with_low(a.low() * b.low());
    _mm_div_sd(a: __m128i, b: __m128i) -> __m128i = a.with_low(a.low() / b.low());
    _mm_add_pd(a: __m128i, b: __m128i) -> __m128i = a.doubles(b, |a, b| a + b);
    _mm_sub_pd(a: __m128i, b: __m128i) -> __m128i = a.doubles(b, |a, b| a - b);
    _mm_mul_pd(a: __m128i, b: __m128i) -> __m128i = a.doubles(b, |a, b| a * b);
    _mm_and_si128(a: __m128i, b: __m128i) -> __m128i = a.halves(b, |a, b| a & b);
    _mm_or_si128(a: __m128i, b: __m128i) -> __m128i = a.halves(b, |a, b| a | b);
    _mm_xor_si128(a: __m128i, b: __m128i) -> __m128i = a.halves(b, |a, b| a ^ b);
    _mm_add_epi64(a: __m128i, b: __m128i) -> __m128i = a.halves(b, u64::wrapping_add);
    _mm_add_epi32(a: __m128i, b: __m128i) -> __m128i = a.words(b, u32::wrapping_add);
    _mm_sub_epi32(a: __m128i, b: __m128i) -> __m128i = a.words(b, u32::wrapping_sub);
    _mm_unpacklo_pd(a: __m128i, b: __m128i) -> __m128i = __m128i([a.0[0], b.0[0]]);
    _mm_unpackhi_pd(a: __m128i, b: __m128i) -> __m128i = __m128i([a.0[1], b.0[1]]);
    _mm_rcp_ps(a: __m128i) -> __m128i = a.each_word(reciprocal);
    _mm_sll_epi64(a: __m128i, by: __m128i) -> __m128i = {
        let by = by.0[0];
        __m128i(a.0.map(|x| if by < 64 { x << by } else { 0 }))
    };
    _mm_mul_ss(a: __m128i, b: __m128i) -> __m128i = {
        let ([a0, a1], b0) = (words(a.0[0]), b.0[0] as u32);
        let product = f32::from_bits(a0) * f32::from_bits(b0);
        __m128i([pair([product.to_bits(), a1]), a.0[1]])
    };
}

/// # Safety
/// `at` must be good for reading 16 bytes.
#[inline(always)]
pub unsafe fn _mm_loadu_si128(at: *const __m128i) -> __m128i {
    unsafe { at.read_unaligned() }
}
/// # Safety
/// `at` must be good for reading 8 bytes.
#[inline(always)]
pub unsafe fn _mm_loadl_epi64(at: *const __m128i) -> __m128i {
    __m128i([unsafe { at.cast::<u64>().read_unaligned() }, 0])
}

#[inline(always)]
pub fn _mm_slli_epi64<const BY: i32>(a: __m128i) -> __m128i {
    __m128i(a.0.map(|x| x << BY))
}
#[inline(always)]
pub fn _mm_srli_epi64<const BY: i32>(a: __m128i) -> __m128i {
    __m128i(a.0.map(|x| x >> BY))
}
#[inline(always)]
pub fn _mm_srli_epi32<const BY: i32>(a: __m128i) -> __m128i {
    a.each_word(|x| x >> BY)
}
#[inline(always)]
pub fn _mm_srai_epi32<const BY: i32>(a: __m128i) -> __m128i {
    a.each_word(|x| (x as i32 >> BY) as u32)
}
#[inline(always)]
pub fn _mm_extract_epi16<const AT: i32>(a: __m128i) -> i32 {
    i32::from((a.0[AT as usize / 4] >> (16 * (AT % 4))) as u16)
}
#[inline(always)]
pub fn _mm_insert_epi16<const AT: i32>(a: __m128i, x: i32) -> __m128i {
    let (mut a, by) = (a, 16 * (AT % 4));
    let half = &mut a.0[AT as usize / 4];
    *half = *half & !(0xffff << by) | u64::from(x as u16) << by;
    a
}
#[inline(always)]
pub fn _mm_shuffle_epi32<const ORDER: i32>(a: __m128i) -> __m128i {
    let ([a0, a1], [a2, a3]) = (words(a.0[0]), words(a.0[1]));
    let word = |at: i32| [a0, a1, a2, a3][(ORDER >> (2 * at) & 3) as usize];
    __m128i([pair([word(0), word(1)]), pair([word(2), word(3)])])
}

#[cfg(all(test, target_arch = "x86_64"))]
mod tests {
    use super::*;
    use std::arch::x86_64 as real;

    /// Registers of random bits, of numbers of ordinary size and of special ones.
    fn registers() -> impl Iterator<Item = [u64; 2]> {
        let mut state = 88_172_645_463_325_252u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let special = [0, 1 << 63, 1, 0x7ff0 << 48, 0x3ff0 << 48, 0x7f80_0000, 64];
        (0..200_000).map(move |_| {
            [0; 2].map(|_| match next() % 8 {
                0 => special[(next() % 7) as usize],
                1 | 2 => next(),
                _ => (next() % 80 + 983) << 52 | next() >> 12 | (next() & 1) << 63,
            })
        })
    }
    fn to_real(a: [u64; 2]) -> real::__m128i {
        // SAFETY: both are 16 bytes that may hold anything.
        unsafe { std::mem::transmute(a) }
    }
    fn from_real(a: real::__m128i) -> [u64; 2] {
        // SAFETY: as above.
        unsafe { std::mem::transmute(a) }
    }

    /// The instructions named, and the processor's own, on the same registers.
    macro_rules! same {
        ($a:ident, $b:ident: $($name:ident $(::<$n:literal>)? ($($arg:tt),*) $kind:ident;)*) => {
            $({
                let ours = same!(@ours $kind, $name $(::<$n>)? ($($arg),*), $a, $b);
                // SAFETY: every x86-64 processor has SSE2.
                #[allow(unused_unsafe)]
                let real = unsafe { same!(@real $kind, $name $(::<$n>)? ($($arg),*), $a, $b) };
                let nan = |x: u64| f64::from_bits(x).is_nan();
                let doubles = stringify!($kind) == "d";
                let equal = (0..2).all(|i| ours[i] == real[i] || doubles && nan(ours[i]) && nan(real[i]));
                assert!(equal, "{} {:x?} {:x?}: {ours:x?} {real:x?}", stringify!($name), $a, $b);
            })*
        };
        (@ours $kind:ident, $name:ident $(::<$n:literal>)? ($($arg:tt),*), $a:ident, $b:ident) => {
            $name $(::<$n>)? ($(same!(@our $arg, $a, $b)),*).0
        };
        (@our a, $a:ident, $b:ident) => { __m128i($a) };
        (@our b, $a:ident, $b:ident) => { __m128i($b) };
        (@our x, $a:ident, $b:ident) => { $b[0] as i32 };
        (@real i, $($rest:tt)*) => { from_real(same!(@call real_i, $($rest)*)) };
        (@real d, $($rest:tt)*) => {
            from_real(real::_mm_castpd_si128(same!(@call real_d, $($rest)*)))
        };
        (@call $type:ident, $name:ident $(::<$n:literal>)? ($($arg:tt),*), $a:ident, $b:ident) => {
            real::$name $(::<$n>)? ($(same!(@$type $arg, $a, $b)),*)
        };
        (@real_i a, $a:ident, $b:ident) => { to_real($a) };
        (@real_i b, $a:ident, $b:ident) => { to_real($b) };
        (@real_i x, $a:ident, $b:ident) => { $b[0] as i32 };
        (@real_d x, $a:ident, $b:ident) => { $b[0] as i32 };
        (@real_d $arg:tt, $a:ident, $b:ident) => {
            real::_mm_castsi128_pd(same!(@real_i $arg, $a, $b))
        };
    }

    #[test]
    fn instructions_are_the_processors() {
        let mut all = registers();
        while let (Some(a), Some(b)) = (all.next(), all.next()) {
            same!(a, b:
                _mm_add_sd(a, b) d;
                _mm_sub_sd(a, b) d;
                _mm_mul_sd(a, b) d;
                _mm_div_sd(a, b) d;
                _mm_add_pd(a, b) d;
                _mm_sub_pd(a, b) d;
                _mm_mul_pd(a, b) d;
                _mm_unpacklo_pd(a, b) d;
                _mm_unpackhi_pd(a, b) d;
                _mm_cvtsi32_sd(a, x) d;
                _mm_and_si128(a, b) i;
                _mm_or_si128(a, b) i;
                _mm_xor_si128(a, b) i;
                _mm_add_epi64(a, b) i;
                _mm_add_epi32(a, b) i;
                _mm_sub_epi32(a, b) i;
                _mm_move_epi64(a) i;
                _mm_sll_epi64(a, b) i;
                _mm_slli_epi64::<12>(a) i;
                _mm_srli_epi64::<27>(a) i;
                _mm_srli_epi32::<2>(a) i;
                _mm_srai_epi32::<3>(a) i;
                _mm_shuffle_epi32::<0x44>(a) i;
                _mm_shuffle_epi32::<0xe4>(a) i;
                _mm_shuffle_epi32::<0x1b>(a) i;
                _mm_insert_epi16::<3>(a, x) i;
                _mm_insert_epi16::<6>(a, x) i;
            );
            // SAFETY: every x86-64 processor has SSE2.
            let (word, low) = unsafe {
                let a = to_real(a);
                (real::_mm_extract_epi16::<3>(a), real::_mm_cvtsi128_si32(a))
            };
            assert_eq!(_mm_extract_epi16::<3>(__m128i(a)), word);
            assert_eq!(_mm_cvtsi128_si32(__m128i(a)), low);
            // SAFETY: as above.
            let product = unsafe {
                let [a, b] = [a, b].map(|x| real::_mm_castsi128_ps(to_real(x)));
                from_real(real::_mm_castps_si128(real::_mm_mul_ss(a, b)))
            };
            let ours = _mm_mul_ss(__m128i(a), __m128i(b)).0;
            let nan = |x: [u64; 2]| f32::from_bits(x[0] as u32).is_nan();
            assert!(ours == product || nan(ours) && nan(product));
        }
    }
}

#[cfg(test)]
mod reciprocal_tests {
    use super::*;

    /// The results of an Intel processor are stored, not asked of the one at hand: AMD's
    /// differ, for other numbers than 1 too, and a test must not depend on the machine.
    #[test]
    fn reciprocal_is_intels() {
        let all = (0..=u32::MAX).step_by(1021).chain(0x3f80_0000..0x4000_0000);
        let digest = all.fold(0xcbf2_9ce4_8422_2325_u64, |digest, x| {
            (digest ^ u64::from(reciprocal(x))).wrapping_mul(0x100_0000_01b3)
        });
        assert_eq!(digest, 0x6485_3d35_339a_5bdd);
        for (x, expected) in [
            (0x3f80_0000, 0x3f7f_f000),
            (0x3f80_0fff, 0x3f7f_f000),
            (0x3f80_1000, 0x3f7f_d000),
            (0x3fff_ffff, 0x3f00_0800),
            (0x0080_0baf, 0x7e7f_f000),
            (0x8000_0000, 0xff80_0000),
            (0x7f7f_ffff, 0),
        ] {
            assert_eq!(reciprocal(x), expected, "{x:x}");
        }
    }
}
