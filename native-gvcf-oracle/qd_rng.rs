//! Isolated bounded QD stream; no native caller admission. See QD-RNG.md.
//! Independently implemented from the documented java.util.Random algorithm contract.
#[derive(Clone)]
pub struct QdStream {
    state: u64,
    spare: Option<f64>,
    pub gaussian_draws: u64,
}
impl Default for QdStream {
    fn default() -> Self {
        Self::seeded(47_382_911)
    }
}
impl QdStream {
    pub fn seeded(seed: u64) -> Self {
        Self {
            state: (seed ^ 0x5deece66d) & ((1_u64 << 48) - 1),
            spare: None,
            gaussian_draws: 0,
        }
    }
    fn bits(&mut self, n: u32) -> u64 {
        self.state = self.state.wrapping_mul(0x5deece66d).wrapping_add(11) & ((1_u64 << 48) - 1);
        self.state >> (48 - n)
    }
    fn uniform(&mut self) -> f64 {
        ((self.bits(26) << 27) + self.bits(27)) as f64 / (1_u64 << 53) as f64
    }
    fn gaussian(&mut self) -> f64 {
        self.gaussian_draws += 1;
        if let Some(x) = self.spare.take() {
            return x;
        }
        loop {
            let x = 2.0 * self.uniform() - 1.0;
            let y = 2.0 * self.uniform() - 1.0;
            let radius = x * x + y * y;
            if radius > 0.0 && radius < 1.0 {
                let scale = (-2.0 * radius.ln() / radius).sqrt();
                self.spare = Some(y * scale);
                return x * scale;
            }
        }
    }
    pub fn adjust(&mut self, raw: f64) -> Result<f64, &'static str> {
        if !raw.is_finite() || !(0.0..=1_000_000.0).contains(&raw) {
            return Err("QD input outside component budget");
        }
        Ok(if raw < 35.0 {
            raw
        } else {
            30.0 + 3.0 * self.gaussian()
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ordinary_and_errors_do_not_advance_cached_stream() {
        let mut a = QdStream::default();
        let mut b = a.clone();
        assert_eq!(a.adjust(34.99).unwrap(), 34.99);
        assert!(a.adjust(f64::NAN).is_err());
        assert_eq!(a.adjust(35.0).unwrap(), b.adjust(45.0).unwrap());
        assert!(a.adjust(-1.0).is_err());
        assert_eq!(a.adjust(0.0).unwrap(), 0.0);
        assert_eq!(a.adjust(35.0).unwrap(), b.adjust(45.0).unwrap());
        assert_eq!(a.gaussian_draws, 2);
    }
}
