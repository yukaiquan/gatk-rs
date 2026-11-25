//! GATK 4.7.0.0 confidence gates (Apache-2.0 upstream semantics).
//! AFCalculationResult.passesThreshold and GenotypingEngine.passesEmitThreshold.
//! No forced alleles, all-sites emission, NON_REF-only or spanning-deletion policy.
#[derive(Clone, Copy)]
pub struct Confidence(f64);
impl Confidence {
    pub fn new(value: f64) -> Result<Self, &'static str> {
        if !value.is_finite() || value < 0.0 {
            return Err("calling confidence must be finite and nonnegative");
        }
        Ok(Self(value))
    }
    pub fn retains(self, log10_absent: f64) -> bool {
        // Preserve original operation order, strict inequality and log10 epsilon.
        log10_absent + 1e-10 < -self.0 / 10.0
    }
    pub fn emits(self, site_qual: f64, any_plausible_alt: bool) -> bool {
        any_plausible_alt && site_qual >= self.0
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn distinct_allele_and_site_boundaries() {
        let c = Confidence::new(30.0).unwrap();
        assert!(!c.retains(-3.0));
        assert!(!c.retains(-3.00000000005));
        assert!(c.retains(-3.0000000002));
        assert!(c.emits(30.0, true));
        assert!(!c.emits(30.0, false));
        assert!(!c.emits(29.999, true));
        let zero = Confidence::new(0.0).unwrap();
        assert!(!zero.retains(0.0));
        assert!(!zero.retains(-1e-10));
        assert!(zero.retains(-2e-10));
    }
    #[test]
    fn rejects_invalid_configuration() {
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            assert!(Confidence::new(x).is_err());
        }
        assert!(Confidence::new(f64::MAX).is_ok());
    }
}
