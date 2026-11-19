//! Batch Gaussian smoothing for GATK ordinary and HQ-soft-clip activity states.
//! No raw activity inference or streaming readiness; forced regions are a separate module.
#[derive(Clone, Copy)]
pub struct BandPass {
    pub max_radius: usize,
    pub sigma: f64,
    pub adaptive: bool,
    pub active_threshold: f64,
}
impl Default for BandPass {
    fn default() -> Self {
        Self {
            max_radius: 50,
            sigma: 17.0,
            adaptive: true,
            active_threshold: 0.002,
        }
    }
}
#[derive(Debug)]
pub struct ActivityProfile {
    pub start: u32,
    pub input_len: usize,
    pub radius: usize,
    pub kernel: Vec<f64>,
    /// Includes unflushed right-tail states, bounded by the contig end.
    pub probabilities: Vec<f64>,
    /// Strict greater-than comparison, NOT assembly-region intervals.
    pub active: Vec<bool>,
}
fn kernel(radius: usize, sigma: f64) -> Vec<f64> {
    let scale = sigma * (2.0 * std::f64::consts::PI).sqrt();
    let mut result: Vec<_> = (0..=2 * radius)
        .map(|i| {
            let x = i as f64 - radius as f64;
            (-x * x / (2.0 * sigma * sigma)).exp() / scale
        })
        .collect();
    let sum: f64 = result.iter().sum();
    for x in &mut result {
        *x /= sum;
    }
    result
}
/// Smooths one nonempty, contiguous single-contig sequence of ordinary activity
/// probabilities. The first probability is at one-based `start`. No boundary
/// renormalization or output probability clamping is applied.
pub fn smooth_none_states(
    start: u32,
    contig_len: u32,
    probabilities: &[f64],
    config: BandPass,
) -> Result<ActivityProfile, &'static str> {
    smooth_states(start, contig_len, probabilities, config, None)
}
/// Adds pinned GATK HIGH_QUALITY_SOFT_CLIPS handling. None means an ordinary
/// state; Some(n) supplies an finite nonnegative HQ-clip extent (fractional values truncate), not a read-derived estimate.
/// The pinned band-pass implementation repeats kernels at the original locus.
/// Outputs may exceed one and are intentionally not clamped.
pub fn smooth_hq_states(
    start: u32,
    contig_len: u32,
    probabilities: &[f64],
    clips: &[Option<f64>],
    max_propagation: usize,
    config: BandPass,
) -> Result<ActivityProfile, &'static str> {
    if clips.len() != probabilities.len()
        || max_propagation > 1000
        || clips
            .iter()
            .flatten()
            .any(|&n| !n.is_finite() || n < 0.0 || n > f64::from(i32::MAX))
    {
        return Err("invalid HQ metadata or propagation bound");
    }
    smooth_states(
        start,
        contig_len,
        probabilities,
        config,
        Some((clips, max_propagation)),
    )
}
fn smooth_states(
    start: u32,
    contig_len: u32,
    probabilities: &[f64],
    config: BandPass,
    hq: Option<(&[Option<f64>], usize)>,
) -> Result<ActivityProfile, &'static str> {
    if probabilities.is_empty() || probabilities.len() > 100000 {
        return Err("activity input length must be 1..100000");
    }
    if start == 0
        || contig_len == 0
        || contig_len > i32::MAX as u32
        || start > contig_len
        || u64::from(start) + probabilities.len() as u64 - 1 > u64::from(contig_len)
    {
        return Err("invalid contiguous activity span");
    }
    if config.max_radius > 256 || !config.sigma.is_finite() || !(1e-6..=1e6).contains(&config.sigma)
    {
        return Err("radius must be 0..256; sigma finite within 1e-6..1e6");
    }
    if !config.active_threshold.is_finite()
        || !(0.0..=1.0).contains(&config.active_threshold)
        || probabilities
            .iter()
            .any(|p| !p.is_finite() || !(0.0..=1.0).contains(p))
    {
        return Err("finite probabilities/threshold within 0..1 required");
    }
    if probabilities.len() * (2 * config.max_radius + 1) > 20000000 {
        return Err("activity work budget exceeded");
    }
    let full = kernel(config.max_radius, config.sigma);
    let mut radius = config.max_radius;
    if config.adaptive {
        radius = 0;
        while radius < config.max_radius && full[config.max_radius - radius - 1] >= 1e-5 {
            radius += 1;
        }
    }
    let weights = kernel(radius, config.sigma);
    let mut repetitions = vec![1usize; probabilities.len()];
    let mut work = 0usize;
    for (i, count) in repetitions.iter_mut().enumerate() {
        if let Some((clips, maximum)) = hq
            && let Some(extent) = clips[i]
        {
            let distance = (extent as usize).min(maximum + radius);
            let position = u64::from(start) + i as u64;
            *count = 1
                + distance.min((position - 1) as usize)
                + distance.min((u64::from(contig_len) - position) as usize);
        }
        work = work.saturating_add(count.saturating_mul(2 * radius + 1));
        if work > 20_000_000 {
            return Err("HQ propagation work budget exceeded");
        }
    }
    let capacity = (contig_len - start + 1) as usize;
    let length = probabilities
        .iter()
        .rposition(|p| *p > 0.0)
        .map_or(probabilities.len(), |i| {
            probabilities.len().max((i + radius + 1).min(capacity))
        });
    let mut values = vec![0.0; length];
    for (i, &p) in probabilities.iter().enumerate() {
        if p > 0.0 {
            for _ in 0..repetitions[i] {
                for j in i.saturating_sub(radius)..=(i + radius).min(capacity - 1) {
                    values[j] += p * weights[j + radius - i];
                }
            }
        }
    }
    let active = values
        .iter()
        .map(|&p| p > config.active_threshold)
        .collect();
    Ok(ActivityProfile {
        start,
        input_len: probabilities.len(),
        radius,
        kernel: weights,
        probabilities: values,
        active,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hq_repeats_original_locus_without_clamping() {
        assert!(
            smooth_hq_states(
                1,
                10000,
                &[0.5; 500],
                &[Some(1000.0); 500],
                1000,
                BandPass::default()
            )
            .is_err()
        );
        let c = BandPass {
            max_radius: 0,
            ..BandPass::default()
        };
        assert_eq!(
            smooth_hq_states(5, 20, &[0.5], &[Some(2.9)], 2, c)
                .unwrap()
                .probabilities,
            [2.5]
        );
        assert_eq!(
            smooth_hq_states(1, 20, &[0.5], &[Some(2.9)], 2, c)
                .unwrap()
                .probabilities,
            [1.5]
        );
        assert_eq!(
            smooth_hq_states(5, 20, &[0.0], &[Some(2.9)], 2, c)
                .unwrap()
                .probabilities,
            [0.0]
        );
        assert!(smooth_hq_states(5, 20, &[0.5], &[], 2, c).is_err());
        assert!(smooth_hq_states(5, 20, &[0.5], &[Some(2.9)], 1001, c).is_err());
    }
    #[test]
    fn identity_strict_threshold_and_no_zero_tail() {
        let p = [0.0, 0.002, 1.0, 0.0];
        let r = smooth_none_states(
            5,
            20,
            &p,
            BandPass {
                max_radius: 0,
                ..BandPass::default()
            },
        )
        .unwrap();
        assert_eq!(r.probabilities, p);
        assert_eq!(r.active, [false, false, true, false]);
        assert_eq!(
            smooth_none_states(1, 100, &[0.0; 4], BandPass::default())
                .unwrap()
                .probabilities
                .len(),
            4
        );
    }
    #[test]
    fn edge_mass_is_lost_not_renormalized() {
        let c = BandPass {
            max_radius: 2,
            sigma: 1.0,
            adaptive: false,
            ..BandPass::default()
        };
        let a = smooth_none_states(1, 100, &[1.0], c).unwrap();
        assert_eq!(a.probabilities, a.kernel[2..]);
        assert!(a.probabilities.iter().sum::<f64>() < 1.0);
        let b = smooth_none_states(100, 100, &[1.0], c).unwrap();
        assert_eq!(b.probabilities, [b.kernel[2]]);
    }
    #[test]
    fn invalid_and_unbounded_profiles_rejected() {
        for p in [f64::NAN, f64::INFINITY, -0.01, 1.01] {
            assert!(smooth_none_states(1, 10, &[p], BandPass::default()).is_err());
        }
        for sigma in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e-7, 1e7] {
            assert!(
                smooth_none_states(
                    1,
                    10,
                    &[0.1],
                    BandPass {
                        sigma,
                        ..BandPass::default()
                    }
                )
                .is_err()
            );
        }
        assert!(smooth_none_states(0, 10, &[0.1], BandPass::default()).is_err());
        assert!(smooth_none_states(10, 10, &[0.1, 0.2], BandPass::default()).is_err());
        assert!(smooth_none_states(1, 10, &[], BandPass::default()).is_err());
        assert!(smooth_none_states(1, 100001, &vec![0.0; 100001], BandPass::default()).is_err());
        assert!(
            smooth_none_states(
                1,
                100000,
                &vec![0.0; 100000],
                BandPass {
                    max_radius: 256,
                    ..BandPass::default()
                }
            )
            .is_err()
        );
    }
}
