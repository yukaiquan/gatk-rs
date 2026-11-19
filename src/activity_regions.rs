//! Forced finalization of a bounded, single-contig activity profile.
//! Region geometry only: no read attachment, assembly or streaming readiness.
use crate::activity::ActivityProfile;
#[derive(Clone, Copy)]
pub struct RegionConfig {
    pub active_threshold: f64,
    pub min_size: usize,
    pub max_size: usize,
    pub padding: u32,
}
#[derive(Debug, PartialEq, Eq)]
pub struct Region {
    pub start: u32,
    pub end: u32,
    pub padded_start: u32,
    pub padded_end: u32,
    pub active: bool,
}
/// Discards the smoothing tail beyond input_len, matching forceConversion=true.
/// Threshold is supplied explicitly; use the same threshold as the original profile.
pub fn finalize_profile(
    profile: &ActivityProfile,
    contig_len: u32,
    config: RegionConfig,
) -> Result<Vec<Region>, &'static str> {
    if profile.input_len == 0 || profile.input_len > profile.probabilities.len() {
        return Err("invalid activity input span");
    }
    partition_flushed(
        profile.start,
        contig_len,
        &profile.probabilities[..profile.input_len],
        config,
    )
}
/// Partitions finalized probabilities without changing them. Short threshold runs
/// may be smaller than min_size; min_size constrains only cuts within long active runs.
pub fn partition_flushed(
    start: u32,
    contig_len: u32,
    p: &[f64],
    c: RegionConfig,
) -> Result<Vec<Region>, &'static str> {
    if p.is_empty() || p.len() > 100000 {
        return Err("region profile length must be 1..100000");
    }
    if start == 0
        || contig_len == 0
        || contig_len > i32::MAX as u32
        || u64::from(start) + p.len() as u64 - 1 > u64::from(contig_len)
    {
        return Err("invalid region span");
    }
    if c.min_size == 0 || c.min_size > c.max_size || c.max_size > 100000 {
        return Err("require 1 <= min_size <= max_size <= 100000");
    }
    if !c.active_threshold.is_finite()
        || !(0.0..=1.0).contains(&c.active_threshold)
        || p.iter().any(|x| !x.is_finite() || *x < 0.0)
    {
        return Err("nonnegative finite profile and threshold in 0..1 required");
    }
    // GATK pads using signed integer addition. Refuse its overflow domain rather
    // than manufacturing a region from wrapped coordinates.
    if u64::from(start) + p.len() as u64 - 1 + u64::from(c.padding) > i32::MAX as u64 {
        return Err("padded coordinate overflow");
    }
    let mut result = Vec::new();
    let mut offset = 0;
    let mut work = 0usize;
    while offset < p.len() {
        let active = p[offset] > c.active_threshold;
        let available = (p.len() - offset).min(c.max_size);
        let boundary = (0..available)
            .find(|&i| (p[offset + i] > c.active_threshold) != active)
            .unwrap_or(available);
        work += boundary + usize::from(boundary < available);
        if work > 20_000_000 {
            return Err("region search work budget exceeded");
        }
        let mut length = boundary;
        if active && boundary == c.max_size {
            work += boundary - c.min_size + 1;
            if work > 20_000_000 {
                return Err("region search work budget exceeded");
            }
            let mut best = f64::INFINITY;
            for i in (c.min_size - 1..boundary).rev() {
                let j = offset + i;
                if i > 0 && j + 1 < p.len() && p[j] < p[j - 1] && p[j] <= p[j + 1] && p[j] < best {
                    best = p[j];
                    length = i + 1;
                }
            }
        }
        let begin = start + offset as u32;
        let end = begin + length as u32 - 1;
        result.push(Region {
            start: begin,
            end,
            padded_start: begin.saturating_sub(c.padding).max(1),
            padded_end: (end + c.padding).min(contig_len),
            active,
        });
        offset += length;
    }
    Ok(result)
}
#[cfg(test)]
mod tests {
    use super::*;
    fn config() -> RegionConfig {
        RegionConfig {
            active_threshold: 0.1,
            min_size: 2,
            max_size: 5,
            padding: 3,
        }
    }
    #[test]
    fn rightmost_tie_cut_and_contig_padding() {
        let p = [0.9, 0.4, 0.9, 0.4, 0.9, 0.9, 0.9];
        let r = partition_flushed(1, 7, &p, config()).unwrap();
        assert_eq!((r[0].start, r[0].end), (1, 4));
        assert_eq!((r[0].padded_start, r[0].padded_end), (1, 7));
        assert_eq!(r[1].end, 7);
    }
    #[test]
    fn short_threshold_runs_are_not_merged() {
        let p = [0.1, 0.2, 0.1];
        let r = partition_flushed(10, 20, &p, config()).unwrap();
        assert_eq!(r.len(), 3);
        assert_eq!(
            r.iter().map(|x| x.active).collect::<Vec<_>>(),
            [false, true, false]
        );
        assert!(r.iter().all(|x| x.start == x.end));
    }
    #[test]
    fn invalid_region_geometry_fails() {
        let c = config();
        assert!(partition_flushed(0, 10, &[0.1], c).is_err());
        assert!(partition_flushed(1, 10, &[], c).is_err());
        assert!(partition_flushed(10, 10, &[0.1, 0.1], c).is_err());
        assert!(partition_flushed(1, 10, &[f64::NAN], c).is_err());
        assert!(partition_flushed(1, 10, &[0.1], RegionConfig { min_size: 6, ..c }).is_err());
        assert!(partition_flushed(i32::MAX as u32, i32::MAX as u32, &[0.1], c).is_err());
    }
}
