//! Independently authored emulation of the measured JDK21/HTSJDK5 linked-bin FILTER order.
//! No JVM source copied. Tree bins and resource-excessive fields are explicitly unsupported.
use crate::Failure;
pub(crate) fn display(raw: &str) -> Result<String, Failure> {
    if matches!(raw, "PASS" | ".") {
        return Ok("PASS".into());
    }
    let tags: Vec<_> = raw.split(';').collect();
    if tags.len() > 4096 {
        return Err("FILTER enumeration exceeds 4096 tokens".into());
    }
    // JDK21 collection constructor: ceiling(size / 0.75), minimum 16, rounded to power of two.
    // Count includes duplicate tokens; insertion itself deduplicates.
    let capacity = (tags.len() * 4).div_ceil(3).max(16).next_power_of_two();
    let mut bins: Vec<Vec<&str>> = vec![Vec::new(); capacity];
    for tag in tags {
        if !tag.is_ascii() || tag.is_empty() || matches!(tag, "PASS" | ".") {
            return Err("invalid mixed FILTER token".into());
        }
        let hash = tag
            .encode_utf16()
            .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(u32::from(c)));
        let bucket = ((hash ^ (hash >> 16)) as usize) & (capacity - 1);
        if !bins[bucket].contains(&tag) {
            if bins[bucket].len() == 8 {
                return Err("FILTER collision expansion/tree enumeration is unsupported".into());
            }
            bins[bucket].push(tag);
        }
    }
    Ok(bins.into_iter().flatten().collect::<Vec<_>>().join(","))
}
