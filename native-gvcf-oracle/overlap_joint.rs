//! Only canonical strict merge_overlap output; both events must survive independently.
use super::distinct;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub fn joint(merged: &str) -> Result<String> {
    joint_count(merged, 2)
}
pub fn joint_three(merged: &str) -> Result<String> {
    joint_count(merged, 3)
}
fn joint_count(merged: &str, count: usize) -> Result<String> {
    let events: Vec<_> = merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    if events.len() != 2 {
        return Err("one deletion and interior SNP/star required".into());
    }
    let a: Vec<_> = events[0].split('\t').collect();
    let b: Vec<_> = events[1].split('\t').collect();
    if a.len() != 9 + count
        || b.len() != 9 + count
        || a[3].len() != 2
        || !a[3].bytes().all(|v| b"ACGT".contains(&v))
        || a[4] != format!("{},<NON_REF>", &a[3][..1])
        || a[0] != b[0]
        || a[1].parse::<u32>()?.checked_add(1) != Some(b[1].parse()?)
        || b[3] != &a[3][1..]
        || !b[4].ends_with(",*,<NON_REF>")
    {
        return Err("invalid anchored overlap pair".into());
    }
    let input = |event: &str| -> String {
        merged
            .lines()
            .filter(|l| l.starts_with('#'))
            .chain([event])
            .map(|l| format!("{l}\n"))
            .collect()
    };
    let anchor = if count == 3 {
        super::joint::native_indel_anchor_three(&input(events[0]))?
    } else {
        super::joint::native_indel_anchor_joint(&input(events[0]))?
    };
    let interior = if count == 3 {
        distinct::joint_star_three(&input(events[1]))?
    } else {
        distinct::joint_star(&input(events[1]))?
    };
    if anchor.lines().filter(|l| !l.starts_with('#')).count() != 1
        || interior.lines().filter(|l| !l.starts_with('#')).count() != 1
    {
        return Err("both anchored events must be retained".into());
    }
    Ok(anchor
        + &interior
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect::<String>())
}
