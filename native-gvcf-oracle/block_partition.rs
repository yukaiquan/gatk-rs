//! Bounded, complete single-contig interval tracks used by artificial cohort kernels.
//! Coordinates stay one-based inclusive. Reference bytes are never borrowed from another row.
pub fn spans(
    rows: &[Vec<&str>],
    length: usize,
    width: usize,
) -> Result<Vec<(usize, usize)>, &'static str> {
    if !(1..=4096).contains(&length) || width < 8 || rows.is_empty() || rows.len() > 256 {
        return Err("record budget");
    }
    let mut next = 1;
    let mut out = Vec::new();
    for row in rows {
        if row.len() != width {
            return Err("record width");
        }
        let number = |s: &str| -> Result<usize, &'static str> {
            if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
                return Err("coordinate syntax");
            }
            s.parse().map_err(|_| "coordinate overflow")
        };
        let start = number(row[1])?;
        let end = if row[4] == "<NON_REF>" {
            if row[7] == "." {
                start
            } else {
                number(row[7].strip_prefix("END=").ok_or("reference END")?)?
            }
        } else {
            start
        };
        if start != next || end < start || end > length {
            return Err("gap/overlap/order/bounds");
        }
        next = end.checked_add(1).ok_or("coordinate overflow")?;
        out.push((start, end));
    }
    if next != length + 1 {
        return Err("incomplete coverage");
    }
    Ok(out)
}
#[cfg(test)]
mod tests {
    use super::*;
    fn row(pos: &str, end: &str) -> Vec<String> {
        vec!["x", pos, ".", "A", "<NON_REF>", ".", ".", end]
            .into_iter()
            .map(str::to_owned)
            .collect()
    }
    #[test]
    fn rejects_gaps_overlaps_reversals_and_overflow() {
        for (a, b) in [
            ("2", "END=3"),
            ("1", "END=3"),
            ("3", "END=2"),
            ("3", "END=5"),
            ("18446744073709551616", "END=4"),
        ] {
            let rows = [row("1", "END=2"), row(a, b)];
            let views = rows
                .iter()
                .map(|r| r.iter().map(String::as_str).collect())
                .collect::<Vec<_>>();
            assert!(spans(&views, 4, 8).is_err());
        }
        let rows = [row("1", "END=2"), row("3", "."), row("4", ".")];
        let views = rows
            .iter()
            .map(|r| r.iter().map(String::as_str).collect())
            .collect::<Vec<_>>();
        assert_eq!(spans(&views, 4, 8).unwrap(), [(1, 2), (3, 3), (4, 4)]);
    }
}
