//! Explicit additive read filters shared by BAM counting and pileup.
use crate::{Failure, bam::Record};

#[derive(Default)]
pub struct ReadFilters {
    mapping_quality: bool,
    available_quality: bool,
    read_length: bool,
    min_quality: Option<i32>,
    max_quality: Option<i32>,
    min_length: Option<i32>,
    max_length: Option<i32>,
}
impl ReadFilters {
    /// Remove only supported filter arguments; each tool validates the remainder.
    pub fn parse(args: &[String]) -> Result<(Self, Vec<String>), Failure> {
        let mut filters = Self::default();
        let mut remaining = Vec::new();
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            if matches!(key, "-RF" | "--read-filter") {
                i += 1;
                let name = args
                    .get(i)
                    .ok_or_else(|| Failure::cli("missing read filter"))?;
                let flag = match name.as_str() {
                    "MappingQualityReadFilter" => &mut filters.mapping_quality,
                    "MappingQualityAvailableReadFilter" => &mut filters.available_quality,
                    "ReadLengthReadFilter" => &mut filters.read_length,
                    _ => return Err(Failure::cli(format!("unsupported read filter: {name}"))),
                };
                if std::mem::replace(flag, true) {
                    return Err(Failure::cli("duplicate read filter"));
                }
            } else {
                let slot = match key {
                    "--minimum-mapping-quality" => Some(&mut filters.min_quality),
                    "--maximum-mapping-quality" => Some(&mut filters.max_quality),
                    "--min-read-length" => Some(&mut filters.min_length),
                    "--max-read-length" => Some(&mut filters.max_length),
                    _ => None,
                };
                if let Some(slot) = slot {
                    i += 1;
                    let value = args
                        .get(i)
                        .ok_or_else(|| Failure::cli("missing filter bound"))?
                        .parse::<i32>()
                        .map_err(|_| {
                            Failure::cli("filter bound must be a signed 32-bit integer")
                        })?;
                    if slot.replace(value).is_some() {
                        return Err(Failure::cli("duplicate filter bound"));
                    }
                } else {
                    remaining.push(args[i].clone());
                }
            }
            i += 1;
        }
        if !filters.mapping_quality
            && (filters.min_quality.is_some() || filters.max_quality.is_some())
        {
            return Err(Failure::cli(
                "mapping-quality bounds require MappingQualityReadFilter",
            ));
        }
        if !filters.read_length && (filters.min_length.is_some() || filters.max_length.is_some()) {
            return Err(Failure::cli(
                "read-length bounds require ReadLengthReadFilter",
            ));
        }
        if filters.read_length && filters.max_length.is_none() {
            return Err(Failure::cli(
                "ReadLengthReadFilter requires --max-read-length",
            ));
        }
        Ok((filters, remaining))
    }
    pub fn allows(&self, read: &Record) -> bool {
        self.allows_values(read.mapping_quality, read.bases.len())
    }
    fn allows_values(&self, quality: u8, length: usize) -> bool {
        let quality = i32::from(quality);
        (!self.mapping_quality
            || (quality >= self.min_quality.unwrap_or(10)
                && self.max_quality.is_none_or(|max| quality <= max)))
            && (!self.available_quality || quality != 255)
            && (!self.read_length
                || ((length as i64) >= i64::from(self.min_length.unwrap_or(1))
                    && (length as i64)
                        <= i64::from(self.max_length.expect("validated required maximum"))))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn parse(args: &[&str]) -> ReadFilters {
        ReadFilters::parse(&args.iter().map(|s| s.to_string()).collect::<Vec<_>>())
            .unwrap()
            .0
    }
    #[test]
    fn quality_255_is_not_implicitly_missing() {
        let f = parse(&["-RF", "MappingQualityReadFilter"]);
        assert!(!f.allows_values(9, 4));
        assert!(f.allows_values(10, 4));
        assert!(f.allows_values(255, 4));
        let f = parse(&[
            "-RF",
            "MappingQualityReadFilter",
            "-RF",
            "MappingQualityAvailableReadFilter",
        ]);
        assert!(f.allows_values(254, 4));
        assert!(!f.allows_values(255, 4));
    }
    #[test]
    fn ranges_are_inclusive_and_combined_with_and() {
        let f = parse(&[
            "-RF",
            "MappingQualityReadFilter",
            "--minimum-mapping-quality",
            "20",
            "--maximum-mapping-quality",
            "30",
            "-RF",
            "ReadLengthReadFilter",
            "--min-read-length",
            "4",
            "--max-read-length",
            "5",
        ]);
        for q in 0..=255 {
            for len in 0..8 {
                assert_eq!(
                    f.allows_values(q, len),
                    (20..=30).contains(&q) && (4..=5).contains(&len)
                );
            }
        }
    }
    #[test]
    fn inverted_and_negative_bounds_match_integer_predicates() {
        let f = parse(&[
            "-RF",
            "MappingQualityReadFilter",
            "--minimum-mapping-quality",
            "60",
            "--maximum-mapping-quality",
            "10",
        ]);
        assert!((0..=255).all(|q| !f.allows_values(q, 4)));
        let f = parse(&[
            "-RF",
            "ReadLengthReadFilter",
            "--min-read-length",
            "-2147483648",
            "--max-read-length",
            "2147483647",
        ]);
        assert!(f.allows_values(0, 0));
        assert!(f.allows_values(255, 1000000));
    }
    #[test]
    fn inactive_required_and_duplicate_parameters_fail() {
        for args in [
            vec!["--minimum-mapping-quality", "10"],
            vec!["-RF", "ReadLengthReadFilter"],
            vec![
                "-RF",
                "MappingQualityReadFilter",
                "-RF",
                "MappingQualityReadFilter",
            ],
            vec![
                "-RF",
                "MappingQualityReadFilter",
                "--minimum-mapping-quality",
                "2147483648",
            ],
        ] {
            assert!(
                ReadFilters::parse(&args.iter().map(|s| s.to_string()).collect::<Vec<_>>())
                    .is_err()
            );
        }
    }
}
