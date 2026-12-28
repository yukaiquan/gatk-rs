//! Genotype filters: which samples fail a comparison, written to FT.
use crate::{Failure, vcf::genotypes::Genotypes};
use std::{borrow::Cow, collections::HashSet};

#[derive(Default)]
pub(super) struct Filters {
    pub expressions: Vec<String>,
    pub names: Vec<String>,
    pub invert: bool,
}

/// What a genotype expression looks at.
#[derive(Clone, Copy, PartialEq)]
enum Field {
    Depth,
    Quality,
    Het,
}

struct Comparison<'a> {
    name: &'a str,
    field: Field,
    operator: &'a str,
    threshold: f64,
}

/// The site values that a genotype expression can fall back on.
pub(super) struct Site<'a> {
    pub info: &'a str,
    /// The filters that the site had before.
    pub filters: &'a [&'a str],
}

impl Filters {
    pub fn validate(&self) -> Result<(), Failure> {
        if self.expressions.len() != self.names.len() || self.names.len() > 128 {
            return Err("genotype expressions/names must pair, maximum 128".into());
        }
        let mut names = HashSet::new();
        for (e, n) in self.expressions.iter().zip(&self.names) {
            if n.is_empty()
                || n.len() > 128
                || matches!(n.as_str(), "PASS" | ".")
                || !n
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                || !names.insert(n)
            {
                return Err("invalid/duplicate genotype filter name".into());
            }
            parse(e, n)?;
        }
        Ok(())
    }

    /// Add the names of the filters that each sample fails. `missing` says whether a
    /// comparison with a missing value fails.
    pub fn apply<'a>(
        &'a self,
        genotypes: &mut Genotypes<'a>,
        site: &Site,
        missing: bool,
    ) -> Result<(), Failure> {
        let comparisons = (self.expressions.iter().zip(&self.names))
            .map(|(e, n)| parse(e, n))
            .collect::<Result<Vec<_>, _>>()?;
        let mut site_depth = None;
        let mut failed: Vec<&'a str> = Vec::new();
        for sample in 0..genotypes.samples() {
            // GATK leaves a sample without a call as it is.
            if !genotypes.is_called(sample) {
                continue;
            }
            let before = genotypes.filters(sample).map(str::to_owned);
            failed.clear();
            for comparison in &comparisons {
                let value = match comparison.field {
                    Field::Quality => Some(genotypes.quality(sample).unwrap_or(-1)),
                    Field::Het => Some(i32::from(genotypes.is_het(sample))),
                    Field::Depth => match genotypes.depth(sample) {
                        Some(depth) => Some(depth),
                        // A filter with DP in its name answers for a missing DP.
                        None if before.as_ref().is_some_and(|b| b.contains("DP")) => Some(1),
                        None => match site_depth {
                            Some(depth) => depth,
                            None => *site_depth.insert(depth_of(site)?),
                        },
                    },
                };
                if value.map_or(missing, |v| comparison.matches(v)) != self.invert {
                    failed.push(comparison.name);
                }
            }
            let names = match (before, failed.as_slice()) {
                (Some(before), []) => Some(before.into()),
                (Some(before), _) => {
                    let mut names: Vec<&str> = before.split(';').collect();
                    names.extend(&failed);
                    names.sort_unstable();
                    Some(names.join(";").into())
                }
                (None, []) => None,
                (None, [name]) => Some(Cow::Borrowed(*name)),
                (None, _) => {
                    failed.sort_unstable();
                    Some(failed.join(";").into())
                }
            };
            genotypes.set_filters(sample, names);
        }
        Ok(())
    }
}

impl Comparison<'_> {
    fn matches(&self, value: i32) -> bool {
        let value = f64::from(value);
        match self.operator {
            "<" => value < self.threshold,
            "<=" => value <= self.threshold,
            ">" => value > self.threshold,
            ">=" => value >= self.threshold,
            _ => value == self.threshold,
        }
    }
}

/// INFO/DP, which stands in for a missing sample depth.
fn depth_of(site: &Site) -> Result<Option<i32>, Failure> {
    let mut depths = (site.info.split(';')).filter(|item| item.split('=').next() == Some("DP"));
    let Some(item) = depths.next() else {
        return Ok(site.filters.contains(&"DP").then_some(1));
    };
    if depths.next().is_some() {
        return Err("duplicate INFO/DP is unsupported".into());
    }
    let depth = item.strip_prefix("DP=").and_then(|d| d.parse().ok());
    match depth {
        Some(depth) => Ok(Some(depth)),
        None => Err("INFO/DP stands in for a missing sample DP and must be an integer".into()),
    }
}

/// `DP` or `GQ` compared with a number, or `isHet == 1`.
fn parse<'a>(expression: &'a str, name: &'a str) -> Result<Comparison<'a>, Failure> {
    let unsupported = || {
        Failure::from(
            "genotype expressions: DP or GQ, then <, <=, > or >=, then a number, all with spaces between; or isHet == 1. || and && are not supported; do not split && into several filters, that marks more genotypes",
        )
    };
    let t: Vec<_> = expression.split_ascii_whitespace().collect();
    if t.len() != 3 || expression.len() > 4096 || expression.bytes().any(|b| b.is_ascii_control()) {
        return Err(unsupported());
    }
    let comparison = |field, threshold| Comparison {
        name,
        field,
        operator: t[1],
        threshold,
    };
    if t == ["isHet", "==", "1"] {
        return Ok(comparison(Field::Het, 1.0));
    }
    let field = match t[0] {
        "DP" => Field::Depth,
        "GQ" => Field::Quality,
        _ => return Err(unsupported()),
    };
    // Digits with at most one point between them.
    let (whole, decimals) = t[2].split_once('.').unwrap_or((t[2], "0"));
    let digits = |s: &str| (1..=9).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_digit());
    if !["<", "<=", ">", ">="].contains(&t[1]) || !digits(whole) || !digits(decimals) {
        return Err(unsupported());
    }
    // JEXL reads a leading zero as an octal number.
    if whole.len() > 1 && whole.starts_with('0') {
        return Err(unsupported());
    }
    let threshold = t[2].parse().map_err(|_| unsupported())?;
    Ok(comparison(field, threshold))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_fail_by_name() {
        let cols = [
            "1",
            "5",
            ".",
            "A",
            "C,*",
            ".",
            ".",
            "DP=9",
            "GT:DP:FT:GQ:PGT",
            "0/1:3:b:20:0|1",
            "1/2:.:.:.",
            "./.:0",
            "2/2:12:.:7",
        ];
        let filters = |expressions: &[&str], invert| Filters {
            expressions: expressions.iter().map(|e| e.to_string()).collect(),
            names: ["x", "a"][..expressions.len()]
                .iter()
                .map(|n| n.to_string())
                .collect(),
            invert,
        };
        let text = |filters: &Filters, info: &str| {
            let mut genotypes = Genotypes::read(&cols, &[9, 10, 11, 12], 3).unwrap();
            let site = Site { info, filters: &[] };
            filters.apply(&mut genotypes, &site, false).unwrap();
            let mut out = Vec::new();
            genotypes.write(&mut out, |_| true).unwrap();
            String::from_utf8(out).unwrap()
        };
        let both = filters(&["DP < 10", "GQ <= 7.0"], false);
        both.validate().unwrap();
        assert_eq!(
            text(&both, "DP=9"),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b;x:20:0|1\t1/2:.:a;x\t./.:0:PASS\t2/2:12:a:7"
        );
        assert_eq!(
            text(&filters(&["isHet == 1"], true), "."),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b:20:0|1\t1/2:.:PASS\t./.:0:PASS\t2/2:12:x:7"
        );
        assert_eq!(
            text(&filters(&["DP < 10"], false), "."),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b;x:20:0|1\t1/2:.:PASS\t./.:0:PASS\t2/2:12:PASS:7"
        );
        for bad in [
            "DP<10",
            "DP < 010",
            "DP < -1",
            "DP < 1e3",
            "AD < 3",
            "isHet == 0",
        ] {
            assert!(filters(&[bad], false).validate().is_err(), "{bad}");
        }
    }
}
