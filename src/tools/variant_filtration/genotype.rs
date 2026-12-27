//! Bounded genotype FT filtering, independently tested against pinned GATK.
use crate::{Failure, vcf::properties::supported_short_indel};
use std::collections::{BTreeSet, HashSet};
#[derive(Default)]
pub(super) struct Filters {
    pub expressions: Vec<String>,
    pub names: Vec<String>,
    pub invert: bool,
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
            parse(e)?;
        }
        Ok(())
    }
    /// Whether every expression compares DP or GQ.
    pub fn compares_only_numbers(&self) -> bool {
        !self.expressions.is_empty()
            && self
                .expressions
                .iter()
                .all(|e| matches!(e.split_ascii_whitespace().next(), Some("DP" | "GQ")))
    }

    /// The record with the failed filters of each sample in FT. `missing` says whether a
    /// comparison with a missing value fails.
    pub fn record(&self, cols: &[&str], missing: bool) -> Result<String, Failure> {
        let snp = |s: &str| s.len() == 1 && b"ACGT".contains(&s.as_bytes()[0]);
        if !(10..=137).contains(&cols.len())
            || !((snp(cols[3]) && snp(cols[4])) || supported_short_indel(cols[3], cols[4]))
        {
            return Err("genotype filtering requires 1-128 samples, one-ALT SNP or anchored 1-20-base indel".into());
        }
        let keys: Vec<_> = cols[8].split(':').collect();
        let mut seen = HashSet::new();
        if keys.first() != Some(&"GT")
            || keys
                .iter()
                .any(|k| !matches!(*k, "GT" | "AD" | "DP" | "GQ" | "PL" | "FT") || !seen.insert(*k))
        {
            return Err("genotype filter FORMAT supports GT/AD/DP/GQ/PL/FT only".into());
        }
        let site_depth = site_depth(cols[7])?;
        let samples = cols[9..]
            .iter()
            .map(|raw| {
                let mut sample = Sample::parse(&keys, raw)?;
                self.apply(&mut sample, site_depth, missing)?;
                Ok(sample)
            })
            .collect::<Result<Vec<_>, Failure>>()?;
        // A field is written if any sample has it.
        let columns: Vec<(&str, Vec<Option<String>>)> = [
            ("GT", samples.iter().map(|s| Some(s.gt.clone())).collect()),
            ("AD", samples.iter().map(|s| s.ad.clone()).collect()),
            (
                "DP",
                samples
                    .iter()
                    .map(|s| s.dp.map(|n| n.to_string()))
                    .collect(),
            ),
            ("FT", samples.iter().map(Sample::filter_text).collect()),
            (
                "GQ",
                samples
                    .iter()
                    .map(|s| s.gq.map(|n| n.to_string()))
                    .collect(),
            ),
            ("PL", samples.iter().map(|s| s.pl.clone()).collect()),
        ]
        .into_iter()
        .filter(|(_, values): &(_, Vec<Option<String>>)| values.iter().any(Option::is_some))
        .collect();
        let mut row: Vec<String> = cols[..8].iter().map(|x| x.to_string()).collect();
        row.push(
            columns
                .iter()
                .map(|(key, _)| *key)
                .collect::<Vec<_>>()
                .join(":"),
        );
        for i in 0..samples.len() {
            let mut fields: Vec<&str> = columns
                .iter()
                .map(|(key, values)| match &values[i] {
                    Some(value) => value,
                    None if *key == "FT" => "PASS",
                    None => ".",
                })
                .collect();
            while fields.len() > 1 && fields.last() == Some(&".") {
                fields.pop();
            }
            row.push(fields.join(":"));
        }
        Ok(row.join("\t"))
    }

    /// Add the names of the filters that the sample fails. An uncalled sample fails none.
    fn apply(
        &self,
        sample: &mut Sample,
        site_depth: Option<i32>,
        missing: bool,
    ) -> Result<(), Failure> {
        let alleles: Vec<_> = sample.gt.split(['/', '|']).collect();
        if alleles.iter().all(|a| *a == ".") {
            return Ok(());
        }
        let het = alleles.len() == 2 && !alleles.contains(&".") && alleles[0] != alleles[1];
        for (e, n) in self.expressions.iter().zip(&self.names) {
            let (field, op, threshold) = parse(e)?;
            let value = match field {
                "DP" => sample.dp.or(site_depth),
                "GQ" => Some(sample.gq.unwrap_or(-1)),
                _ => Some(i32::from(het)),
            };
            let matched = value.map_or(missing, |v| match op {
                "<" => v < threshold,
                "<=" => v <= threshold,
                ">" => v > threshold,
                ">=" => v >= threshold,
                "==" => v == threshold,
                _ => false,
            });
            if matched != self.invert {
                sample.filters.insert(n.clone());
            }
        }
        Ok(())
    }
}

/// INFO/DP, which stands in for a missing sample depth.
fn site_depth(info: &str) -> Result<Option<i32>, Failure> {
    let mut depths = info
        .split(';')
        .filter(|item| item.split('=').next() == Some("DP"));
    let Some(item) = depths.next() else {
        return Ok(None);
    };
    let depth = match item.strip_prefix("DP=") {
        None | Some(".") => {
            return Err("INFO/DP fallback requires an explicit integer".into());
        }
        Some(raw) => number(raw, i32::MAX)?,
    };
    if depths.next().is_some() {
        return Err("duplicate INFO/DP is unsupported".into());
    }
    Ok(depth)
}

/// A checked diploid genotype. AD and PL are kept as text.
struct Sample {
    gt: String,
    ad: Option<String>,
    dp: Option<i32>,
    gq: Option<i32>,
    pl: Option<String>,
    filters: BTreeSet<String>,
}

impl Sample {
    fn parse(keys: &[&str], raw: &str) -> Result<Self, Failure> {
        let values: Vec<_> = raw.split(':').collect();
        if values.len() > keys.len() {
            return Err("too many sample fields".into());
        }
        let get = |key: &str| {
            let column = keys.iter().position(|k| *k == key);
            column.and_then(|i| values.get(i).copied()).unwrap_or(".")
        };
        let gt = get("GT");
        let alleles: Vec<_> = gt.split(['/', '|']).collect();
        if (gt != "." && alleles.len() != 2)
            || (gt.contains('/') && gt.contains('|'))
            || alleles.iter().any(|a| !matches!(*a, "0" | "1" | "."))
        {
            return Err("genotype filter requires diploid biallelic GT or missing dot".into());
        }
        Ok(Self {
            gt: gt.to_owned(),
            ad: array(get("AD"), 2)?,
            pl: array(get("PL"), 3)?,
            dp: number(get("DP"), i32::MAX)?,
            gq: number(get("GQ"), 99)?,
            filters: existing_filters(get("FT"))?,
        })
    }

    fn filter_text(&self) -> Option<String> {
        let names: Vec<_> = self.filters.iter().map(String::as_str).collect();
        (!names.is_empty()).then(|| names.join(";"))
    }
}

fn existing_filters(ft: &str) -> Result<BTreeSet<String>, Failure> {
    if matches!(ft, "." | "PASS") {
        return Ok(BTreeSet::new());
    }
    let valid = |tag: &str| {
        !matches!(tag, "" | "." | "PASS")
            && tag
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
    };
    if !ft.split(';').all(valid) {
        return Err("unsupported existing FT".into());
    }
    Ok(ft.split(';').map(str::to_owned).collect())
}

fn number(raw: &str, max: i32) -> Result<Option<i32>, Failure> {
    if raw == "." {
        return Ok(None);
    }
    let v = raw
        .parse::<i32>()
        .map_err(|_| Failure::from("invalid genotype integer"))?;
    if v < 0 || v > max {
        return Err("genotype value outside verified range (DP>=0, GQ 0..99)".into());
    }
    Ok(Some(v))
}
fn parse(e: &str) -> Result<(&str, &str, i32), Failure> {
    let t: Vec<_> = e.split_ascii_whitespace().collect();
    if t.len() != 3 || e.len() > 4096 || e.bytes().any(|b| b.is_ascii_control()) {
        return Err("unsupported genotype expression".into());
    }
    if t[0] == "isHet" && t[1] == "==" && t[2] == "1" {
        return Ok((t[0], t[1], 1));
    }
    if !matches!(t[0], "DP" | "GQ")
        || !matches!(t[1], "<" | "<=" | ">" | ">=")
        || !t[2].bytes().all(|b| b.is_ascii_digit())
    {
        return Err("genotype expressions: DP/GQ integer comparison or isHet == 1 only".into());
    }
    let n = t[2]
        .parse::<i32>()
        .map_err(|_| Failure::from("invalid genotype threshold"))?;
    Ok((t[0], t[1], n))
}

fn array(raw: &str, expected: usize) -> Result<Option<String>, Failure> {
    if raw == "." {
        return Ok(None);
    }
    let parts: Vec<_> = raw.split(',').collect();
    if parts.len() != expected {
        return Err("biallelic diploid AD/PL cardinality mismatch".into());
    }
    let values = parts
        .into_iter()
        .map(|p| {
            number(p, i32::MAX)?
                .ok_or_else(|| Failure::from("partially missing AD/PL is unsupported"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some(
        values
            .into_iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(","),
    ))
}
