//! Bounded genotype FT filtering, independently tested against pinned GATK.
use crate::Failure;
use std::collections::{BTreeSet, HashSet};
pub(crate) struct Filters {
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
    pub fn record(&self, cols: &[&str], missing: bool) -> Result<String, Failure> {
        if cols.len() < 10
            || cols.len() > 137
            || !((cols[3].len() == 1
                && cols[4].len() == 1
                && cols[3]
                    .bytes()
                    .chain(cols[4].bytes())
                    .all(|b| b"ACGT".contains(&b)))
                || crate::vcf::properties::supported_short_indel(cols[3], cols[4]))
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
        let mut fallback_dp = None;
        let mut depth_seen = false;
        for item in cols[7].split(';') {
            if item == "DP" || item == "DP=." {
                return Err("INFO/DP fallback requires an explicit integer".into());
            }
            if let Some(raw) = item.strip_prefix("DP=") {
                if depth_seen {
                    return Err("duplicate INFO/DP is unsupported".into());
                }
                depth_seen = true;
                fallback_dp = number(raw, i32::MAX)?;
            }
        }
        let mut samples = Vec::new();
        let (mut any_ad, mut any_pl) = (false, false);
        let (mut any_dp, mut any_gq, mut any_ft) = (false, false, false);
        for raw in &cols[9..] {
            let values: Vec<_> = raw.split(':').collect();
            if values.len() > keys.len() {
                return Err("too many sample fields".into());
            }
            let get = |key: &str| {
                keys.iter()
                    .position(|k| *k == key)
                    .and_then(|i| values.get(i).copied())
                    .unwrap_or(".")
            };
            let gt = get("GT");
            let alleles: Vec<_> = gt.split(['/', '|']).collect();
            if (gt != "." && alleles.len() != 2)
                || (gt.contains('/') && gt.contains('|'))
                || alleles.iter().any(|a| !matches!(*a, "0" | "1" | "."))
            {
                return Err("genotype filter requires diploid biallelic GT or missing dot".into());
            }
            let called = alleles.iter().any(|a| *a != ".");
            let het =
                alleles.len() == 2 && alleles.iter().all(|a| *a != ".") && alleles[0] != alleles[1];
            let ad = array(get("AD"), 2)?;
            let pl = array(get("PL"), 3)?;
            any_ad |= ad.is_some();
            any_pl |= pl.is_some();
            let dp = number(get("DP"), i32::MAX)?;
            let gq = number(get("GQ"), 99)?;
            let mut ft = BTreeSet::new();
            let old = get("FT");
            if !matches!(old, "." | "PASS") {
                for tag in old.split(';') {
                    if tag.is_empty()
                        || matches!(tag, "." | "PASS")
                        || !tag
                            .bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                    {
                        return Err("unsupported existing FT".into());
                    }
                    ft.insert(tag.to_owned());
                }
            }
            if called {
                for (e, n) in self.expressions.iter().zip(&self.names) {
                    let (field, op, threshold) = parse(e)?;
                    let value = match field {
                        "DP" => dp.or(fallback_dp),
                        "GQ" => Some(gq.unwrap_or(-1)),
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
                        ft.insert(n.clone());
                    }
                }
            }
            any_dp |= dp.is_some();
            any_gq |= gq.is_some();
            any_ft |= !ft.is_empty();
            samples.push((
                gt.to_owned(),
                ad,
                pl,
                dp,
                gq,
                if ft.is_empty() {
                    "PASS".into()
                } else {
                    ft.into_iter().collect::<Vec<_>>().join(";")
                },
            ));
        }
        let mut format = vec!["GT"];
        if any_ad {
            format.push("AD");
        }
        if any_dp {
            format.push("DP");
        }
        if any_ft {
            format.push("FT");
        }
        if any_gq {
            format.push("GQ");
        }
        if any_pl {
            format.push("PL");
        }
        let mut row = cols[..8].iter().map(|x| x.to_string()).collect::<Vec<_>>();
        row.push(format.join(":"));
        for (gt, ad, pl, dp, gq, ft) in samples {
            let mut v = vec![gt];
            if any_ad {
                v.push(ad.unwrap_or(".".into()));
            }
            if any_dp {
                v.push(dp.map_or(".".into(), |n| n.to_string()));
            }
            if any_ft {
                v.push(ft);
            }
            if any_gq {
                v.push(gq.map_or(".".into(), |n| n.to_string()));
            }
            if any_pl {
                v.push(pl.unwrap_or(".".into()));
            }
            while v.len() > 1 && v.last().is_some_and(|s| s == ".") {
                v.pop();
            }
            row.push(v.join(":"));
        }
        Ok(row.join("\t"))
    }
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
