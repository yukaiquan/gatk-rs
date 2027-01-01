//! Shared genotype decoding for eager VCF validation and table extraction.
use crate::Failure;
use std::collections::{HashMap, HashSet};

pub(crate) fn genotype_values(
    cols: &[&str],
    column: usize,
    requested: Option<&HashSet<&str>>,
) -> Result<HashMap<String, String>, Failure> {
    let keys = cols[8].split(':').collect::<Vec<_>>();
    let values = cols[column].split(':').collect::<Vec<_>>();
    if values.len() > keys.len() {
        return Err(Failure::malformed("too many genotype values"));
    }
    if keys.iter().position(|k| *k == "GT").is_some_and(|i| i != 0) {
        return Err(Failure::malformed("GT must be the first FORMAT field"));
    }
    let mut result = HashMap::new();
    let mut explicit_pl = false;
    // A later occurrence of a key replaces the earlier one, or clears it when it
    // has no value of its own. A dot is skipped.
    for (&key, &value) in keys.iter().zip(&values) {
        let mut key = key;
        let decoded = match key {
            "GT" => Some(called_alleles(value, cols[3], cols[4])?),
            _ if value == "." => continue,
            "FT" => filters(value)?,
            "GL" if explicit_pl => continue,
            "GL" => {
                key = "PL";
                gl_to_pl(value)?
            }
            "AD" => integers(value),
            "PL" => {
                explicit_pl = true;
                integers(value)
            }
            "DP" => match value.parse::<i32>() {
                Ok(-1) => continue,
                Ok(n) => Some(n.to_string()),
                Err(_) => return Err(Failure::malformed("invalid genotype DP")),
            },
            "GQ" => Some(parse_gq(value)?)
                .filter(|n| *n != -1)
                .map(|n| n.to_string()),
            // Extended FORMAT attributes are scalar strings, even Number=A/R/G.
            _ if requested.is_some_and(|keys| keys.contains(key)) => Some(value.to_owned()),
            _ => continue,
        };
        match decoded {
            Some(v) => result.insert(key.to_owned(), v),
            None => result.remove(key),
        };
    }
    Ok(result)
}

/// The usual genotypes of one record: those whose values are shown as they stand in the
/// file. Any other is left to [`genotype_values`].
pub(crate) struct Plain<'a> {
    pub keys: Vec<&'a str>,
    kinds: Vec<Kind>,
    /// As they are shown in a call.
    alleles: Vec<String>,
}

enum Kind {
    Call,
    Filter,
    Number,
    Numbers,
    Text,
}

impl<'a> Plain<'a> {
    pub fn new(cols: &[&'a str]) -> Option<Self> {
        let keys: Vec<&str> = cols.get(8)?.split(':').collect();
        let twice = |i: usize| keys[..i].contains(&keys[i]);
        let late = keys.iter().position(|k| *k == "GT").is_some_and(|i| i != 0);
        if late || keys.contains(&"GL") || (0..keys.len()).any(twice) {
            return None;
        }
        let kind = |key: &&str| match *key {
            "GT" => Kind::Call,
            "FT" => Kind::Filter,
            "DP" | "GQ" => Kind::Number,
            "AD" | "PL" => Kind::Numbers,
            _ => Kind::Text,
        };
        Some(Self {
            kinds: keys.iter().map(kind).collect(),
            keys,
            alleles: shown_alleles(cols[3], cols[4]),
        })
    }

    /// Set the value of each key. False for a genotype that is not so plain.
    pub fn read<'b>(&self, genotype: &'b str, values: &mut Vec<Option<&'b str>>) -> bool {
        values.clear();
        for value in genotype.split(':') {
            let Some(kind) = self.kinds.get(values.len()) else {
                return false;
            };
            let given = value != ".";
            let (plain, shown) = match kind {
                Kind::Call => (self.is_call(value), true),
                _ if !given => (true, false),
                Kind::Filter => (value == "PASS", false),
                Kind::Number => (is_number(value.as_bytes()), true),
                Kind::Numbers => (value.as_bytes().split(|&b| b == b',').all(is_number), true),
                Kind::Text => (true, true),
            };
            if !plain {
                return false;
            }
            values.push(shown.then_some(value));
        }
        values.resize(self.keys.len(), None);
        true
    }

    fn is_call(&self, value: &str) -> bool {
        value.split(['/', '|']).all(|index| {
            let known = || index.parse().is_ok_and(|n: usize| n < self.alleles.len());
            index == "." || (is_number(index.as_bytes()) && known())
        })
    }

    /// Show a GT that [`Self::read`] took.
    pub fn show_call(&self, value: &str, out: &mut String) {
        let between = if value.contains('|') { '|' } else { '/' };
        for (i, index) in value.split(['/', '|']).enumerate() {
            if i > 0 {
                out.push(between);
            }
            match index.parse::<usize>() {
                Ok(n) => out.push_str(&self.alleles[n]),
                Err(_) => out.push('.'),
            }
        }
    }
}

/// Whether it is a small number in its usual form.
fn is_number(text: &[u8]) -> bool {
    let digits = text.iter().all(u8::is_ascii_digit);
    digits && (1..=9).contains(&text.len()) && (text[0] != b'0' || text.len() == 1)
}

/// GT with the alleles in place of their numbers; a symbolic one is empty.
fn called_alleles(value: &str, reference: &str, alts: &str) -> Result<String, Failure> {
    let alleles = shown_alleles(reference, alts);
    let mut call = Vec::new();
    for index in value.split(['/', '|']) {
        if index == "." {
            call.push(".");
            continue;
        }
        let n = index
            .parse::<usize>()
            .map_err(|_| Failure::malformed("invalid genotype allele index"))?;
        let allele = alleles
            .get(n)
            .ok_or_else(|| Failure::malformed("genotype allele index out of range"))?;
        call.push(allele);
    }
    Ok(call.join(if value.contains('|') { "|" } else { "/" }))
}

fn shown_alleles(reference: &str, alts: &str) -> Vec<String> {
    let mut alleles = vec![reference.to_ascii_uppercase()];
    alleles.extend(alts.split(',').filter(|s| *s != ".").map(|a| {
        if a.starts_with('<') {
            String::new()
        } else {
            a.to_ascii_uppercase()
        }
    }));
    alleles
}

/// FT in the order HTSJDK keeps its filters, or `None` when the genotype passes.
fn filters(value: &str) -> Result<Option<String>, Failure> {
    if value.is_empty() || value == "0" {
        return Err(Failure::malformed("invalid VCFv4 genotype filter status"));
    }
    // Java split omits trailing empty tokens; internal empties remain.
    let trimmed = value.trim_end_matches(';');
    if value == "PASS" || trimmed.is_empty() {
        return Ok(None);
    }
    let mut filters: Vec<_> = trimmed.split(';').take(10_001).collect();
    if filters.len() > 10_000 {
        return Err("FT exceeds supported 10000 filter-token limit".into());
    }
    filters.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    Ok(Some(filters.join(";")))
}

/// A list of integers. HTSJDK treats an invalid one as absent, including empty elements.
fn integers(value: &str) -> Option<String> {
    let numbers: Result<Vec<i32>, _> = value.split(',').map(str::parse).collect();
    let text: Vec<String> = numbers.ok()?.iter().map(i32::to_string).collect();
    Some(text.join(","))
}

// Java Math.round(double) returns a saturating long, then HTSJDK narrows to int.
// Splitting the floor/fraction avoids rounding just-below-half upward via x + 0.5.
fn parse_gq(value: &str) -> Result<i32, Failure> {
    Ok(java_round(parse_numeric(value, "GQ")?) as i32)
}

fn parse_numeric(value: &str, field: &str) -> Result<f64, Failure> {
    let trimmed = value.trim_matches(|c: char| c <= '\u{20}');
    let special = match value.to_ascii_lowercase().as_str() {
        "nan" | "+nan" | "-nan" => Some(f64::NAN),
        "inf" | "+inf" | "infinity" | "+infinity" => Some(f64::INFINITY),
        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
        _ => match trimmed {
            "NaN" | "+NaN" | "-NaN" => Some(f64::NAN),
            "Infinity" | "+Infinity" => Some(f64::INFINITY),
            "-Infinity" => Some(f64::NEG_INFINITY),
            _ => None,
        },
    };
    let x = if let Some(x) = special {
        x
    } else {
        if trimmed
            .trim_start_matches(['+', '-'])
            .to_ascii_lowercase()
            .starts_with("0x")
        {
            return Err(format!("hexadecimal {field} is unsupported").into());
        }
        let number = trimmed
            .strip_suffix(['f', 'F', 'd', 'D'])
            .unwrap_or(trimmed);
        if !number
            .bytes()
            .all(|b| b.is_ascii_digit() || b".+-eE".contains(&b))
        {
            return Err(Failure::malformed(format!("invalid genotype {field}")));
        }
        number
            .parse::<f64>()
            .map_err(|_| Failure::malformed(format!("invalid genotype {field}")))?
    };
    Ok(x)
}

fn java_round(x: f64) -> i64 {
    let floor = x.floor();
    let rounded = if x - floor >= 0.5 { floor + 1.0 } else { floor };
    rounded as i64
}

fn gl_to_pl(value: &str) -> Result<Option<String>, Failure> {
    // Match Java split: remove trailing empty elements, but an empty field is invalid.
    let trimmed = value.trim_end_matches(',');
    let parts: Vec<_> = if trimmed.is_empty() && !value.is_empty() {
        Vec::new()
    } else {
        trimmed.split(',').take(100_001).collect()
    };
    if parts.len() > 100_000 {
        return Err("GL exceeds supported 100000 likelihood-value limit".into());
    }
    let missing = parts.iter().filter(|p| **p == ".").count();
    if missing > 0 {
        if missing == parts.len() {
            return Ok(None);
        }
        return Err(Failure::malformed("partial missing GL values"));
    }
    let values = parts
        .iter()
        .map(|p| parse_numeric(p, "GL"))
        .collect::<Result<Vec<_>, _>>()?;
    let maximum = values.iter().fold(f64::NEG_INFINITY, |m, &v| {
        if m.is_nan() || v.is_nan() {
            f64::NAN
        } else {
            m.max(v)
        }
    });
    Ok(Some(
        values
            .iter()
            .map(|v| {
                let score = -10.0 * (v - maximum);
                let capped = if score.is_nan() {
                    f64::NAN
                } else {
                    score.min(i32::MAX as f64)
                };
                (java_round(capped) as i32).to_string()
            })
            .collect::<Vec<_>>()
            .join(","),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What [`Plain`] takes is shown as [`genotype_values`] shows it.
    #[test]
    fn plain_genotypes_are_shown_the_same() {
        let formats = [
            "GT:AD:DP:GQ:PL",
            "GT:FT:XX:DP",
            "AD:DP",
            "DP:GT",
            "GT:GL",
            "GT:DP:DP",
        ];
        let calls = [
            "0/1", "1|2", ".", "./.", "0|1/2", "2", "3/0", "01/1", "+1/1", "", "0/",
        ];
        let others = [
            ".",
            "7",
            "1,2,3",
            "0",
            "-1",
            "007",
            "1,x",
            "1,,2",
            "PASS",
            "q;a",
            "1.6",
            "99",
            "",
            "1234567890123",
        ];
        let requested = HashSet::from(["XX", "GT", "AD", "DP", "GQ", "PL", "FT"]);
        let (mut plain, mut all) = (0, 0);
        for format in formats {
            let n = format.split(':').count();
            for i in 0..calls.len() * others.len() * 3 {
                let call = calls[i % calls.len()];
                let rest = (0..n + 1 - i % 3).map(|k| others[(i / 7 + 5 * k * k) % others.len()]);
                let sample = std::iter::once(call).chain(rest).collect::<Vec<_>>();
                let sample = sample[..sample.len() - 1].join(":");
                let cols = [
                    "c", "1", ".", "a", "Ct,<DEL>", ".", ".", ".", format, &sample,
                ];
                let expected = genotype_values(&cols, 9, Some(&requested));
                all += 1;
                let Some(record) = Plain::new(&cols) else {
                    continue;
                };
                let mut values = Vec::new();
                if !record.read(&sample, &mut values) {
                    continue;
                }
                plain += 1;
                let mut found = HashMap::new();
                for (key, value) in record.keys.iter().zip(values) {
                    let Some(value) = value else { continue };
                    let mut text = value.to_owned();
                    if *key == "GT" {
                        text.clear();
                        record.show_call(value, &mut text);
                    }
                    found.insert(key.to_string(), text);
                }
                assert_eq!(Ok(found), expected, "{format} {sample}");
            }
        }
        assert!(plain > 50 && plain < all, "{plain} of {all}");
    }
}
