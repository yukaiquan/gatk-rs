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
    let mut alleles = vec![cols[3].to_ascii_uppercase()];
    alleles.extend(cols[4].split(',').filter(|s| *s != ".").map(|a| {
        if a.starts_with('<') {
            String::new()
        } else {
            a.to_ascii_uppercase()
        }
    }));
    for (i, key) in keys.iter().enumerate() {
        let Some(value) = values.get(i) else {
            continue;
        };
        if *key == "GT" {
            let sep = if value.contains('|') { "|" } else { "/" };
            let mut call = Vec::new();
            for index in value.split(['/', '|']) {
                if index == "." {
                    call.push(".".to_owned());
                } else {
                    let n = index
                        .parse::<usize>()
                        .map_err(|_| Failure::malformed("invalid genotype allele index"))?;
                    call.push(
                        alleles
                            .get(n)
                            .ok_or_else(|| {
                                Failure::malformed("genotype allele index out of range")
                            })?
                            .clone(),
                    );
                }
            }
            result.insert(key.to_string(), call.join(sep));
        } else if *key == "FT" && *value != "." {
            if value.is_empty() || *value == "0" {
                return Err(Failure::malformed("invalid VCFv4 genotype filter status"));
            }
            if *value == "PASS" {
                result.remove(*key);
            } else {
                // Java split omits trailing empty tokens; internal empties remain.
                let trimmed = value.trim_end_matches(';');
                if trimmed.is_empty() {
                    result.remove(*key);
                } else {
                    let mut filters: Vec<_> = trimmed.split(';').take(10_001).collect();
                    if filters.len() > 10_000 {
                        return Err("FT exceeds supported 10000 filter-token limit".into());
                    }
                    filters.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
                    result.insert(key.to_string(), filters.join(";"));
                }
            }
        } else if *key == "GL" && *value != "." {
            if !explicit_pl {
                if let Some(pl) = gl_to_pl(value)? {
                    result.insert("PL".into(), pl);
                } else {
                    result.remove("PL");
                }
            }
        } else if matches!(*key, "AD" | "PL") && *value != "." {
            if *key == "PL" {
                explicit_pl = true;
            }
            // HTSJDK treats an invalid integer array as absent, including empty elements.
            // A later invalid occurrence clears the earlier array; a dot is skipped.
            match value
                .split(',')
                .map(str::parse::<i32>)
                .collect::<Result<Vec<_>, _>>()
            {
                Ok(numbers) => {
                    result.insert(
                        key.to_string(),
                        numbers
                            .iter()
                            .map(i32::to_string)
                            .collect::<Vec<_>>()
                            .join(","),
                    );
                }
                Err(_) => {
                    result.remove(*key);
                }
            }
        } else if matches!(*key, "DP" | "GQ") && *value != "." {
            let n = if *key == "DP" {
                value
                    .parse::<i32>()
                    .map_err(|_| Failure::malformed("invalid genotype DP"))?
            } else {
                parse_gq(value)?
            };
            if *key == "GQ" && n == -1 {
                result.remove(*key);
            } else if n != -1 {
                result.insert(key.to_string(), n.to_string());
            }
        } else if *value != "." && *key != "GL" && requested.is_some_and(|keys| keys.contains(key))
        {
            // Extended FORMAT attributes are scalar strings, even Number=A/R/G.
            // Copy only requested fields; a dot skips a duplicate occurrence.
            result.insert(key.to_string(), value.to_string());
        }
    }
    Ok(result)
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
