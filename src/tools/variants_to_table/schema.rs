//! What the header declares: the columns to export by default and the INFO types.
use crate::Failure;
use std::{
    collections::HashMap,
    io::{BufRead, BufReader, Cursor, Read},
};

/// Bound and replay the header so automatic selection uses the same validated stream.
pub(super) struct DiscoveredFields {
    pub reader: Box<dyn BufRead>,
    pub sites: Vec<String>,
    pub genotypes: Vec<String>,
}

pub(super) fn discover_fields(mut reader: Box<dyn BufRead>) -> Result<DiscoveredFields, Failure> {
    const MAX_HEADER: usize = 8 * 1024 * 1024;
    let mut prefix = Vec::new();
    let mut fields = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]
        .map(str::to_owned)
        .to_vec();
    let mut types = HashMap::new();
    let mut format_types = HashMap::new();
    let mut genotypes = Vec::new();
    loop {
        let mut line = Vec::new();
        let n = reader
            .by_ref()
            .take((MAX_HEADER - prefix.len() + 1) as u64)
            .read_until(b'\n', &mut line)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        if n == 0 {
            return Err("missing VCF header during automatic discovery".into());
        }
        if prefix.len() + n > MAX_HEADER {
            return Err("automatic VCF header exceeds 8 MiB limit".into());
        }
        let text = std::str::from_utf8(&line)
            .map_err(|_| Failure::malformed("non-UTF8 VCF header"))?
            .trim_end_matches(['\r', '\n']);
        if let Some(id) = info_header(text, &mut types)? {
            fields.push(id);
        }
        if let Some(id) = schema_header(text, "##FORMAT=", &mut format_types)? {
            if id == "GT" {
                genotypes.insert(0, id);
            } else {
                genotypes.push(id);
            }
        }
        let done = text.starts_with("#CHROM\t");
        if done {
            if text.split('\t').count() <= 9 {
                genotypes.clear();
            } else if genotypes.iter().any(|id| id == "GL")
                && !genotypes.iter().any(|id| id == "PL")
            {
                // HTSJDK repairs legacy GL headers by appending a PL definition.
                genotypes.push("PL".into());
            }
        }
        if !done && !text.starts_with("##") {
            return Err("missing or malformed VCF header".into());
        }
        prefix.extend_from_slice(&line);
        if done {
            break;
        }
    }
    Ok(DiscoveredFields {
        reader: Box::new(BufReader::new(Cursor::new(prefix).chain(reader))),
        sites: fields,
        genotypes,
    })
}

pub(super) fn valid_key(key: &str) -> bool {
    !key.is_empty()
        && key
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}

/// Parse only the INFO schema needed to distinguish bare flags from bare non-flags.
/// Numbers and other values remain textual, matching the oracle's lazy decoding.
pub(super) fn info_header(
    line: &str,
    types: &mut HashMap<String, bool>,
) -> Result<Option<String>, Failure> {
    schema_header(line, "##INFO=", types)
}

fn schema_header(
    line: &str,
    prefix: &str,
    types: &mut HashMap<String, bool>,
) -> Result<Option<String>, Failure> {
    let Some(body) = line.strip_prefix(prefix) else {
        return Ok(None);
    };
    let label = if prefix == "##INFO=" {
        "INFO"
    } else {
        "FORMAT"
    };
    let unsupported = || Failure::from(format!("unsupported or malformed {label} header"));
    let body = body
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .ok_or_else(unsupported)?;
    let (mut quoted, mut escaped, mut start) = (false, false, 0);
    let mut attributes = HashMap::new();
    for (i, ch) in body
        .char_indices()
        .chain(std::iter::once((body.len(), ',')))
    {
        if escaped {
            escaped = false;
            continue;
        }
        if quoted && ch == '\\' {
            escaped = true;
            continue;
        }
        if ch == '"' {
            quoted = !quoted;
        }
        if ch == ',' && !quoted {
            let (key, value) = body[start..i].split_once('=').ok_or_else(unsupported)?;
            if attributes.insert(key, value).is_some() {
                return Err(unsupported());
            }
            start = i + 1;
        }
    }
    if quoted || escaped {
        return Err(unsupported());
    }
    let id = *attributes.get("ID").ok_or_else(unsupported)?;
    let kind = *attributes.get("Type").ok_or_else(unsupported)?;
    let number = *attributes.get("Number").ok_or_else(unsupported)?;
    if !valid_key(id)
        || !attributes.contains_key("Description")
        || !matches!(kind, "Flag" | "Integer" | "Float" | "String" | "Character")
        || !(matches!(number, "." | "A" | "R" | "G") || number.parse::<u32>().is_ok())
        || (kind == "Flag" && (number != "0" || label == "FORMAT"))
        || types.len() >= 4096
    {
        return Err(unsupported());
    }
    if types.insert(id.to_owned(), kind == "Flag").is_some() {
        return Err(format!("duplicate {label} header definitions are unsupported").into());
    }
    Ok(Some(id.to_owned()))
}

pub(super) fn info_values<'a>(
    info: &'a str,
    types: &HashMap<String, bool>,
) -> Result<HashMap<&'a str, &'a str>, Failure> {
    if info.bytes().any(|b| b.is_ascii_whitespace()) {
        return Err(Failure::malformed("whitespace in INFO field"));
    }
    let mut values = HashMap::new();
    if info == "." {
        return Ok(values);
    }
    for entry in info.split(';').filter(|s| !s.is_empty()) {
        let (key, value) = match entry.split_once('=') {
            Some((key, "0")) if types.get(key) == Some(&true) => continue,
            Some((key, "")) => (key, "."),
            Some(pair) => pair,
            None => (
                entry,
                if types.get(entry) == Some(&false) {
                    "."
                } else {
                    "true"
                },
            ),
        };
        if !valid_key(key) {
            return Err(Failure::from("unsupported INFO key syntax"));
        }
        values.insert(key, value);
    }
    Ok(values)
}

/// Wildcard results are sorted scalar strings, unlike exact INFO list values.
pub(super) fn wildcard_value(
    values: &HashMap<&str, &str>,
    prefix: &str,
) -> Result<String, Failure> {
    let mut matched = Vec::new();
    for (key, value) in values {
        if key.starts_with(prefix) {
            if matched.len() == 100_000 {
                return Err("INFO wildcard exceeds supported 100000 matching-key limit".into());
            }
            matched.push(if value.contains(',') {
                format!("[{}]", value.replace(',', ", "))
            } else {
                value.to_string()
            });
        }
    }
    matched.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    matched.dedup();
    Ok(if matched.is_empty() {
        "NA".into()
    } else {
        matched.join(",")
    })
}
