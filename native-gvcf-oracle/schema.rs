#[path = "region_metadata.rs"]
pub(crate) mod region_metadata;
// Exact pinned producer schema, not general VCF header admission.
use std::collections::BTreeSet;
pub struct Header<'a> {
    pub sample: &'a str,
    pub raw: Vec<&'a str>,
    pub records: Vec<&'a str>,
}
fn id(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}
// Split a structured metadata payload only outside quoted strings. Preserve all
// original strings; this parser never interprets or executes command-line text.
fn attributes(s: &str) -> Result<Vec<&str>, String> {
    let (mut quoted, mut escaped, mut begin) = (false, false, 0);
    let mut out = Vec::new();
    for (i, c) in s.char_indices() {
        if c.is_control() {
            return Err("control character in provenance".into());
        }
        if escaped {
            escaped = false;
            continue;
        }
        match c {
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => {
                out.push(&s[begin..i]);
                begin = i + 1;
            }
            _ => (),
        }
    }
    if quoted || escaped {
        return Err("unterminated provenance quote".into());
    }
    out.push(&s[begin..]);
    Ok(out)
}
fn provenance(line: &str) -> Result<(), String> {
    validate_command_provenance(line, "HaplotypeCaller")
}
/// Exact four-attribute pinned provenance envelope; never executed.
pub(crate) fn validate_command_provenance(line: &str, expected_id: &str) -> Result<(), String> {
    let payload = line
        .strip_prefix("##GATKCommandLine=<")
        .and_then(|s| s.strip_suffix('>'))
        .ok_or("invalid provenance envelope")?;
    let parts = attributes(payload)?;
    if parts.len() != 4
        || parts[0] != format!("ID={expected_id}")
        || parts[2] != "Version=\"4.7.0.0\""
    {
        return Err("requires HaplotypeCaller 4.7.0.0 provenance fields".into());
    }
    for (part, prefix) in [(parts[1], "CommandLine=\""), (parts[3], "Date=\"")] {
        let value = part
            .strip_prefix(prefix)
            .and_then(|s| s.strip_suffix('"'))
            .filter(|s| !s.is_empty())
            .ok_or("missing quoted provenance value")?;
        let mut escaped = false;
        for c in value.chars() {
            if escaped {
                if c != '\\' && c != '"' {
                    return Err("unsupported provenance escape".into());
                }
                escaped = false;
            } else if c == '\\' {
                escaped = true;
            } else if c == '"' {
                return Err("unescaped inner provenance quote".into());
            }
        }
        if escaped {
            return Err("trailing provenance escape".into());
        }
    }
    Ok(())
}
pub fn validate<'a>(text: &'a str, contig: &str, length: usize) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false)
}
#[allow(dead_code)]
pub fn validate_region<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, true)
}
fn validate_profile<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
    region: bool,
) -> Result<Header<'a>, String> {
    let mut region_bits = 0;
    let mut required: BTreeSet<String> = include_str!("default-schema.txt")
        .lines()
        .map(str::to_owned)
        .collect();
    required.insert("##fileformat=VCFv4.2".into());
    required.insert("##source=HaplotypeCaller".into());
    required.insert(format!("##contig=<ID={contig},length={length}>"));
    let mut bounds: Vec<u32> = (0..=60).collect();
    bounds.extend([70, 80, 90, 99, 100]);
    for p in bounds.windows(2) {
        required.insert(format!(
            "##GVCFBlock{}-{}=minGQ={}(inclusive),maxGQ={}(exclusive)",
            p[0], p[1], p[0], p[1]
        ));
    }
    let mut raw = Vec::new();
    let mut seen = BTreeSet::new();
    let mut command = false;
    let mut lines = text.lines();
    for line in lines.by_ref() {
        if raw.is_empty() && line != "##fileformat=VCFv4.2" {
            return Err("fileformat must be first and VCFv4.2".into());
        }
        if let Some(sample) =
            line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        {
            if !id(sample) {
                return Err("one simple sample name required".into());
            }
            if !required.is_empty() {
                return Err(format!(
                    "missing producer declaration: {}",
                    required.first().unwrap()
                ));
            }
            if region && region_bits != 7 {
                return Err("complete region metadata required".into());
            }
            if !command {
                return Err("missing HaplotypeCaller provenance".into());
            }
            raw.push(line);
            let records = lines.collect::<Vec<_>>();
            if records.is_empty() {
                return Err("empty producer input".into());
            }
            return Ok(Header {
                sample,
                raw,
                records,
            });
        }
        if line.len() > 65536 || raw.len() >= 128 {
            return Err("header resource limit".into());
        }
        if !seen.insert(line) {
            return Err("duplicate metadata line".into());
        }
        if line.starts_with("##GATKCommandLine=") {
            if command {
                return Err("duplicate producer provenance".into());
            }
            provenance(line)?;
            command = true;
        } else if region && line == "##FILTER=<ID=PASS,Description=\"All filters passed\">" {
            region_bits |= 1;
        } else if region && region_metadata::version(line) {
            if region_bits & 2 != 0 {
                return Err("duplicate region version".into());
            }
            region_bits |= 2;
        } else if region && line.starts_with("##bcftools_viewCommand=") {
            if region_bits & 4 != 0 {
                return Err("duplicate region command".into());
            }
            region_metadata::command(line, contig, length as u64).map_err(|e| e.to_string())?;
            region_bits |= 4;
        } else if !required.remove(line) {
            let key = line.split(",Description=").next().unwrap_or(line);
            return Err(format!(
                "unexpected or conflicting producer declaration: {key}"
            ));
        }
        raw.push(line);
    }
    Err("missing sample header".into())
}
