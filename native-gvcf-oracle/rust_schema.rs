//! Explicit immutable Rust development producer schemas. Never substitutes provenance.
use super::schema::Header;
use std::collections::BTreeSet;
pub fn is_snp(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-isolated-snp-development")
}
pub fn validate<'a>(text: &'a str, contig: &str, length: usize) -> Result<Header<'a>, String> {
    let source: Vec<_> = text
        .lines()
        .filter(|l| l.starts_with("##source="))
        .collect();
    let template=match source.as_slice() {
        ["##source=gatk-rust-isolated-snp-development"]=>include_str!("rust-snp-schema.txt"),
        ["##source=gatk-rust-reference-only-development"]=>include_str!("rust-reference-schema.txt"),
        _=>return Err("exactly one known Rust producer source required; original/unknown/mixed provenance rejected".into()),
    };
    let mut required: BTreeSet<String> = template.lines().map(str::to_owned).collect();
    required.insert(format!("##contig=<ID={contig},length={length}>"));
    let mut raw = Vec::new();
    let mut lines = text.lines();
    for line in lines.by_ref() {
        if raw.is_empty() && line != "##fileformat=VCFv4.2" {
            return Err("fileformat must be first".into());
        }
        if let Some(sample) =
            line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        {
            if sample.is_empty()
                || sample == "."
                || sample.len() > 100
                || !sample
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
                || !required.is_empty()
            {
                return Err("invalid sample or missing Rust declaration".into());
            }
            raw.push(line);
            let records: Vec<_> = lines.collect();
            if records.is_empty() {
                return Err("empty Rust producer".into());
            }
            return Ok(Header {
                sample,
                raw,
                records,
            });
        }
        if raw.len() >= 128 || line.len() > 65536 || !required.remove(line) {
            return Err(format!(
                "unexpected, duplicate or conflicting Rust declaration: {line}"
            ));
        }
        raw.push(line);
    }
    Err("missing Rust sample header".into())
}
