//! Explicit immutable Rust development producer schemas. Never substitutes provenance.
use super::schema::Header;
use std::collections::BTreeSet;
pub fn is_snp(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-isolated-snp-development")
        || is_shared(h)
        || is_separated(h)
        || is_paired(h)
        || is_overlapping(h)
        || is_remote_reference(h)
}
pub fn is_deletion(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-single-deletion-development")
}
pub fn validate_deletion_overlap<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, false, 4)
}
pub fn is_remote_reference(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-snp-remote-reference-development-v1")
}
pub fn validate_remote_reference<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, false, 3)
}
pub fn is_overlapping(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-overlapping-paired-snp-development-v1")
}
pub fn validate_overlapping<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, false, 2)
}
pub fn is_paired(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-nonoverlapping-paired-snp-development-v1")
}
pub fn validate_paired<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, false, 1)
}
pub fn is_separated(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-separated-snps-development")
}
pub fn validate_separated<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, true, 0)
}
pub fn is_shared(h: &Header<'_>) -> bool {
    h.raw
        .contains(&"##source=gatk-rust-joint-snps-diagnostic-v1")
}
pub fn validate_shared<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, true, false, 0)
}
pub fn validate<'a>(text: &'a str, contig: &str, length: usize) -> Result<Header<'a>, String> {
    validate_profile(text, contig, length, false, false, 0)
}
fn validate_profile<'a>(
    text: &'a str,
    contig: &str,
    length: usize,
    shared: bool,
    separated: bool,
    paired: u8,
) -> Result<Header<'a>, String> {
    let source: Vec<_> = text
        .lines()
        .filter(|l| l.starts_with("##source="))
        .collect();
    let template=match source.as_slice() {
        ["##source=gatk-rust-isolated-snp-development"]=>include_str!("rust-snp-schema.txt"),
        ["##source=gatk-rust-single-deletion-development"] if paired==4=>include_str!("rust-deletion-schema.txt"),
        ["##source=gatk-rust-reference-only-development"]=>include_str!("rust-reference-schema.txt"),
        ["##source=gatk-rust-joint-snps-diagnostic-v1"] if shared=>include_str!("rust-shared-schema.txt"),
        ["##source=gatk-rust-separated-snps-development"] if separated=>include_str!("rust-separated-schema.txt"),
        ["##source=gatk-rust-nonoverlapping-paired-snp-development-v1"] if paired==1=>include_str!("rust-paired-schema.txt"),
        ["##source=gatk-rust-overlapping-paired-snp-development-v1"] if paired==2=>include_str!("rust-overlapping-schema.txt"),
        ["##source=gatk-rust-snp-remote-reference-development-v1"] if paired==3=>include_str!("rust-remote-reference-schema.txt"),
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
