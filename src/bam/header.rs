//! The text header of a SAM or BAM file.
use crate::Failure;
use std::{
    collections::{HashMap, HashSet},
    io::BufRead,
};
const LIMIT: u64 = 8 * 1024 * 1024;

/// The distinct sample names of the read groups in file order; `None` for a read group without one.
pub(crate) fn samples(reader: impl BufRead) -> Result<Vec<Option<String>>, Failure> {
    let mut reader = reader.take(LIMIT + 1);
    let mut total = 0;
    let mut line = String::new();
    let mut names = Vec::new();
    let mut seen = HashSet::new();
    let mut header_seen = false;
    loop {
        // Do not decode the alignment body: upstream only opens the header.
        let prefix = reader
            .fill_buf()
            .map_err(|e| Failure::from(e.to_string()))?;
        if prefix.is_empty() {
            break;
        }
        if prefix[0] != b'@' {
            if !header_seen {
                return Err(
                    "requires a SAM text header or standard-BGZF BAM; CRAM/gzip-SAM unsupported"
                        .into(),
                );
            }
            break;
        }
        line.clear();
        total += reader
            .read_line(&mut line)
            .map_err(|e| Failure::from(e.to_string()))? as u64;
        if total > LIMIT {
            return Err("SAM header exceeds 8 MiB limit".into());
        }
        let fields: Vec<_> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        let kind = fields[0];
        if !matches!(kind, "@HD" | "@SQ" | "@RG" | "@PG" | "@CO") {
            return Err("unsupported SAM header record".into());
        }
        header_seen = true;
        if kind == "@CO" {
            continue;
        }
        let mut tags = HashMap::new();
        for field in &fields[1..] {
            let bytes = field.as_bytes();
            if bytes.len() < 3
                || bytes[2] != b':'
                || !bytes[..2].iter().all(u8::is_ascii_alphanumeric)
            {
                return Err("malformed SAM header tag".into());
            }
            // HTSJDK's default lenient parser retains the first duplicate tag.
            tags.entry(&field[..2]).or_insert(&field[3..]);
        }
        if kind == "@RG" {
            if tags.get("ID").is_none_or(|s| s.is_empty()) {
                return Err("RG requires nonempty ID in this slice".into());
            }
            let name = tags
                .get("SM")
                .filter(|s| !s.is_empty())
                .map(|s| s.to_string());
            if seen.insert(name.clone()) {
                names.push(name);
            }
        }
        if kind == "@SQ"
            && (tags.get("SN").is_none_or(|s| s.is_empty())
                || tags
                    .get("LN")
                    .and_then(|s| s.parse::<i32>().ok())
                    .is_none_or(|n| n <= 0))
        {
            return Err("SQ requires SN and positive i32 LN".into());
        }
    }
    Ok(names)
}
