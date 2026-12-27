//! Header-only local-file slice of Picard MakeVcfSampleNameMap (bundled with GATK).
use crate::Failure;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, Write},
    path::Path,
};
const MAX_HEADER: u64 = 8 * 1024 * 1024;
const MAX_OUTPUT: usize = 64 * 1024 * 1024;

// The GATK Picard bridge prints a return value and exits 4 for argument errors.
fn argument_error(message: impl Into<String>) -> Failure {
    println!("Tool returned:\n1");
    Failure {
        code: 4,
        message: message.into(),
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let mut inputs = Vec::new();
    let mut output = None;
    let mut i = 0;
    while i < args.len() {
        let (key, value) = if let Some((key, value)) = args[i].split_once('=') {
            (key, value)
        } else {
            let key = args[i].as_str();
            if !matches!(key, "-I" | "--INPUT" | "-O" | "--OUTPUT") {
                return Err(argument_error(format!(
                    "unsupported sample-map argument: {key}"
                )));
            }
            i += 1;
            let value = args
                .get(i)
                .filter(|v| !v.starts_with('-'))
                .ok_or_else(|| argument_error("missing argument value"))?;
            (key, value.as_str())
        };
        if value.is_empty() {
            return Err(argument_error("empty argument value"));
        }
        match key {
            "-I" | "--INPUT" | "INPUT" | "I" => inputs.push(value),
            "-O" | "--OUTPUT" | "OUTPUT" | "O" => {
                if output.replace(value).is_some() {
                    return Err(argument_error("duplicate output argument"));
                }
            }
            _ => {
                return Err(argument_error(format!(
                    "unsupported sample-map argument: {key}"
                )));
            }
        }
        i += 1;
    }
    if inputs.is_empty() {
        return Err(argument_error("at least one INPUT is required"));
    }
    let output = output.ok_or_else(|| argument_error("OUTPUT is required"))?;
    let mut mapping: Vec<(&str, String)> = Vec::new();
    let mut names = BTreeMap::new();
    let count = inputs.len();
    for input in inputs {
        if input.contains("://") || input.contains(['\t', '\r', '\n']) {
            return Err(Failure::malformed(
                "sample-map input must be a local path without TSV control characters",
            ));
        }
        let (reader, compressed) =
            crate::vcf::input::open(Path::new(input)).map_err(|e| Failure::malformed(e.message))?;
        // Header metadata does not require an index; ordinary gzip is also permitted.
        if compressed {
            let index_path = std::path::PathBuf::from(format!("{input}.tbi"));
            if index_path
                .try_exists()
                .map_err(|e| Failure::malformed(e.to_string()))?
            {
                crate::vcf::input::require_compressed_index(Path::new(input))
                    .map_err(|e| Failure::malformed(e.message))?;
            }
        }
        let name = single_sample(crate::vcf::input::decode(reader, compressed))?;
        if let Some(previous) = names.insert(name.clone(), input) {
            eprintln!(
                "WARNING: Duplicate sample: {name}. Sample was found in both {previous} and {input}"
            );
        }
        match mapping.iter_mut().find(|(path, _)| *path == input) {
            Some(entry) => entry.1 = name,
            None => mapping.push((input, name)),
        }
    }
    let mut text = String::new();
    for (path, sample) in hash_order(mapping, count) {
        text.push_str(path);
        text.push('\t');
        text.push_str(&sample);
        text.push('\n');
        if text.len() > MAX_OUTPUT {
            return Err(Failure::malformed("sample map exceeds 64 MiB output limit"));
        }
    }
    File::create(output)
        .and_then(|mut f| f.write_all(text.as_bytes()))
        .map_err(|e| Failure::malformed(format!("cannot write {output}: {e}")))?;
    println!("Tool returned:\n0");
    Ok(())
}

/// The order in which a Java `HashMap` lists these entries, added one after the
/// other to a map made for `inputs` of them: Picard writes the file in that order.
fn hash_order(mut entries: Vec<(&str, String)>, inputs: usize) -> Vec<(&str, String)> {
    let mut slots = inputs.next_power_of_two();
    while entries.len() * 4 > slots * 3 {
        slots *= 2;
    }
    entries.sort_by_key(|(path, _)| {
        let units = path.encode_utf16().map(u32::from);
        let hash = units.fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(c));
        (hash ^ (hash >> 16)) as usize & (slots - 1)
    });
    entries
}

fn single_sample(reader: impl BufRead) -> Result<String, Failure> {
    let mut reader = reader.take(MAX_HEADER + 1);
    let mut bytes = 0;
    let mut line = String::new();
    let mut first = true;
    loop {
        line.clear();
        let size = reader
            .read_line(&mut line)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        bytes += size as u64;
        if bytes > MAX_HEADER {
            return Err(Failure::malformed(
                "VCF header exceeds supported 8 MiB limit",
            ));
        }
        if size == 0 {
            return Err(Failure::malformed("missing VCF column header"));
        }
        let value = line.trim_end_matches(['\r', '\n']);
        if first {
            if !matches!(
                value,
                "##fileformat=VCFv4.0" | "##fileformat=VCFv4.1" | "##fileformat=VCFv4.2"
            ) {
                return Err(Failure::malformed(
                    "supported sample-map input requires VCF 4.0-4.2",
                ));
            }
            first = false;
            continue;
        }
        if value.starts_with("##") {
            continue;
        }
        let columns = value.split('\t').collect::<Vec<_>>();
        if columns.len() < 10
            || columns[..9]
                != [
                    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                ]
        {
            return Err(Failure::malformed(
                "expected a single-sample VCF column header",
            ));
        }
        let samples = columns[9..].iter().copied().collect::<BTreeSet<_>>();
        if samples.len() != 1 || samples.contains("") {
            return Err(Failure::malformed(
                "VCF must contain exactly one distinct nonempty sample",
            ));
        }
        return Ok(samples.first().expect("one sample").to_string());
    }
}

#[cfg(test)]
mod tests {
    use super::hash_order;

    #[test]
    fn entries_come_out_as_from_a_java_hash_map() {
        // Java gives "Aa" and "BB" the same hash, and "b" and "a" their code.
        let entries = ["b", "BB", "a", "Aa"].map(|p| (p, String::new()));
        let paths: Vec<_> = hash_order(entries.to_vec(), 4)
            .iter()
            .map(|e| e.0)
            .collect();
        assert_eq!(paths, ["BB", "Aa", "a", "b"]);
    }
}
