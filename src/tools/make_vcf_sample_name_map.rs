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
    let mut mapping = BTreeMap::new();
    let mut names = BTreeMap::new();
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
        mapping.insert(input, name);
    }
    // Upstream HashMap iteration is unspecified; this subset explicitly sorts paths.
    let mut text = String::new();
    for (path, sample) in mapping {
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
