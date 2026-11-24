//! Independently authored bounded TBI generation for standard BGZF VCF/gVCF.
use crate::{Failure, VcfEvent, visit_vcf};
use std::{
    collections::{BTreeMap, HashSet},
    fs::{self, File},
    io::{Cursor, Read},
    path::{Path, PathBuf},
};
const LIMIT: usize = 64 * 1024 * 1024;
const MAX_RECORDS: usize = 1_000_000;
#[derive(Default)]
struct Reference {
    name: String,
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
}
fn bin(start: u32, end: u32) -> u32 {
    let last = end - 1;
    for (shift, base) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if start >> shift == last >> shift {
            return base + (start >> shift);
        }
    }
    0
}
fn bounded_read(path: &Path) -> Result<Vec<u8>, Failure> {
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(|e| Failure::from(e.to_string()))?
        .take((LIMIT + 1) as u64)
        .read_to_end(&mut bytes)
        .map_err(|e| Failure::from(e.to_string()))?;
    if bytes.len() > LIMIT {
        return Err(Failure::from(
            "compressed source exceeds 64 MiB index-building limit",
        ));
    }
    Ok(bytes)
}
struct Snapshot {
    data: Vec<u8>,
    offsets: Vec<(u64, u64)>,
}
fn snapshot(raw: &[u8]) -> Result<Snapshot, Failure> {
    // The pinned VCF codec cannot reliably index data after an empty member.
    let (mut at, mut empty_seen) = (0usize, false);
    while at < raw.len() {
        if raw.len() - at < 18 {
            return Err(Failure::malformed("truncated BGZF header"));
        }
        let size = usize::from(u16::from_le_bytes([raw[at + 16], raw[at + 17]])) + 1;
        if size < 28 || size > raw.len() - at {
            return Err(Failure::malformed("invalid/truncated BGZF block"));
        }
        let empty = raw[at + size - 4..at + size] == [0, 0, 0, 0];
        if empty_seen && !empty {
            return Err(Failure::from(
                "embedded empty BGZF members are unsupported for VCF indexing",
            ));
        }
        empty_seen |= empty;
        at += size;
    }
    let mut reader = crate::bam::Bgzf::new(Cursor::new(raw));
    let (mut data, mut offsets) = (Vec::new(), Vec::new());
    let (mut line_at, mut line_start, mut last_end) = (0, None, 0);
    let mut buffer = [0u8; 65536];
    while reader
        .prepare_record(u64::MAX)
        .map_err(|e| Failure::malformed(e.to_string()))?
    {
        let begin = reader.virtual_position();
        let n = reader
            .read(&mut buffer)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        let end = reader.virtual_position();
        last_end = end;
        let base = data.len();
        if base + n > LIMIT {
            return Err(Failure::from(
                "decoded VCF exceeds 64 MiB index-building limit",
            ));
        }
        data.extend_from_slice(&buffer[..n]);
        for (i, &byte) in buffer[..n].iter().enumerate() {
            if line_start.is_none() {
                line_start = Some(begin + i as u64);
            }
            if byte == b'\n' {
                let line = &data[line_at..base + i];
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                if !line.is_empty() && line[0] != b'#' {
                    offsets.push((
                        line_start.expect("line start"),
                        if i + 1 == n {
                            end
                        } else {
                            begin + i as u64 + 1
                        },
                    ));
                    if offsets.len() > MAX_RECORDS {
                        return Err(Failure::from("at most one million records can be indexed"));
                    }
                }
                line_at = base + i + 1;
                line_start = None;
            }
        }
    }
    let line = &data[line_at..];
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    if !line.is_empty() && line[0] != b'#' {
        offsets.push((line_start.expect("final line start"), last_end));
        if offsets.len() > MAX_RECORDS {
            return Err(Failure::from("at most one million records can be indexed"));
        }
    }
    Ok(Snapshot { data, offsets })
}
fn build(raw: &[u8]) -> Result<Vec<u8>, Failure> {
    let Snapshot { data, offsets } = snapshot(raw)?;
    let mut positions = offsets.into_iter();
    let mut references: Vec<Reference> = Vec::new();
    let mut seen = HashSet::new();
    let (mut last_position, mut linear_total, mut names_bytes) = (0u32, 0usize, 0usize);
    visit_vcf(Cursor::new(data), None, None, |event| {
        if let VcfEvent::Record(cols) = event {
            let name = cols[0];
            if name.is_empty() || name.len() > 1024 || !name.bytes().all(|b| b.is_ascii_graphic()) {
                return Err(Failure::from(
                    "index contig names require 1..1024 printable ASCII bytes",
                ));
            }
            if references.last().is_none_or(|r| r.name != name) {
                if !seen.insert(name.to_owned()) {
                    return Err(Failure::from("contig occurs in multiple disjoint groups"));
                }
                names_bytes += name.len() + 1;
                if seen.len() > 100_000 || names_bytes > 8 * 1024 * 1024 {
                    return Err(Failure::from("index reference-name budget exceeded"));
                }
                references.push(Reference {
                    name: name.to_owned(),
                    ..Reference::default()
                });
                last_position = 0;
            }
            let pos = cols[1].parse::<u32>().expect("validated position");
            if pos < last_position {
                return Err(Failure::from(
                    "VCF positions must be nondecreasing within each contig",
                ));
            }
            last_position = pos;
            let start = pos - 1;
            let mut end = pos
                .checked_add(cols[3].len() as u32 - 1)
                .ok_or_else(|| Failure::from("record end overflow"))?;
            let mut seen_end = false;
            for item in cols[7].split(';') {
                if let Some(value) = item.strip_prefix("END=") {
                    if seen_end {
                        return Err(Failure::from(
                            "duplicate INFO/END cannot be indexed reliably",
                        ));
                    }
                    seen_end = true;
                    end = value
                        .parse()
                        .map_err(|_| Failure::malformed("invalid END"))?;
                }
            }
            if end > 1 << 29 || start >= 1 << 29 {
                return Err(Failure::from(
                    "TBI supports coordinates only through 2^29; native CSI creation is not implemented",
                ));
            }
            let (begin, finish) = positions
                .next()
                .ok_or_else(|| Failure::from("record/offset count mismatch"))?;
            if begin >= finish {
                return Err(Failure::from("invalid record virtual offsets"));
            }
            let reference = references.last_mut().expect("current reference");
            let chunks = reference.bins.entry(bin(start, end)).or_default();
            if let Some(last) = chunks.last_mut().filter(|last| last.1 == begin) {
                last.1 = finish;
            } else {
                chunks.push((begin, finish));
            }
            let first = (start >> 14) as usize;
            let last = ((end - 1) >> 14) as usize;
            if reference.linear.len() <= last {
                linear_total += last + 1 - reference.linear.len();
                if linear_total > 2_000_000 {
                    return Err(Failure::from("linear-index window budget exceeded"));
                }
                reference.linear.resize(last + 1, 0);
            }
            for value in &mut reference.linear[first..=last] {
                if *value == 0 || begin < *value {
                    *value = begin;
                }
            }
        }
        Ok(())
    })?;
    if positions.next().is_some() {
        return Err(Failure::from("unused record virtual offsets"));
    }
    let mut bytes = b"TBI\x01".to_vec();
    for value in [
        references.len() as u32,
        2,
        1,
        2,
        0,
        35,
        0,
        names_bytes as u32,
    ] {
        bytes.extend(value.to_le_bytes());
    }
    for r in &references {
        bytes.extend(r.name.as_bytes());
        bytes.push(0);
    }
    for r in references {
        bytes.extend((r.bins.len() as u32).to_le_bytes());
        for (bin, chunks) in r.bins {
            bytes.extend(bin.to_le_bytes());
            bytes.extend((chunks.len() as u32).to_le_bytes());
            for (begin, end) in chunks {
                bytes.extend(begin.to_le_bytes());
                bytes.extend(end.to_le_bytes());
            }
        }
        bytes.extend((r.linear.len() as u32).to_le_bytes());
        let mut prior = 0;
        for value in r.linear {
            if value != 0 {
                prior = value;
            }
            bytes.extend(prior.to_le_bytes());
        }
        if bytes.len() > LIMIT {
            return Err(Failure::from("TBI exceeds 64 MiB limit"));
        }
    }
    bytes.extend(0u64.to_le_bytes());
    crate::tabix::validate(Cursor::new(&bytes)).map_err(Failure::from)?;
    Ok(bytes)
}
fn validate_target(input: &Path, output: &Path) -> Result<(), Failure> {
    if output.extension().is_none_or(|x| x != "tbi") {
        return Err(Failure::from(
            "compressed VCF index output must end in .tbi",
        ));
    }
    if input == output
        || (output.exists() && fs::canonicalize(input).ok() == fs::canonicalize(output).ok())
    {
        return Err(Failure::from("index output aliases its source"));
    }
    #[cfg(unix)]
    if let (Ok(a), Ok(b)) = (fs::metadata(input), fs::metadata(output)) {
        use std::os::unix::fs::MetadataExt;
        if a.dev() == b.dev() && a.ino() == b.ino() {
            return Err(Failure::from("index output hard-links its source"));
        }
    }
    Ok(())
}
fn unchanged_source(input: &Path, raw: &[u8]) -> Result<(), Failure> {
    let mut check = File::open(input).map_err(|e| Failure::from(e.to_string()))?;
    let mut offset = 0;
    let mut block = [0u8; 65536];
    loop {
        let n = check
            .read(&mut block)
            .map_err(|e| Failure::from(e.to_string()))?;
        if n == 0 {
            break;
        }
        if offset + n > raw.len() || raw[offset..offset + n] != block[..n] {
            return Err(Failure::from("source changed while building its index"));
        }
        offset += n;
    }
    if offset != raw.len() {
        return Err(Failure::from("source changed while building its index"));
    }
    Ok(())
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    run_impl(args, true)
}
pub fn run_quiet(args: &[String]) -> Result<(), Failure> {
    run_impl(args, false)
}
fn run_impl(args: &[String], report: bool) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let mut i = 0;
    while i < args.len() {
        let key = &args[i];
        i += 1;
        let slot = match key.as_str() {
            "-I" | "--input" => &mut input,
            "-O" | "--output" => &mut output,
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported IndexFeatureFile option: {key}"
                )));
            }
        };
        let value = args
            .get(i)
            .ok_or_else(|| Failure::cli("missing argument"))?;
        i += 1;
        if slot.replace(PathBuf::from(value)).is_some() {
            return Err(Failure::cli("duplicate path"));
        }
    }
    let input = input.ok_or_else(|| Failure::cli("missing -I"))?;
    if !input
        .file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.ends_with(".vcf.gz"))
    {
        return Err(Failure::from(
            "this IndexFeatureFile slice requires local standard-BGZF .vcf.gz/.g.vcf.gz input",
        ));
    }
    let output = output.unwrap_or_else(|| {
        let mut p = input.as_os_str().to_os_string();
        p.push(".tbi");
        PathBuf::from(p)
    });
    validate_target(&input, &output)?;
    let raw = bounded_read(&input)?;
    let index = build(&raw)?;
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let temporary = parent.join(format!(".gatk-rust-index-{}.tmp", std::process::id()));
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temporary)
        .map_err(|e| Failure::from(e.to_string()))?;
    let publish = (|| -> Result<(), Failure> {
        crate::bgzf_output::write(&mut file, &index).map_err(|e| Failure::from(e.to_string()))?;
        file.sync_all().map_err(|e| Failure::from(e.to_string()))?;
        // Recheck the actual compressed bytes, not only size/mtime, before publishing offsets.
        unchanged_source(&input, &raw)?;
        validate_target(&input, &output)?;
        fs::rename(&temporary, &output).map_err(|e| Failure::from(e.to_string()))
    })();
    if publish.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    publish?;
    let display = if output.is_absolute() {
        output
    } else {
        std::env::current_dir()
            .map_err(|e| Failure::from(e.to_string()))?
            .join(output)
    };
    if report {
        println!("Tool returned:\n{}", display.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn same_size_growth_and_truncation_source_changes_are_rejected() {
        let path =
            std::env::temp_dir().join(format!("gatk-rust-index-recheck-{}", std::process::id()));
        let file = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        drop(file);
        fs::write(&path, b"original").unwrap();
        assert!(unchanged_source(&path, b"original").is_ok());
        for bytes in [b"modified".as_slice(), b"orig", b"original plus"] {
            fs::write(&path, bytes).unwrap();
            assert!(unchanged_source(&path, b"original").is_err());
        }
        fs::remove_file(path).unwrap();
    }
}
