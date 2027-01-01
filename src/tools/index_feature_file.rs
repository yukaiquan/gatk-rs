//! Independently authored bounded TBI/CSI generation for standard BGZF VCF/gVCF.
use crate::{
    Failure,
    vcf::{
        self,
        scan::{VcfEvent, visit_vcf},
    },
};
use std::{
    collections::{BTreeMap, HashSet},
    fs::{self, File},
    io::{Cursor, Read},
    path::{Path, PathBuf},
};
const LIMIT: usize = 64 * 1024 * 1024;
const MAX_RECORDS: usize = 1_000_000;
const CSI_SOURCE_BYTES: u64 = 16 * 1024 * 1024 * 1024;
const CSI_DECODED_BYTES: u64 = 64 * 1024 * 1024 * 1024;
struct CsiBudget {
    bytes: usize,
    bins: usize,
    chunks: usize,
}
impl CsiBudget {
    fn new() -> Self {
        Self {
            bytes: 56,
            bins: 0,
            chunks: 0,
        }
    }
    fn charge(&mut self, bytes: usize, bins: usize, chunks: usize) -> Result<(), Failure> {
        if bytes > LIMIT - self.bytes
            || bins > 1_000_000 - self.bins
            || chunks > 2_000_000 - self.chunks
        {
            return Err(
                "CSI structure budget exceeded (64 MiB / 1000000 bins / 2000000 chunks)".into(),
            );
        }
        self.bytes += bytes;
        self.bins += bins;
        self.chunks += chunks;
        Ok(())
    }
}
#[derive(Default)]
struct Reference {
    name: String,
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    first_offset: Option<u64>,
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
// CSI v1 geometry, independently implemented from the public format specification.
// Depth 6 covers 2^32; the shared VCF parser still limits coordinates to i32::MAX.
fn csi_bin(start: u32, end: u32) -> u32 {
    for level in (1..=6).rev() {
        let shift = 14 + 3 * (6 - level);
        if start >> shift == (end - 1) >> shift {
            return ((1u32 << (3 * level)) - 1) / 7 + (start >> shift);
        }
    }
    0
}
fn build(source: File, csi: bool) -> Result<Vec<u8>, Failure> {
    let offsets = std::rc::Rc::new(std::cell::Cell::new((0, 0)));
    let reader = vcf::bgzf_lines::Lines::new(source, offsets.clone());
    let reader = if csi {
        reader.with_decoded_limit(CSI_DECODED_BYTES)
    } else {
        reader
    };
    let mut index = Index::new(csi);
    visit_vcf(reader, None, None, |event| match event {
        VcfEvent::Record(cols) => index.add(cols, offsets.get()),
        _ => Ok(()),
    })?;
    if csi { index.csi() } else { index.tbi() }
}

/// The index of the records so far.
struct Index {
    csi: bool,
    references: Vec<Reference>,
    seen: HashSet<String>,
    names_bytes: usize,
    last_position: u32,
    records: usize,
    /// Windows of the linear index over all contigs.
    windows: usize,
    budget: CsiBudget,
}

impl Index {
    fn new(csi: bool) -> Self {
        Self {
            csi,
            references: Vec::new(),
            seen: HashSet::new(),
            names_bytes: 0,
            last_position: 0,
            records: 0,
            windows: 0,
            budget: CsiBudget::new(),
        }
    }

    /// Add a record that lies between two virtual offsets of the file.
    fn add(&mut self, cols: &[&str], (begin, finish): (u64, u64)) -> Result<(), Failure> {
        self.records += 1;
        if !self.csi && self.records > MAX_RECORDS {
            return Err("at most one million records can be indexed".into());
        }
        self.start_contig(cols[0])?;
        let (start, end) = span(cols)?;
        if start + 1 < self.last_position {
            return Err(Failure::from(
                "VCF positions must be nondecreasing within each contig",
            ));
        }
        self.last_position = start + 1;
        if !self.csi && (end > 1 << 29 || start >= 1 << 29) {
            return Err(Failure::from(
                "TBI supports coordinates only through 2^29; use explicit --rust-index-format CSI",
            ));
        }
        if begin >= finish {
            return Err(Failure::from("invalid record virtual offsets"));
        }
        let reference = self.references.last_mut().expect("current reference");
        reference.first_offset.get_or_insert(begin);
        let key = if self.csi {
            csi_bin(start, end)
        } else {
            bin(start, end)
        };
        if self.csi && !reference.bins.contains_key(&key) {
            self.budget.charge(16, 1, 0)?;
        }
        let chunks = reference.bins.entry(key).or_default();
        if let Some(last) = chunks.last_mut().filter(|last| last.1 == begin) {
            last.1 = finish;
        } else {
            if self.csi {
                self.budget.charge(16, 0, 1)?;
            }
            chunks.push((begin, finish));
        }
        if self.csi {
            return Ok(());
        }
        let first = (start >> 14) as usize;
        let last = ((end - 1) >> 14) as usize;
        if reference.linear.len() <= last {
            self.windows += last + 1 - reference.linear.len();
            if self.windows > 2_000_000 {
                return Err(Failure::from("linear-index window budget exceeded"));
            }
            reference.linear.resize(last + 1, 0);
        }
        for value in &mut reference.linear[first..=last] {
            if *value == 0 || begin < *value {
                *value = begin;
            }
        }
        Ok(())
    }

    /// Open a new contig unless the last record had the same one.
    fn start_contig(&mut self, name: &str) -> Result<(), Failure> {
        if name.is_empty() || name.len() > 1024 || !name.bytes().all(|b| b.is_ascii_graphic()) {
            return Err(Failure::from(
                "index contig names require 1..1024 printable ASCII bytes",
            ));
        }
        if self.references.last().is_some_and(|r| r.name == name) {
            return Ok(());
        }
        if !self.seen.insert(name.to_owned()) {
            return Err(Failure::from("contig occurs in multiple disjoint groups"));
        }
        self.names_bytes += name.len() + 1;
        if self.seen.len() > 100_000 || self.names_bytes > 8 * 1024 * 1024 {
            return Err(Failure::from("index reference-name budget exceeded"));
        }
        if self.csi {
            self.budget.charge(4 + name.len() + 1, 0, 0)?;
        }
        self.references.push(Reference {
            name: name.to_owned(),
            ..Reference::default()
        });
        self.last_position = 0;
        Ok(())
    }

    /// The tabix header: columns of a VCF, comment character and contig names.
    fn write_names(&self, bytes: &mut Vec<u8>) {
        for value in [2u32, 1, 2, 0, 35, 0, self.names_bytes as u32] {
            bytes.extend(value.to_le_bytes());
        }
        for r in &self.references {
            bytes.extend(r.name.as_bytes());
            bytes.push(0);
        }
    }

    fn csi(self) -> Result<Vec<u8>, Failure> {
        let mut bytes = b"CSI\x01".to_vec();
        for value in [14u32, 6, 28 + self.names_bytes as u32] {
            bytes.extend(value.to_le_bytes());
        }
        self.write_names(&mut bytes);
        bytes.extend((self.references.len() as u32).to_le_bytes());
        for r in self.references {
            bytes.extend((r.bins.len() as u32).to_le_bytes());
            for (bin, chunks) in r.bins {
                bytes.extend(bin.to_le_bytes());
                // Conservative pruning bound: earliest record in this contig.
                // Never skip an overlapping ancestor-bin record. Chunk selection
                // remains selective; no dense linear array for sparse long contigs.
                bytes.extend(r.first_offset.unwrap_or(0).to_le_bytes());
                write_chunks(&mut bytes, &chunks);
                if bytes.len() > LIMIT {
                    return Err("CSI exceeds 64 MiB limit".into());
                }
            }
        }
        bytes.extend(0u64.to_le_bytes());
        debug_assert_eq!(bytes.len(), self.budget.bytes);
        Ok(bytes)
    }

    fn tbi(self) -> Result<Vec<u8>, Failure> {
        let mut bytes = b"TBI\x01".to_vec();
        bytes.extend((self.references.len() as u32).to_le_bytes());
        self.write_names(&mut bytes);
        for r in self.references {
            bytes.extend((r.bins.len() as u32).to_le_bytes());
            for (bin, chunks) in r.bins {
                bytes.extend(bin.to_le_bytes());
                write_chunks(&mut bytes, &chunks);
            }
            bytes.extend((r.linear.len() as u32).to_le_bytes());
            // A window without records repeats the one before it.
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
        vcf::tabix::validate(Cursor::new(&bytes)).map_err(Failure::from)?;
        Ok(bytes)
    }
}

fn write_chunks(bytes: &mut Vec<u8>, chunks: &[(u64, u64)]) {
    bytes.extend((chunks.len() as u32).to_le_bytes());
    for (begin, end) in chunks {
        bytes.extend(begin.to_le_bytes());
        bytes.extend(end.to_le_bytes());
    }
}

/// First and last base of a record, counted from 0 and without the last one.
fn span(cols: &[&str]) -> Result<(u32, u32), Failure> {
    let position = cols[1].parse::<u32>().expect("validated position");
    let mut end = position
        .checked_add(cols[3].len() as u32 - 1)
        .ok_or_else(|| Failure::from("record end overflow"))?;
    let mut ends = cols[7].split(';').filter_map(|s| s.strip_prefix("END="));
    if let Some(value) = ends.next() {
        end = value
            .parse()
            .map_err(|_| Failure::malformed("invalid END"))?;
    }
    if ends.next().is_some() {
        return Err(Failure::from(
            "duplicate INFO/END cannot be indexed reliably",
        ));
    }
    Ok((position - 1, end))
}

fn validate_target(input: &Path, output: &Path, csi: bool) -> Result<(), Failure> {
    if output
        .extension()
        .is_none_or(|x| x != if csi { "csi" } else { "tbi" })
    {
        return Err(Failure::from(
            "index output suffix must match explicit format (.tbi or .csi)",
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
fn unchanged_source(input: &Path, snapshot: &Path) -> Result<(), Failure> {
    let mut source = File::open(input).map_err(|e| Failure::from(e.to_string()))?;
    let mut saved = File::open(snapshot).map_err(|e| Failure::from(e.to_string()))?;
    let mut left = [0; 65536];
    let mut right = [0; 65536];
    loop {
        let n = source
            .read(&mut left)
            .map_err(|e| Failure::from(e.to_string()))?;
        if n == 0 {
            if saved
                .read(&mut right[..1])
                .map_err(|e| Failure::from(e.to_string()))?
                != 0
            {
                return Err("source changed while building its index".into());
            }
            return Ok(());
        }
        if saved.read_exact(&mut right[..n]).is_err() || left[..n] != right[..n] {
            return Err("source changed while building its index".into());
        }
    }
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    run_impl(args, true)
}
pub fn run_quiet(args: &[String]) -> Result<(), Failure> {
    run_impl(args, false)
}
fn run_impl(args: &[String], report: bool) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let mut format = None;
    let mut i = 0;
    while i < args.len() {
        let key = &args[i];
        i += 1;
        if key == "--rust-index-format" {
            let value = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing index format"))?;
            i += 1;
            let csi = match value.as_str() {
                "CSI" => true,
                "TBI" => false,
                _ => return Err(Failure::cli("index format must be TBI or CSI")),
            };
            if format.replace(csi).is_some() {
                return Err(Failure::cli("duplicate index format"));
            }
            continue;
        }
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
    gatk_rust::calling::files::check_whole(&input)?;
    if format.is_none() && output.is_none() {
        let mut tbi = input.as_os_str().to_os_string();
        tbi.push(".tbi");
        if fs::symlink_metadata(&tbi).is_ok() {
            return Err(exists(Path::new(&tbi)));
        }
        // A file that a TBI cannot hold gets a CSI.
        return write_index(input.clone(), None, false, report)
            .or_else(|e| write_index(input, None, true, report).map_err(|_| e));
    }
    write_index(input, output, format.unwrap_or(false), report)
}

fn exists(index: &Path) -> Failure {
    let index = index.display();
    format!("index destination already exists: {index}. Remove it first if it is out of date")
        .into()
}

fn write_index(
    input: PathBuf,
    output: Option<PathBuf>,
    csi: bool,
    report: bool,
) -> Result<(), Failure> {
    let output = output.unwrap_or_else(|| {
        let mut p = input.as_os_str().to_os_string();
        p.push(if csi { ".csi" } else { ".tbi" });
        PathBuf::from(p)
    });
    validate_target(&input, &output, csi)?;
    if fs::symlink_metadata(&output).is_ok() {
        return Err(exists(&output));
    }
    let snapshot = if csi {
        vcf::bgzf_lines::Snapshot::new_limited(&input, &output, CSI_SOURCE_BYTES)?
    } else {
        vcf::bgzf_lines::Snapshot::new(&input, &output)?
    };
    let index = build(
        File::open(&snapshot.path).map_err(|e| Failure::from(e.to_string()))?,
        csi,
    )?;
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
        crate::bgzf::write(&mut file, &index).map_err(|e| Failure::from(e.to_string()))?;
        file.sync_all().map_err(|e| Failure::from(e.to_string()))?;
        // Recheck the actual compressed bytes, not only size/mtime, before publishing offsets.
        unchanged_source(&input, &snapshot.path)?;
        validate_target(&input, &output, csi)?;
        crate::directory_publish::publish(&temporary, &output)
            .map_err(|e| Failure::from(e.to_string()))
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
    #[cfg(target_os = "linux")]
    #[test]
    fn long_contigs_get_a_csi_that_readers_accept() {
        let dir = std::env::temp_dir().join(format!("gatkrs-auto-index-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let make = |name: &str, position: u32| {
            let path = dir.join(name);
            let text = format!(
                "##fileformat=VCFv4.2\n##contig=<ID=1,length=700000000>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 1\t{position}\t.\tA\tC\t50\t.\t.\n"
            );
            let mut file = File::create(&path).unwrap();
            crate::bgzf::write(&mut file, text.as_bytes()).unwrap();
            path
        };
        let index = |path: &Path| run_quiet(&["-I".into(), path.to_str().unwrap().into()]);
        let there = |path: &Path, suffix: &str| {
            PathBuf::from(format!("{}{suffix}", path.display())).exists()
        };
        let (near, far) = (make("near.vcf.gz", 100), make("far.vcf.gz", 600_000_000));
        assert!(crate::vcf::input::require_index(&far).is_err());
        assert!(index(&near).is_ok() && index(&far).is_ok());
        assert!(there(&near, ".tbi") && !there(&near, ".csi"));
        assert!(there(&far, ".csi") && !there(&far, ".tbi"));
        for path in [&near, &far] {
            assert!(crate::vcf::input::require_index(path).is_ok());
            assert!(index(path).is_err(), "an index is never replaced");
        }
        assert!(!there(&near, ".csi"));
        fs::write(dir.join("far.vcf.gz.csi"), b"broken").unwrap();
        assert!(crate::vcf::input::require_index(&far).is_err());
        fs::remove_dir_all(dir).unwrap();
    }
    #[test]
    fn csi_budget_charges_structure_not_records() {
        let mut b = CsiBudget::new();
        b.charge(LIMIT - 56, 1_000_000, 2_000_000).unwrap();
        assert!(b.charge(0, 0, 0).is_ok());
        assert!(b.charge(1, 0, 0).is_err());
        assert!(b.charge(0, 1, 0).is_err());
        assert!(b.charge(0, 0, 1).is_err());
        assert_eq!(b.bytes, LIMIT);
    }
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
        let snapshot = path.with_extension("snapshot");
        fs::write(&snapshot, b"original").unwrap();
        assert!(unchanged_source(&path, &snapshot).is_ok());
        for bytes in [b"modified".as_slice(), b"orig", b"original plus"] {
            fs::write(&path, bytes).unwrap();
            assert!(unchanged_source(&path, &snapshot).is_err());
        }
        fs::remove_file(path).unwrap();
        fs::remove_file(snapshot).unwrap();
    }
}
