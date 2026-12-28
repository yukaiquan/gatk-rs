//! Plain FASTA/FAI random access with an up-front streaming layout audit.
pub mod fai_access;
use crate::Failure;
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{BufRead, BufReader, Read},
    path::{Path, PathBuf},
};
const META_LIMIT: u64 = 8 * 1024 * 1024;
const LINE_LIMIT: u64 = 1024 * 1024;
#[derive(Debug)]
pub struct Entry {
    pub name: String,
    pub length: u64,
    offset: u64,
    bases: u64,
    bytes: u64,
}
pub struct Reference {
    file: File,
    pub entries: Vec<Entry>,
}
pub fn dict_path(path: &Path) -> Result<PathBuf, Failure> {
    if !matches!(
        path.extension().and_then(|x| x.to_str()),
        Some("fa" | "fasta" | "fna")
    ) {
        return Err("only plain .fa/.fasta/.fna references and outputs are supported".into());
    }
    Ok(path.with_extension("dict"))
}
pub fn fai_path(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(".fai");
    PathBuf::from(name)
}
fn metadata(path: &Path) -> Result<String, Failure> {
    let mut text = String::new();
    File::open(path)
        .map_err(|e| format!("{}: {e}", path.display()))?
        .take(META_LIMIT + 1)
        .read_to_string(&mut text)
        .map_err(|e| e.to_string())?;
    if text.len() as u64 > META_LIMIT {
        return Err("reference metadata exceeds 8 MiB".into());
    }
    Ok(text)
}
fn number(s: &str) -> Result<u64, Failure> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("invalid unsigned FAI value".into());
    }
    s.parse().map_err(|_| "FAI integer overflow".into())
}

/// The sequences that the `.fai` and `.dict` of a FASTA agree on, and their checksums.
fn indexed(path: &Path) -> Result<(Vec<Entry>, Vec<Option<String>>), Failure> {
    let dict = metadata(&dict_path(path)?)?;
    let entries = parse_index(&metadata(&fai_path(path))?)?;
    let checksums = parse_dictionary(&dict, &entries)?;
    Ok((entries, checksums))
}

/// The sequences of a reference, for tools that need their lengths and no bases. The FASTA
/// itself is not read. Fails if a contig of the VCF header is not among them.
pub fn contigs_for(path: &Path, header: &HashMap<String, i32>) -> Result<Vec<Entry>, Failure> {
    File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let (entries, _) = indexed(path)?;
    let lengths: HashMap<&str, u64> =
        (entries.iter().map(|e| (e.name.as_str(), e.length))).collect();
    let same =
        |(name, length): (&String, &i32)| lengths.get(name.as_str()) == Some(&(*length as u64));
    if header.is_empty() || !header.iter().all(same) {
        return Err("VCF/reference dictionaries disagree or missing VCF dictionary".into());
    }
    Ok(entries)
}

impl Reference {
    /// Open a FASTA and check all of it against its `.fai` and `.dict`.
    pub fn open(path: &Path) -> Result<Self, Failure> {
        let (entries, expected_md5) = indexed(path)?;
        let file = File::open(path).map_err(|e| e.to_string())?;
        let mut reader = BufReader::new(file);
        audit(&mut reader, &entries, &expected_md5)?;
        Ok(Self {
            file: reader.into_inner(),
            entries,
        })
    }
    /// The bases `start..=end`, counted from 1, in upper case and with N for ambiguity codes.
    pub fn fetch(&mut self, index: usize, start: u64, end: u64) -> Result<Vec<u8>, Failure> {
        let e = self.entries.get(index).ok_or("unknown reference")?;
        if start == 0 || end < start || end > e.length || end - start >= 64 * 1024 * 1024 {
            return Err("invalid or oversized reference query".into());
        }
        let layout = fai_access::Layout::new(e.length, e.offset, e.bases, e.bytes)
            .map_err(|e| e.to_string())?;
        let mut output = layout
            .read_window(&mut self.file, start, end, fai_access::MAX_WINDOW)
            .map_err(|e| e.to_string())?;
        for b in &mut output {
            b.make_ascii_uppercase();
            if !b"ACGTNRYSWKMBDHV".contains(b) {
                return Err("reference changed or invalid indexed base".into());
            }
            if !b"ACGTN".contains(b) {
                *b = b'N';
            }
        }
        Ok(output)
    }
}

fn parse_index(text: &str) -> Result<Vec<Entry>, Failure> {
    let mut entries = Vec::new();
    let mut names = HashSet::new();
    for line in text.lines() {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 5
            || f[0].is_empty()
            || !f[0].is_ascii()
            || f[0].bytes().any(|b| b.is_ascii_whitespace())
            || !names.insert(f[0].to_owned())
        {
            return Err("invalid or duplicate FAI entry".into());
        }
        let e = Entry {
            name: f[0].to_owned(),
            length: number(f[1])?,
            offset: number(f[2])?,
            bases: number(f[3])?,
            bytes: number(f[4])?,
        };
        if e.length == 0
            || e.length > i32::MAX as u64
            || e.bases == 0
            || e.bases > LINE_LIMIT
            || e.bytes < e.bases
            || e.bytes - e.bases > 2
        {
            return Err("unsupported FAI lengths or line geometry".into());
        }
        entries.push(e);
        if entries.len() > 100_000 {
            return Err("too many reference sequences".into());
        }
    }
    if entries.is_empty() {
        return Err("reference index is empty".into());
    }
    Ok(entries)
}

/// Check the dictionary against the index and return the MD5 of each sequence, if given.
fn parse_dictionary(text: &str, entries: &[Entry]) -> Result<Vec<Option<String>>, Failure> {
    let mut md5 = Vec::new();
    for line in text.lines() {
        let mut f = line.split('\t');
        let kind = f.next().unwrap_or("");
        if kind != "@SQ" {
            if !matches!(kind, "@HD" | "@CO" | "@PG") {
                return Err("unsupported reference dictionary record".into());
            }
            continue;
        }
        let (mut sn, mut ln, mut m5) = (None, None, None);
        let mut tags = HashSet::new();
        for item in f {
            let (key, value) = item.split_once(':').ok_or("invalid dictionary tag")?;
            if !tags.insert(key) {
                return Err("duplicate dictionary tag".into());
            }
            match key {
                "SN" => sn = Some(value),
                "LN" => ln = Some(number(value)?),
                "M5" => m5 = Some(value.to_owned()),
                _ => {}
            }
        }
        let e = entries
            .get(md5.len())
            .ok_or("dictionary has extra references")?;
        if sn != Some(e.name.as_str()) || ln != Some(e.length) {
            return Err("dictionary and FAI disagree".into());
        }
        md5.push(m5);
    }
    if md5.len() != entries.len() {
        return Err("dictionary lacks indexed references".into());
    }
    Ok(md5)
}

/// Read the whole FASTA and compare its layout and bases with the index and dictionary.
fn audit(
    reader: &mut impl BufRead,
    entries: &[Entry],
    expected_md5: &[Option<String>],
) -> Result<(), Failure> {
    let mut offset = 0u64;
    let mut used = 0usize;
    let mut current: Option<Sequence> = None;
    let mut line = Vec::new();
    loop {
        line.clear();
        let n = reader
            .take(LINE_LIMIT + 1)
            .read_until(b'\n', &mut line)
            .map_err(|e| e.to_string())?;
        if n == 0 {
            break;
        }
        if n as u64 > LINE_LIMIT {
            return Err("FASTA line exceeds 1 MiB".into());
        }
        let start = offset;
        offset = offset
            .checked_add(n as u64)
            .ok_or("reference offset overflow")?;
        let newline = if line.ends_with(b"\r\n") {
            2
        } else {
            usize::from(line.ends_with(b"\n"))
        };
        line.truncate(line.len() - newline);
        if line.starts_with(b">") {
            if let Some(sequence) = current.take() {
                sequence.finish()?;
            }
            let entry = entries
                .get(used)
                .ok_or("FASTA contains unindexed reference")?;
            let mut words = line[1..].split(|b| b.is_ascii_whitespace());
            if words.next() != Some(entry.name.as_bytes()) {
                return Err("FASTA name/order differs from FAI".into());
            }
            current = Some(Sequence {
                entry,
                expected_md5: expected_md5[used].as_deref(),
                length: 0,
                previous: None,
                digest: md5::Context::new(),
            });
            used += 1;
        } else {
            current
                .as_mut()
                .ok_or("FASTA must begin with a sequence header")?
                .add(&mut line, newline as u64, start)?;
        }
    }
    if let Some(sequence) = current {
        sequence.finish()?;
    }
    if used != entries.len() {
        return Err("FASTA lacks indexed references".into());
    }
    Ok(())
}

/// The sequence that `audit` is reading.
struct Sequence<'a> {
    entry: &'a Entry,
    expected_md5: Option<&'a str>,
    length: u64,
    /// Bases and bytes of the line before.
    previous: Option<(u64, u64)>,
    digest: md5::Context,
}

impl Sequence<'_> {
    /// Add a line without its line end, which was `newline` bytes long.
    fn add(&mut self, line: &mut [u8], newline: u64, start: u64) -> Result<(), Failure> {
        let e = self.entry;
        let bases = line.len() as u64;
        if self.length == 0 && start != e.offset {
            return Err("FAI sequence offset differs from FASTA".into());
        }
        if self.previous.is_some_and(|p| p != (e.bases, e.bytes)) {
            return Err("FASTA non-final line differs from FAI geometry".into());
        }
        if bases == 0 || bases > e.bases || (newline > 0 && newline != e.bytes - e.bases) {
            return Err("FASTA line differs from FAI geometry".into());
        }
        line.make_ascii_uppercase();
        if line.iter().any(|b| !b"ACGTNRYSWKMBDHV".contains(b)) {
            return Err("unsupported reference base".into());
        }
        self.digest.consume(&*line);
        self.length = self
            .length
            .checked_add(bases)
            .ok_or("reference length overflow")?;
        self.previous = Some((bases, bases + newline));
        Ok(())
    }

    fn finish(self) -> Result<(), Failure> {
        if self.length != self.entry.length {
            return Err("FASTA length differs from FAI".into());
        }
        let actual = format!("{:x}", self.digest.finalize());
        if self
            .expected_md5
            .is_some_and(|expected| !actual.eq_ignore_ascii_case(expected))
        {
            return Err("reference dictionary M5 mismatch".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_subsequence_across_wrapped_lines_matches_expected_bases() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/work")
            .join(format!("reference-unit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("input.fa");
        std::fs::write(&path, b">chr1\nacgtNRY\nTT\n").unwrap();
        std::fs::write(fai_path(&path), b"chr1\t9\t6\t7\t8\n").unwrap();
        std::fs::write(
            dict_path(&path).unwrap(),
            b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:9\n",
        )
        .unwrap();
        let mut reference = Reference::open(&path).unwrap();
        let expected = b"ACGTNNNTT";
        for start in 1..=9 {
            for end in start..=9 {
                assert_eq!(
                    reference.fetch(0, start, end).unwrap(),
                    expected[(start - 1) as usize..end as usize]
                );
            }
        }
        assert!(reference.fetch(1, 1, 1).is_err());
        assert!(reference.fetch(0, 0, 1).is_err());
        assert!(reference.fetch(0, 1, 10).is_err());
        assert!(reference.fetch(0, 5, 4).is_err());
        drop(reference);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
