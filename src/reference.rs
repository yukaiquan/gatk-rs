//! Plain FASTA/FAI random access with an up-front streaming layout audit.
use crate::Failure;
use std::{
    collections::HashSet,
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom},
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
impl Reference {
    pub fn open(path: &Path) -> Result<Self, Failure> {
        let dict = metadata(&dict_path(path)?)?;
        let index = metadata(&fai_path(path))?;
        let mut entries = Vec::new();
        let mut names = HashSet::new();
        for line in index.lines() {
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
        let mut expected_md5 = Vec::new();
        for line in dict.lines() {
            let mut f = line.split('\t');
            let kind = f.next().unwrap_or("");
            if kind != "@SQ" {
                if !matches!(kind, "@HD" | "@CO" | "@PG") {
                    return Err("unsupported reference dictionary record".into());
                }
                continue;
            }
            let mut sn = None;
            let mut ln = None;
            let mut m5 = None;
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
                .get(expected_md5.len())
                .ok_or("dictionary has extra references")?;
            if sn != Some(e.name.as_str()) || ln != Some(e.length) {
                return Err("dictionary and FAI disagree".into());
            }
            expected_md5.push(m5);
        }
        if expected_md5.len() != entries.len() {
            return Err("dictionary lacks indexed references".into());
        }
        let file = File::open(path).map_err(|e| e.to_string())?;
        let mut reader = BufReader::new(file);
        let mut offset = 0u64;
        let mut current = None;
        let mut used = 0usize;
        let mut length = 0u64;
        let mut previous = None;
        let mut digest = md5::Context::new();
        let finish = |idx: usize, length: u64, digest: md5::Context| -> Result<(), Failure> {
            if length != entries[idx].length {
                return Err("FASTA length differs from FAI".into());
            }
            if let Some(expected) = &expected_md5[idx] {
                let actual = format!("{:x}", digest.finalize());
                if !actual.eq_ignore_ascii_case(expected) {
                    return Err("reference dictionary M5 mismatch".into());
                }
            }
            Ok(())
        };
        loop {
            let mut line = Vec::new();
            let n = (&mut reader)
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
            } else if line.ends_with(b"\n") {
                1
            } else {
                0
            };
            line.truncate(line.len() - newline);
            if line.starts_with(b">") {
                if let Some(idx) = current {
                    finish(idx, length, digest)?;
                }
                let e = entries
                    .get(used)
                    .ok_or("FASTA contains unindexed reference")?;
                let name = line[1..]
                    .split(|b| b.is_ascii_whitespace())
                    .next()
                    .unwrap_or(&[]);
                if name != e.name.as_bytes() {
                    return Err("FASTA name/order differs from FAI".into());
                }
                current = Some(used);
                used += 1;
                length = 0;
                previous = None;
                digest = md5::Context::new();
                continue;
            }
            let idx = current.ok_or("FASTA must begin with a sequence header")?;
            let e = &entries[idx];
            if length == 0 && start != e.offset {
                return Err("FAI sequence offset differs from FASTA".into());
            }
            if let Some((bases, bytes)) = previous
                && (bases != e.bases || bytes != e.bytes)
            {
                return Err("FASTA non-final line differs from FAI geometry".into());
            }
            if line.is_empty()
                || line.len() as u64 > e.bases
                || (newline > 0 && newline as u64 != e.bytes - e.bases)
            {
                return Err("FASTA line differs from FAI geometry".into());
            }
            for base in &mut line {
                base.make_ascii_uppercase();
                if !b"ACGTNRYSWKMBDHV".contains(base) {
                    return Err("unsupported reference base".into());
                }
            }
            digest.consume(&line);
            length = length
                .checked_add(line.len() as u64)
                .ok_or("reference length overflow")?;
            previous = Some((line.len() as u64, n as u64));
        }
        if let Some(idx) = current {
            finish(idx, length, digest)?;
        }
        if used != entries.len() {
            return Err("FASTA lacks indexed references".into());
        }
        Ok(Self {
            file: reader.into_inner(),
            entries,
        })
    }
    pub fn fetch(&mut self, index: usize, start: u64, end: u64) -> Result<Vec<u8>, Failure> {
        let e = self.entries.get(index).ok_or("unknown reference")?;
        if start == 0 || end < start || end > e.length || end - start >= 64 * 1024 * 1024 {
            return Err("invalid or oversized reference query".into());
        }
        let mut output = Vec::with_capacity((end - start + 1) as usize);
        let mut p = start - 1;
        while p < end {
            let within = p % e.bases;
            let n = (e.bases - within).min(end - p);
            let offset = (p / e.bases)
                .checked_mul(e.bytes)
                .and_then(|n| n.checked_add(e.offset))
                .and_then(|n| n.checked_add(within))
                .ok_or("FAI seek offset overflow")?;
            self.file
                .seek(SeekFrom::Start(offset))
                .map_err(|e| e.to_string())?;
            let old = output.len();
            output.resize(old + n as usize, 0);
            self.file
                .read_exact(&mut output[old..])
                .map_err(|e| e.to_string())?;
            p += n;
        }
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
