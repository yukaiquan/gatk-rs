//! Strict independent BAM fragment diagnostic, not caller integration.
#[allow(dead_code)]
#[path = "../src/bam.rs"]
mod bam;
#[allow(dead_code)]
#[path = "../src/bam_index.rs"]
mod bam_index;
#[allow(dead_code)]
#[path = "../src/interval.rs"]
mod interval;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
    fs::File,
    path::Path,
};
#[derive(Debug, PartialEq)]
struct Failure {
    #[allow(dead_code)]
    code: i32,
    message: String,
}
impl Failure {
    fn cli(s: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: s.into(),
        }
    }
    fn malformed(s: impl Into<String>) -> Self {
        Self {
            code: 3,
            message: s.into(),
        }
    }
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self { code: 2, message }
    }
}
impl From<&str> for Failure {
    fn from(s: &str) -> Self {
        s.to_owned().into()
    }
}
impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}
impl std::error::Error for Failure {}
fn bounded_file(path: &Path) -> Result<File, Box<dyn std::error::Error>> {
    let f = File::open(path)?;
    let m = f.metadata()?;
    if !m.is_file() || m.len() > 64 * 1024 * 1024 {
        return Err("input must be a regular file <=64 MiB".into());
    }
    Ok(f)
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let indexed = args.last().is_some_and(|s| s == "--indexed-audit");
    if indexed {
        args.pop();
    }
    if args.len() != 4 {
        return Err("BAM CONTIG START END [--indexed-audit]".into());
    }
    let start: u32 = args[2].parse()?;
    let end: u32 = args[3].parse()?;
    let mut bam = bam::Bam::new(bounded_file(Path::new(&args[0]))?)?;
    if bam.references.len() != 1
        || bam.references[0].name != args[1]
        || start == 0
        || end < start
        || end > bam.references[0].length as u32
    {
        return Err("require one-contig BAM and valid interval".into());
    }
    let mut groups = BTreeSet::new();
    for line in bam.text.lines().filter(|s| s.starts_with("@RG\t")) {
        let ids: Vec<_> = line
            .split('\t')
            .filter_map(|s| s.strip_prefix("ID:"))
            .collect();
        if ids.len() != 1 || ids[0].is_empty() || !groups.insert(ids[0].as_bytes().to_vec()) {
            return Err("invalid or duplicate read group".into());
        }
    }
    let selected = |r: &bam::Record| {
        r.reference == 0
            && r.position >= 0
            && (r.position as u32) < end
            && r.alignment_end() >= start as i32
    };
    let mut query = Vec::new();
    if indexed {
        let regions = interval::IntervalSet::new(vec![interval::Interval::parse(&format!(
            "{}:{start}-{end}",
            args[1]
        ))?])
        .resolve(
            &bam.references
                .iter()
                .map(|r| (r.name.clone(), r.length))
                .collect(),
        )?;
        let index = bam_index::BamIndex::adjacent(Path::new(&args[0]), 1)?;
        let offset = bam.reader.virtual_position();
        let mut bytes = 0;
        index.visit(&mut bam, &regions, |r| {
            bytes += r.bases.len() + r.qualities.len() + r.cigar.len() * 8 + r.read_name.len();
            if query.len() >= 4096 || bytes > 8 * 1024 * 1024 {
                return Err("query audit budget".into());
            }
            query.push(r.clone());
            Ok(())
        })?;
        bam.reader.seek_virtual(offset)?;
    }
    let mut map: BTreeMap<(Vec<u8>, Vec<u8>), Vec<bam::Record>> = BTreeMap::new();
    let mut seen = 0;
    let mut audit = 0;
    let mut last = -1;
    let mut bytes = 0;
    while let Some(r) = bam.next_record()? {
        seen += 1;
        if seen > 100000 {
            return Err("scan budget".into());
        }
        if indexed && selected(&r) {
            if query.get(audit) != Some(&r) {
                return Err("index disagrees with full scan".into());
            }
            audit += 1;
        }
        if r.flags & (4 | 256 | 512 | 1024 | 2048) != 0 {
            continue;
        }
        if r.position < last {
            return Err("primary records must be coordinate sorted".into());
        }
        last = r.position;
        if r.reference != 0
            || r.position < 0
            || r.alignment_end() > bam.references[0].length
            || !r.well_formed(&bam.references)
            || r.cigar.len() != 1
            || r.cigar[0].1 != 0
            || r.flags & 1 == 0
            || (r.flags & 192) != 64 && (r.flags & 192) != 128
        {
            return Err(
                "require well-formed single-M mapped primary paired read with one mate role".into(),
            );
        }
        let rg = r.read_group.clone().ok_or("missing read group")?;
        if !groups.contains(&rg) || r.read_name == b"*" {
            return Err("unknown read group or missing name".into());
        }
        if r.flags & 8 == 0
            && (r.mate_reference != 0
                || r.mate_position < 0
                || r.mate_position >= bam.references[0].length)
        {
            return Err("invalid mapped mate coordinates".into());
        }
        bytes +=
            r.bases.len() + r.qualities.len() + r.cigar.len() * 8 + r.read_name.len() + rg.len();
        if bytes > 8 * 1024 * 1024
            || (map.len() >= 4096 && !map.contains_key(&(rg.clone(), r.read_name.clone())))
        {
            return Err("pair storage budget".into());
        }
        let entries = map.entry((rg, r.read_name.clone())).or_default();
        entries.push(r);
        if entries.len() > 2 {
            return Err("more than two primary records for group/name".into());
        }
    }
    if indexed && audit != query.len() {
        return Err("extra indexed records".into());
    }
    let mut output = Vec::new();
    for ((rg, name), v) in map {
        if v.len() == 2 {
            let (a, b) = (&v[0], &v[1]);
            if (a.flags & 192) == (b.flags & 192)
                || a.flags & 8 != 0
                || b.flags & 8 != 0
                || a.mate_reference != b.reference
                || b.mate_reference != a.reference
                || a.mate_position != b.position
                || b.mate_position != a.position
                || (a.flags & 32 != 0) != (b.flags & 16 != 0)
                || (b.flags & 32 != 0) != (a.flags & 16 != 0)
            {
                return Err("inconsistent reciprocal mate identity".into());
            }
            if selected(a)
                && selected(b)
                && a.position < b.alignment_end()
                && b.position < a.alignment_end()
            {
                output.push(format!(
                    "P\t{}\t{}\t{}\t{}",
                    String::from_utf8(rg)?,
                    String::from_utf8(name)?,
                    a.position + 1,
                    b.position + 1
                ));
                continue;
            }
        }
        for r in v.iter().filter(|r| selected(r)) {
            output.push(format!(
                "S\t{}\t{}\t{}\t{}",
                String::from_utf8(rg.clone())?,
                String::from_utf8(name.clone())?,
                if r.flags & 64 != 0 { 1 } else { 2 },
                r.position + 1
            ));
        }
    }
    output.sort();
    if !output.is_empty() {
        println!("{}", output.join("\n"));
    }
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
