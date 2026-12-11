//! Bounded single-contig CSI record audit, not Caller or fragment inference.
#[allow(dead_code)]
#[path = "../src/bam.rs"]
mod bam;
#[allow(dead_code)]
#[path = "../src/bam_index.rs"]
mod bam_index;
#[allow(dead_code)]
#[path = "../src/interval.rs"]
mod interval;
use std::{collections::BTreeSet, fmt, fs::File, path::Path};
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
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 4 {
        return Err("BAM CONTIG START END".into());
    }
    let start: u32 = a[2].parse()?;
    let end: u32 = a[3].parse()?;
    let mut input = bam::Bam::new(bounded_file(Path::new(&a[0]))?)?;
    if input.references.len() != 1 || input.references[0].name != a[1] {
        return Err("one matching contig required".into());
    }

    let regions = interval::IntervalSet::new(vec![interval::Interval::parse(&format!(
        "{}:{start}-{end}",
        a[1]
    ))?])
    .resolve(
        &input
            .references
            .iter()
            .map(|r| (r.name.clone(), r.length))
            .collect(),
    )?;
    let index = bam_index::BamIndex::adjacent(Path::new(&a[0]), input.references.len())?;
    let mut query = Vec::new();
    index.visit(&mut input, &regions, |r| {
        if query.len() >= 128 {
            return Err("query budget".into());
        }
        query.push(r.clone());
        Ok(())
    })?;
    let mut scan = bam::Bam::new(bounded_file(Path::new(&a[0]))?)?;
    let mut expected = Vec::new();
    let mut seen = 0;
    while let Some(r) = scan.next_record()? {
        seen += 1;
        if seen > 128 {
            return Err("scan budget".into());
        }
        if r.reference == 0
            && r.position >= 0
            && (r.position as u32) < end
            && r.alignment_end() >= start as i32
        {
            expected.push(r);
        }
    }
    if query != expected {
        return Err("CSI records differ from full scan".into());
    }
    let names: BTreeSet<_> = query
        .iter()
        .map(|r| String::from_utf8_lossy(&r.read_name).into_owned())
        .collect();
    if names.len() != query.len() {
        return Err("duplicate query read name".into());
    }
    for n in names {
        println!("{n}");
    }
    Ok(())
}
