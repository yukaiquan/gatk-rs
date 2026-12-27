//! Restricted FastaReferenceMaker with verified plain FASTA/FAI random access.
use crate::{
    Failure,
    interval::{self, Interval, IntervalSet},
    options::once,
    reference::{self, Reference},
};
use std::{
    collections::HashMap,
    fmt::Write as _,
    fs::{self, OpenOptions},
    io::Write as _,
    path::{Path, PathBuf},
};

pub fn run(args: &[String]) -> Result<(), Failure> {
    let Options {
        input,
        output,
        width,
        regions,
    } = Options::parse(args)?;
    let paths = output_paths(&output)?;
    let mut reference = Reference::open(&input)?;
    let selected = select(&reference, regions)?;
    let files = Rendered::new(&mut reference, &selected, width)?;
    // Validation and rendering finish before any output is opened. Existing
    // paths are never overwritten; filesystem failures may leave partial files.
    let data = [&files.fasta, files.fai.as_bytes(), files.dict.as_bytes()];
    for (path, data) in paths.iter().zip(data) {
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .and_then(|mut f| f.write_all(data))
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    }
    Ok(())
}

struct Options {
    input: PathBuf,
    output: PathBuf,
    /// Bases per line.
    width: usize,
    regions: Vec<Interval>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut width) = (None, None, None);
        let mut regions = Vec::new();
        let mut args = args.iter();
        while let Some(key) = args.next() {
            let value = args
                .next()
                .filter(|v| !v.starts_with('-') && !v.is_empty())
                .ok_or_else(|| Failure::cli("missing argument value"))?;
            match key.as_str() {
                "-R" | "--reference" => once(&mut input, value, "duplicate reference")?,
                "-O" | "--output" => once(&mut output, value, "duplicate output")?,
                "-L" | "--intervals" => regions.extend(interval::from_argument(value)?),
                "--line-width" => {
                    let value = value
                        .parse::<usize>()
                        .map_err(|_| Failure::cli("invalid line width"))?;
                    once(&mut width, value, "duplicate line width")?;
                }
                other => {
                    return Err(Failure::cli(format!(
                        "unsupported FastaReferenceMaker option: {other}"
                    )));
                }
            }
        }
        let input = input.ok_or_else(|| Failure::cli("reference is required"))?;
        let output = output.ok_or_else(|| Failure::cli("output is required"))?;
        if input.contains("://") || output.contains("://") {
            return Err("only local paths are supported".into());
        }
        let width = width.unwrap_or(60);
        if width == 0 || width > 1024 * 1024 {
            return Err("line width must be 1..1048576".into());
        }
        Ok(Self {
            input: input.into(),
            output: output.into(),
            width,
            regions,
        })
    }
}

/// The FASTA and its sidecars, none of which may exist yet.
fn output_paths(output: &Path) -> Result<[PathBuf; 3], Failure> {
    let paths = [
        output.to_path_buf(),
        reference::fai_path(output),
        reference::dict_path(output)?,
    ];
    for path in &paths {
        if fs::symlink_metadata(path).is_ok() {
            return Err("output FASTA and sidecars must not already exist".into());
        }
    }
    Ok(paths)
}

/// A stretch of the reference that becomes a sequence of the output.
struct Selected {
    /// Its sequence in the reference.
    entry: usize,
    name: String,
    /// First and last base, 1-based.
    start: u64,
    end: u64,
}

/// The stretches of `regions`, or whole sequences without any.
fn select(reference: &Reference, mut regions: Vec<Interval>) -> Result<Vec<Selected>, Failure> {
    let dictionary: HashMap<_, _> = reference
        .entries
        .iter()
        .map(|e| (e.name.clone(), e.length as i32))
        .collect();
    if regions.is_empty() {
        for e in &reference.entries {
            regions.push(Interval::parse(&e.name)?);
        }
    }
    let intervals = IntervalSet::new(regions);
    intervals.validate(&dictionary)?;
    let mut selected = Vec::new();
    let mut total = 0u64;
    for (entry, e) in reference.entries.iter().enumerate() {
        for (start, end) in intervals.ranges(&e.name) {
            let end = (end as u64).min(e.length);
            let start = start as u64;
            total = total
                .checked_add(end - start + 1)
                .ok_or("reference output length overflow")?;
            if total > 64 * 1024 * 1024 {
                return Err("reference output exceeds 64 MiB base limit".into());
            }
            selected.push(Selected {
                entry,
                name: e.name.clone(),
                start,
                end,
            });
        }
    }
    Ok(selected)
}

/// The text of the three output files.
struct Rendered {
    fasta: Vec<u8>,
    fai: String,
    dict: String,
}

impl Rendered {
    fn new(
        reference: &mut Reference,
        selected: &[Selected],
        width: usize,
    ) -> Result<Self, Failure> {
        let mut out = Self {
            fasta: Vec::new(),
            fai: String::new(),
            dict: String::from("@HD\tVN:1.6\n"),
        };
        for (i, x) in selected.iter().enumerate() {
            let sequence = reference.fetch(x.entry, x.start, x.end)?;
            let title = format!(">{} {}:{}-{}\n", i + 1, x.name, x.start, x.end);
            out.add(i + 1, &title, &sequence, width)?;
        }
        Ok(out)
    }

    fn add(
        &mut self,
        number: usize,
        title: &str,
        sequence: &[u8],
        width: usize,
    ) -> Result<(), Failure> {
        self.fasta.extend_from_slice(title.as_bytes());
        let offset = self.fasta.len();
        for line in sequence.chunks(width) {
            self.fasta.extend_from_slice(line);
            self.fasta.push(b'\n');
        }
        if self.fasta.len() > 128 * 1024 * 1024 {
            return Err("rendered reference exceeds 128 MiB".into());
        }
        let length = sequence.len();
        writeln!(
            self.fai,
            "{number}\t{length}\t{offset}\t{width}\t{}",
            width + 1
        )
        .expect("String write");
        let md5 = md5::compute(sequence);
        writeln!(self.dict, "@SQ\tSN:{number}\tLN:{length}\tM5:{md5:x}").expect("String write");
        if self.fai.len() > 8 * 1024 * 1024 || self.dict.len() > 8 * 1024 * 1024 {
            return Err("output reference sidecar exceeds 8 MiB".into());
        }
        Ok(())
    }
}
