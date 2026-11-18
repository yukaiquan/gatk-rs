//! Restricted FastaReferenceMaker with verified plain FASTA/FAI random access.
use crate::{
    Failure,
    interval::{self, IntervalSet},
    reference::{self, Reference},
};
use std::{
    collections::HashMap,
    fs::{self, OpenOptions},
    io::Write,
    path::Path,
};
pub fn run(args: &[String]) -> Result<(), Failure> {
    let (mut input, mut output, mut width) = (None, None, None);
    let mut regions = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        i += 1;
        let value = args
            .get(i)
            .filter(|v| !v.starts_with('-') && !v.is_empty())
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        match key {
            "-R" | "--reference" => {
                if input.replace(value).is_some() {
                    return Err(Failure::cli("duplicate reference"));
                }
            }
            "-O" | "--output" => {
                if output.replace(value).is_some() {
                    return Err(Failure::cli("duplicate output"));
                }
            }
            "-L" | "--intervals" => regions.extend(interval::from_argument(value)?),
            "--line-width" => {
                if width
                    .replace(
                        value
                            .parse::<usize>()
                            .map_err(|_| Failure::cli("invalid line width"))?,
                    )
                    .is_some()
                {
                    return Err(Failure::cli("duplicate line width"));
                }
            }
            other => {
                return Err(Failure::cli(format!(
                    "unsupported FastaReferenceMaker option: {other}"
                )));
            }
        }
        i += 1;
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
    let out = Path::new(output);
    let paths = [
        out.to_path_buf(),
        reference::fai_path(out),
        reference::dict_path(out)?,
    ];
    for path in &paths {
        if fs::symlink_metadata(path).is_ok() {
            return Err("output FASTA and sidecars must not already exist".into());
        }
    }
    let mut reference = Reference::open(Path::new(input))?;
    let dictionary: HashMap<_, _> = reference
        .entries
        .iter()
        .map(|e| (e.name.clone(), e.length as i32))
        .collect();
    if regions.is_empty() {
        for e in &reference.entries {
            regions.push(interval::Interval::parse(&e.name)?);
        }
    }
    let intervals = IntervalSet::new(regions);
    intervals.validate(&dictionary)?;
    let mut selected = Vec::new();
    let mut total = 0u64;
    for (idx, e) in reference.entries.iter().enumerate() {
        for (start, end) in intervals.ranges(&e.name) {
            let end = (end as u64).min(e.length);
            let start = start as u64;
            total = total
                .checked_add(end - start + 1)
                .ok_or("reference output length overflow")?;
            if total > 64 * 1024 * 1024 {
                return Err("reference output exceeds 64 MiB base limit".into());
            }
            selected.push((idx, e.name.clone(), start, end));
        }
    }
    let mut fasta = Vec::new();
    let mut fai = String::new();
    let mut dict = String::from("@HD\tVN:1.6\n");
    for (number, (idx, name, start, end)) in selected.iter().enumerate() {
        let sequence = reference.fetch(*idx, *start, *end)?;
        let number = number + 1;
        writeln!(&mut fasta, ">{number} {name}:{start}-{end}").map_err(|e| e.to_string())?;
        let offset = fasta.len();
        for line in sequence.chunks(width) {
            fasta.extend_from_slice(line);
            fasta.push(b'\n');
        }
        if fasta.len() > 128 * 1024 * 1024 {
            return Err("rendered reference exceeds 128 MiB".into());
        }
        use std::fmt::Write;
        writeln!(
            &mut fai,
            "{number}\t{}\t{offset}\t{width}\t{}",
            sequence.len(),
            width + 1
        )
        .expect("String write");
        writeln!(
            &mut dict,
            "@SQ\tSN:{number}\tLN:{}\tM5:{:x}",
            sequence.len(),
            md5::compute(&sequence)
        )
        .expect("String write");
        if fai.len() > 8 * 1024 * 1024 || dict.len() > 8 * 1024 * 1024 {
            return Err("output reference sidecar exceeds 8 MiB".into());
        }
    }
    // Validation and rendering finish before any output is opened. Existing
    // paths are never overwritten; filesystem failures may leave partial files.
    for (path, data) in paths
        .iter()
        .zip([fasta.as_slice(), fai.as_bytes(), dict.as_bytes()])
    {
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .and_then(|mut f| f.write_all(data))
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    }
    Ok(())
}
