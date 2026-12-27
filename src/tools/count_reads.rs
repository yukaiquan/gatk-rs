//! Local BAM counting with default filters and optional BAI/CSI interval queries.
use crate::{Failure, bam::Bam};
use std::{
    fs::File,
    io::{BufReader, Write},
};
pub fn run(args: &[String]) -> Result<(), Failure> {
    let (filters, args) = crate::bam::filters::ReadFilters::parse(args)?;
    let (mut input, mut output) = (None, None);
    let mut intervals = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if matches!(args[i].as_str(), "-L" | "--intervals") {
            i += 1;
            let value = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing interval value"))?;
            intervals.extend(crate::interval::from_argument(value)?);
            i += 1;
            continue;
        }
        let slot = match args[i].as_str() {
            "-I" | "--input" => &mut input,
            "-O" | "--output" => &mut output,
            other => {
                return Err(Failure::cli(format!(
                    "unsupported CountReads option: {other}"
                )));
            }
        };
        i += 1;
        let value = args
            .get(i)
            .filter(|v| !v.is_empty() && !v.starts_with('-'))
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        if slot.replace(value).is_some() {
            return Err(Failure::cli(
                "exactly one input and at most one output are supported",
            ));
        }
        i += 1;
    }
    let input = input.ok_or_else(|| Failure::cli("CountReads requires an input"))?;
    if input.contains("://") || output.is_some_and(|p| p.contains("://")) {
        return Err("only local files are supported".into());
    }
    let file = File::open(input).map_err(|e| format!("cannot open BAM: {e}"))?;
    let mut bam = Bam::new(BufReader::new(file))?;
    crate::bam::header::samples(std::io::Cursor::new(bam.text.as_bytes()))?;
    let mut count = 0u64;
    if intervals.is_empty() {
        while let Some(record) = bam.next_record()? {
            if record.well_formed(&bam.references) && filters.allows(&record) {
                count = count.checked_add(1).ok_or("read count overflow")?;
            }
        }
    } else {
        let dictionary = bam
            .references
            .iter()
            .map(|r| (r.name.clone(), r.length))
            .collect();
        let regions = crate::interval::IntervalSet::new(intervals).resolve(&dictionary)?;
        let path = std::path::Path::new(input);
        let index = crate::bam::index::BamIndex::adjacent(path, bam.references.len())?;
        // Keep immutable header data available while the indexed visitor seeks.
        let references = bam
            .references
            .iter()
            .map(|r| crate::bam::Reference {
                name: r.name.clone(),
                length: r.length,
            })
            .collect::<Vec<_>>();
        index.visit(&mut bam, &regions, |record| {
            if record.well_formed(&references) && filters.allows(record) {
                count = count.checked_add(1).ok_or("read count overflow")?;
            }
            Ok(())
        })?;
    }
    if let Some(output) = output {
        File::create(output)
            .and_then(|mut f| write!(f, "{count}"))
            .map_err(|e| format!("cannot write output: {e}"))?;
    }
    println!("Tool returned:\n{count}");
    Ok(())
}
