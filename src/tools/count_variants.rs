//! CountVariants: count the records of a VCF, whole or inside intervals.
use crate::{Failure, options::IntervalOptions, vcf};
use std::{fs::File, io::Write, path::PathBuf};

#[derive(Default)]
struct Options {
    input: Option<PathBuf>,
    output: Option<PathBuf>,
    allow_unindexed: bool,
    intervals: IntervalOptions,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let mut options = Self::default();
        let mut i = 0;
        while i < args.len() {
            if options.intervals.take(args, &mut i)? {
                continue;
            }
            let slot = match args[i].as_str() {
                "--rust-allow-unindexed-compressed" => {
                    if options.allow_unindexed {
                        return Err(Failure::cli("duplicate extension flag"));
                    }
                    options.allow_unindexed = true;
                    i += 1;
                    continue;
                }
                "-V" | "--variant" => &mut options.input,
                "-O" | "--output" => &mut options.output,
                other => return Err(Failure::cli(format!("unsupported argument: {other}"))),
            };
            if slot.is_some() {
                return Err(Failure::cli(format!("duplicate argument: {}", args[i])));
            }
            let value = args
                .get(i + 1)
                .filter(|s| !s.starts_with('-'))
                .ok_or_else(|| Failure::cli("missing argument value"))?;
            *slot = Some(PathBuf::from(value));
            i += 2;
        }
        Ok(options)
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    let region = options.intervals.finish();
    let input = options
        .input
        .ok_or_else(|| Failure::cli("missing required argument: --variant / -V"))?;
    let prepared = vcf::input::prepare(&input, region.is_some(), options.allow_unindexed)?;
    let count = vcf::scan::count_vcf_interval(
        prepared.reader,
        region.as_ref(),
        prepared.plain_counts.as_ref(),
    )?;
    if let Some(path) = options.output {
        // Count and validate the entire input before touching the output file.
        let mut f = File::create(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        write!(f, "{count}").map_err(|e| e.to_string())?;
    }
    println!("Tool returned:\n{count}");
    Ok(())
}
