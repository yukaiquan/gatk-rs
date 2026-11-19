//! Explicit known-pair TSV probe, not BAM pairing or caller integration.
use gatk_rust::fragment_quality::{AlignedMate, Qualities, adjust_overlap};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin TSV only".into());
    }
    let mut text = String::new();
    io::stdin()
        .take(2 * 1024 * 1024 + 1)
        .read_to_string(&mut text)?;
    if text.len() > 2 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    for (i, line) in text.lines().enumerate() {
        if i >= 10000 {
            return Err("pair budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 19 {
            return Err("19 fields required".into());
        }
        let q = |s: &str| {
            s.split(',')
                .map(str::parse::<u8>)
                .collect::<Result<Vec<_>, _>>()
        };
        let aq = Qualities {
            bases: q(f[5])?,
            insertions: q(f[6])?,
            deletions: q(f[7])?,
        };
        let bq = Qualities {
            bases: q(f[13])?,
            insertions: q(f[14])?,
            deletions: q(f[15])?,
        };
        let cap = |s: &str| -> Result<Option<u8>, std::num::ParseIntError> {
            if s == "." {
                Ok(None)
            } else {
                s.parse().map(Some)
            }
        };
        let (a, b) = adjust_overlap(
            AlignedMate {
                name: f[0],
                contig: f[1],
                start: f[2].parse()?,
                cigar: f[3],
                bases: f[4].as_bytes(),
                qualities: &aq,
            },
            AlignedMate {
                name: f[8],
                contig: f[9],
                start: f[10].parse()?,
                cigar: f[11],
                bases: f[12].as_bytes(),
                qualities: &bq,
            },
            f[16].parse()?,
            cap(f[17])?,
            cap(f[18])?,
        )?;
        output.push_str(
            &[
                a.bases,
                a.insertions,
                a.deletions,
                b.bases,
                b.insertions,
                b.deletions,
            ]
            .iter()
            .map(|v| v.iter().map(u8::to_string).collect::<Vec<_>>().join(","))
            .collect::<Vec<_>>()
            .join("\t"),
        );
        output.push('\n');
    }
    print!("{output}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
