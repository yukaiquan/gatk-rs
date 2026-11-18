//! Developer probe, NOT a GATK command. TSV: hap, read, BQ, IQ, DQ, GCP.
//! Each quality column is a comma-separated list of unsigned integer Phred scores.
use gatk_rust::pairhmm::{ReadQualities, log10_likelihood};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("this probe accepts stdin only".into());
    }
    let mut text = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut text)?;
    if text.len() > 8 * 1024 * 1024 {
        return Err("probe input exceeds 8 MiB".into());
    }
    let mut output = String::new();
    let mut cells = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 10_000 {
            return Err("probe exceeds 10000 pairs".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 6 {
            return Err("probe expects six TSV columns".into());
        }
        cells = cells.saturating_add(f[0].len().saturating_mul(f[1].len()));
        if cells > 20_000_000 {
            return Err("probe exceeds 20 million aggregate cells".into());
        }
        let q: Vec<Vec<u8>> = f[2..]
            .iter()
            .map(|s| s.split(',').map(str::parse).collect())
            .collect::<Result<_, _>>()?;
        let p = log10_likelihood(
            f[0].as_bytes(),
            f[1].as_bytes(),
            ReadQualities {
                bases: &q[0],
                insertion_open: &q[1],
                deletion_open: &q[2],
                gap_continuation: &q[3],
            },
        )?;
        output.push_str(&format!("{p:.17}\n"));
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
