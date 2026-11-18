//! Developer probe: hap/read/BQ/IQ/DQ/MAPQ/threshold/cap(true|false)/GCP TSV.
use gatk_rust::{
    caller_quality::{CappingPolicy, cap_qualities},
    pairhmm::log10_likelihood,
};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin only".into());
    }
    let mut text = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut text)?;
    if text.len() > 8 * 1024 * 1024 {
        return Err("input exceeds 8 MiB".into());
    }
    let mut output = String::new();
    let mut cells = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 10000 {
            return Err("more than 10000 pairs".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 9 {
            return Err("nine columns required".into());
        }
        cells = cells.saturating_add(f[0].len().saturating_mul(f[1].len()));
        if cells > 20000000 {
            return Err("aggregate cell limit".into());
        }
        let q: Vec<Vec<u8>> = f[2..5]
            .iter()
            .map(|s| s.split(',').map(str::parse).collect())
            .collect::<Result<_, _>>()?;
        if q[0].len() != f[1].len() {
            return Err("read/quality length mismatch".into());
        }
        let p = CappingPolicy {
            base_threshold: f[6].parse()?,
            cap_to_mapping_quality: f[7].parse()?,
            gap_continuation: f[8].parse()?,
        };
        let capped = cap_qualities(&q[0], &q[1], &q[2], f[5].parse()?, p)?;
        let likelihood = log10_likelihood(f[0].as_bytes(), f[1].as_bytes(), capped.as_pairhmm())?;
        for array in [
            &capped.bases,
            &capped.insertion_open,
            &capped.deletion_open,
            &capped.gap_continuation,
        ] {
            output.push_str(
                &array
                    .iter()
                    .map(u8::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
            );
            output.push('\t');
        }
        output.push_str(&format!("{likelihood:.17}\n"));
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
