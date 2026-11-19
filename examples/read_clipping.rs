//! Developer pipeline: CIGAR/start/bases/BQ/IQ/DQ/MAPQ/haplotype TSV.
use gatk_rust::{
    caller_quality::{CappingPolicy, cap_qualities},
    pairhmm::log10_likelihood,
    read_clipping::{MappedReadSlice, hard_clip_soft_ends},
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
        return Err("input budget".into());
    }
    let mut output = String::new();
    let mut cells = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 10000 {
            return Err("pair budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 8 {
            return Err("eight columns required".into());
        }
        let q: Vec<Vec<u8>> = f[3..6]
            .iter()
            .map(|s| s.split(',').map(str::parse).collect())
            .collect::<Result<_, _>>()?;
        let c = hard_clip_soft_ends(MappedReadSlice {
            start: f[1].parse()?,
            cigar: f[0],
            bases: f[2].as_bytes(),
            base_qualities: &q[0],
            insertion_qualities: &q[1],
            deletion_qualities: &q[2],
        })?;
        cells = cells.saturating_add(c.bases.len().saturating_mul(f[7].len()));
        if cells > 20000000 {
            return Err("cell budget".into());
        }
        let capped = cap_qualities(
            &c.base_qualities,
            &c.insertion_qualities,
            &c.deletion_qualities,
            f[6].parse()?,
            CappingPolicy::default(),
        )?;
        let p = log10_likelihood(f[7].as_bytes(), &c.bases, capped.as_pairhmm())?;
        output.push_str(&format!(
            "{}\t{}\t{}\t",
            c.start,
            c.cigar,
            std::str::from_utf8(&c.bases)?
        ));
        for a in [
            &c.base_qualities,
            &c.insertion_qualities,
            &c.deletion_qualities,
            &capped.bases,
            &capped.insertion_open,
            &capped.deletion_open,
        ] {
            output.push_str(&a.iter().map(u8::to_string).collect::<Vec<_>>().join(","));
            output.push('\t');
        }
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
