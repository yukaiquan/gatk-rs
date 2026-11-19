//! One TSV profile: k/reference/comma-separated reads or dot/pruning threshold.
use gatk_rust::{assembly_paths::prune_and_extract, haplotype_alignment::align_candidates};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin only".into());
    }
    let mut input = String::new();
    io::stdin()
        .take(1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 1024 * 1024 {
        return Err("input budget".into());
    }
    let lines: Vec<_> = input.lines().collect();
    if lines.len() != 1 {
        return Err("exactly one profile required".into());
    }
    let f: Vec<_> = lines[0].split('\t').collect();
    if f.len() != 4 {
        return Err("k/reference/reads/threshold required".into());
    }
    let reads: Vec<Vec<u8>> = if f[2] == "." {
        vec![]
    } else {
        f[2].split(',').map(|s| s.as_bytes().to_vec()).collect()
    };
    let assembly = prune_and_extract(f[0].parse()?, f[1].as_bytes(), &reads, f[3].parse()?)?;
    let aligned = align_candidates(&assembly)?;
    let mut output = String::new();
    for (c, a) in assembly.candidates.iter().zip(aligned) {
        output.push_str(&format!(
            "{}\t{}\t{}\n",
            String::from_utf8_lossy(&c.bases),
            a.offset,
            a.cigar_string()
        ));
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
