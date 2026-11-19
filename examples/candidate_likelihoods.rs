//! First TSV line: k/reference/comma assembly segments (dot=none)/threshold.
//! Following lines: scoring read/base qualities/insertion/deletion/continuation.
use gatk_rust::candidate_likelihoods::{PreparedRead, assemble_and_score};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin only".into());
    }
    let mut input = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut lines = input.lines();
    let f: Vec<_> = lines
        .next()
        .ok_or("assembly header required")?
        .split('\t')
        .collect();
    if f.len() != 4 {
        return Err("k/reference/segments/threshold required".into());
    }
    let assembly_reads: Vec<Vec<u8>> = if f[2] == "." {
        vec![]
    } else {
        f[2].split(',').map(|s| s.as_bytes().to_vec()).collect()
    };
    let mut reads = vec![];
    for line in lines {
        if reads.len() >= 128 {
            return Err("read count budget".into());
        }
        let r: Vec<_> = line.split('\t').collect();
        if r.len() != 5 {
            return Err("read and four quality arrays required".into());
        }
        let mut qualities = r[1..]
            .iter()
            .map(|s| s.split(',').map(str::parse).collect::<Result<Vec<u8>, _>>());
        reads.push(PreparedRead {
            bases: r[0].as_bytes().to_vec(),
            base_qualities: qualities.next().unwrap()?,
            insertion_open: qualities.next().unwrap()?,
            deletion_open: qualities.next().unwrap()?,
            gap_continuation: qualities.next().unwrap()?,
        });
    }
    let r = assemble_and_score(
        f[0].parse()?,
        f[1].as_bytes(),
        &assembly_reads,
        f[3].parse()?,
        &reads,
    )?;
    let mut output = format!("reads\t{}\tcells\t{}\n", r.read_count, r.evaluated_cells);
    for (candidate, row) in r.assembly.candidates.iter().zip(&r.log10_likelihoods) {
        output.push_str(&format!(
            "{}\t{:.17e}\t{}\n",
            String::from_utf8_lossy(&candidate.bases),
            candidate.score,
            row.iter()
                .map(|v| format!("{v:.17e}"))
                .collect::<Vec<_>>()
                .join(",")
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
