//! First TSV line: k/reference/comma assembly segments (dot=none)/threshold.
//! Following lines: scoring read/base qualities/insertion/deletion/continuation.
use gatk_rust::candidate_likelihoods::{PreparedRead, assemble_and_score};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let post = if args.is_empty() {
        None
    } else if args.len() == 4 && args[0] == "--fixed-postprocess" {
        Some(gatk_rust::likelihood_postprocess::FixedPostprocess {
            log10_cap: args[1].parse()?,
            include_reference_in_best: args[2].parse()?,
            expected_error_rate: args[3].parse()?,
        })
    } else {
        return Err("stdin only or --fixed-postprocess CAP INCLUDE_REFERENCE ERROR_RATE".into());
    };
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
    let processed = post
        .map(|p| {
            gatk_rust::likelihood_postprocess::process_candidates(
                &r,
                &reads.iter().map(|x| x.bases.len()).collect::<Vec<_>>(),
                p,
            )
        })
        .transpose()?;
    let values = processed
        .as_ref()
        .map_or(&r.log10_likelihoods, |p| &p.filtered);
    let count = processed
        .as_ref()
        .map_or(r.read_count, |p| p.retained_indices.len());
    let mut output = format!("reads\t{}\tcells\t{}\n", count, r.evaluated_cells);
    if let Some(p) = &processed {
        let ids = |v: &[usize]| {
            if v.is_empty() {
                ".".to_string()
            } else {
                v.iter().map(usize::to_string).collect::<Vec<_>>().join(",")
            }
        };
        output.push_str(&format!(
            "retained\t{}\nrejected\t{}\n",
            ids(&p.retained_indices),
            ids(&p.rejected_indices)
        ));
    }
    for (candidate, row) in r.assembly.candidates.iter().zip(values) {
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
