//! TSV contig/start/reference/candidate. Output events are diagnostic, not VCF.
use gatk_rust::assembly_paths::prune_and_extract;
use gatk_rust::candidate_events::{CandidateEvent, assembly_events, haplotype_events};
use std::io::{self, Read};
fn format_events(events: &[CandidateEvent]) -> String {
    if events.is_empty() {
        return ".".to_owned();
    }
    events
        .iter()
        .map(|e| {
            format!(
                "{},{},{},{},{}",
                e.contig,
                e.start,
                e.end,
                String::from_utf8_lossy(&e.reference),
                String::from_utf8_lossy(&e.alternate)
            )
        })
        .collect::<Vec<_>>()
        .join(";")
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let mixed = args.as_slice() == ["--mixed-events"];
    let assembly = match args.as_slice() {
        [] => false,
        [x] if x == "--mixed-events" => false,
        [x] if x == "--assembly" => true,
        _ => return Err("only --assembly is supported".into()),
    };
    let mut input = String::new();
    io::stdin()
        .take(1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    let mut cells = 0usize;
    if assembly {
        let lines: Vec<_> = input.lines().collect();
        if lines.len() != 1 {
            return Err("one assembly profile required".into());
        }
        let f: Vec<_> = lines[0].split('\t').collect();
        if f.len() != 6 {
            return Err("contig/start/k/reference/reads/threshold required".into());
        }
        let reads = if f[4] == "." {
            vec![]
        } else {
            f[4].split(',').map(|s| s.as_bytes().to_vec()).collect()
        };
        let a = prune_and_extract(f[2].parse()?, f[3].as_bytes(), &reads, f[5].parse()?)?;
        let events = assembly_events(f[0], f[1].parse()?, &a)?;
        for (c, e) in a.candidates.iter().zip(events) {
            output.push_str(&format!(
                "{}\t{}\n",
                String::from_utf8_lossy(&c.bases),
                format_events(&e)
            ));
        }
    } else {
        for (i, line) in input.lines().enumerate() {
            if i >= 10000 {
                return Err("profile budget".into());
            }
            let f: Vec<_> = line.split('\t').collect();
            if f.len() != 4 {
                return Err("contig/start/reference/candidate required".into());
            }
            cells = cells.saturating_add((f[2].len() + 20).saturating_mul(f[3].len() + 20));
            if cells > 20_000_000 {
                return Err("batch work budget".into());
            }
            let events = if mixed {
                gatk_rust::candidate_events::mixed_haplotype_events(
                    f[0],
                    f[1].parse()?,
                    f[2].as_bytes(),
                    f[3].as_bytes(),
                )?
            } else {
                haplotype_events(f[0], f[1].parse()?, f[2].as_bytes(), f[3].as_bytes())?
            };
            output.push_str(&format!("{}\n", format_events(&events)));
        }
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
