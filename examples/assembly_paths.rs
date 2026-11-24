//! TSV: k, reference, comma reads (dot=none), fixed pruning threshold.
use gatk_rust::assembly_paths::prune_and_extract;
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let tails = std::env::args().skip(1).collect::<Vec<_>>() == ["--tails"];
    if std::env::args_os().len() != 1 && !tails {
        return Err("stdin only".into());
    }
    let mut input = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    let mut total = 0usize;
    for (i, line) in input.lines().enumerate() {
        if i >= 1000 {
            return Err("profile budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 4 {
            return Err("k/reference/reads/threshold required".into());
        }
        let reads: Vec<Vec<u8>> = if f[2] == "." {
            vec![]
        } else {
            f[2].split(',').map(|x| x.as_bytes().to_vec()).collect()
        };
        total += f[1].len() + reads.iter().map(Vec::len).sum::<usize>();
        if total > 1000000 {
            return Err("batch base budget".into());
        }
        let build = if tails {
            gatk_rust::assembly_paths::prune_recover_tails_and_extract
        } else {
            prune_and_extract
        };
        let r = build(f[0].parse()?, f[1].as_bytes(), &reads, f[3].parse()?)?;
        let vertices = r
            .graph
            .vertices
            .iter()
            .map(|v| String::from_utf8_lossy(v))
            .collect::<Vec<_>>()
            .join(",");
        let edges = r
            .graph
            .edges
            .iter()
            .map(|e| {
                format!(
                    "{},{},{},{}",
                    String::from_utf8_lossy(&e.source),
                    String::from_utf8_lossy(&e.target),
                    e.multiplicity,
                    u8::from(e.reference)
                )
            })
            .collect::<Vec<_>>()
            .join(";");
        let paths = r
            .candidates
            .iter()
            .map(|p| format!("{},{:.17e}", String::from_utf8_lossy(&p.bases), p.score))
            .collect::<Vec<_>>()
            .join(";");
        output.push_str(&format!("{vertices}\t{edges}\t{paths}\n"));
        if output.len() > 32 * 1024 * 1024 {
            return Err("output budget".into());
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
