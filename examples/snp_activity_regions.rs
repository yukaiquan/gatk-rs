//! Developer SNP-only chain. Args: start contig-length requested-ploidy min-BQ.
//! stdin: reference, bases (dot=empty), comma-qualities (dot=empty), per locus.
use gatk_rust::{
    activity::{BandPass, smooth_none_states},
    activity_posterior::snp_activity,
    activity_regions::{RegionConfig, finalize_profile},
};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        return Err("start contig-length ploidy minimum-quality required".into());
    }
    let start = args[0].parse()?;
    let contig = args[1].parse()?;
    let ploidy = args[2].parse()?;
    let minq = args[3].parse()?;
    let mut input = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut probs = Vec::new();
    let mut depth = 0usize;
    for (i, line) in input.lines().enumerate() {
        if i >= 10000 {
            return Err("locus budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 3 || f[0].len() != 1 {
            return Err("reference/bases/qualities columns required".into());
        }
        let bases = if f[1] == "." {
            b"".as_slice()
        } else {
            f[1].as_bytes()
        };
        let qs: Vec<u8> = if f[2] == "." {
            vec![]
        } else {
            f[2].split(',').map(str::parse).collect::<Result<_, _>>()?
        };
        depth += bases.len();
        if depth > 1000000 {
            return Err("batch depth budget".into());
        }
        probs.push(snp_activity(f[0].as_bytes()[0], bases, &qs, ploidy, minq)?.probability);
    }
    let config = BandPass::default();
    let profile = smooth_none_states(start, contig, &probs, config)?;
    let regions = finalize_profile(
        &profile,
        contig,
        RegionConfig {
            active_threshold: config.active_threshold,
            min_size: 50,
            max_size: 300,
            padding: 100,
        },
    )?;
    let raw = probs
        .iter()
        .map(|v| format!("{v:.17e}"))
        .collect::<Vec<_>>()
        .join(",");
    let smoothed = profile
        .probabilities
        .iter()
        .map(|v| format!("{v:.17e}"))
        .collect::<Vec<_>>()
        .join(",");
    let geometry = regions
        .iter()
        .map(|r| {
            format!(
                "{},{},{},{},{}",
                r.start,
                r.end,
                r.padded_start,
                r.padded_end,
                u8::from(r.active)
            )
        })
        .collect::<Vec<_>>()
        .join(";");
    println!("{raw}\n{smoothed}\n{geometry}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
