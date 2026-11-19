//! Developer batch: start/contig/radius/sigma/adaptive/threshold/min/max/padding/probs TSV.
use gatk_rust::{
    activity::{BandPass, smooth_none_states},
    activity_regions::{RegionConfig, finalize_profile},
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
    let mut work = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 1000 {
            return Err("profile count budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 10 {
            return Err("ten columns required".into());
        }
        let cfg = BandPass {
            max_radius: f[2].parse()?,
            sigma: f[3].parse()?,
            adaptive: f[4].parse()?,
            active_threshold: f[5].parse()?,
        };
        let p: Vec<f64> = f[9].split(',').map(str::parse).collect::<Result<_, _>>()?;
        work = work.saturating_add(
            p.len()
                .saturating_mul(cfg.max_radius.saturating_mul(2).saturating_add(1)),
        );
        if work > 40000000 {
            return Err("batch work budget".into());
        }
        let contig = f[1].parse()?;
        let profile = smooth_none_states(f[0].parse()?, contig, &p, cfg)?;
        let regions = finalize_profile(
            &profile,
            contig,
            RegionConfig {
                active_threshold: cfg.active_threshold,
                min_size: f[6].parse()?,
                max_size: f[7].parse()?,
                padding: f[8].parse()?,
            },
        )?;
        output.push_str(
            &regions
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
                .join(";"),
        );
        output.push('\n');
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
