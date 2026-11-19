//! HQ developer batch adds max propagation and dot/numeric extents after ordinary fields.
//! Fields: start/contig_length/max_radius/sigma/adaptive/threshold/probabilities TSV.
use gatk_rust::activity::{BandPass, smooth_hq_states};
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
        if f.len() != 9 {
            return Err("nine columns required".into());
        }
        let config = BandPass {
            max_radius: f[2].parse()?,
            sigma: f[3].parse()?,
            adaptive: f[4].parse()?,
            active_threshold: f[5].parse()?,
        };
        let p: Vec<f64> = f[6].split(',').map(str::parse).collect::<Result<_, _>>()?;
        let clips: Vec<Option<f64>> = f[8]
            .split(',')
            .map(|v| {
                if v == "." {
                    Ok(None)
                } else {
                    v.parse::<f64>().map(Some)
                }
            })
            .collect::<Result<_, _>>()?;
        let propagation: usize = f[7].parse()?;
        let count = clips.iter().fold(0usize, |sum, c| {
            sum.saturating_add(c.map_or(1, |v| {
                (v as usize)
                    .min(propagation.saturating_add(config.max_radius))
                    .saturating_mul(2)
                    .saturating_add(1)
            }))
        });
        work = work.saturating_add(
            count.saturating_mul(config.max_radius.saturating_mul(2).saturating_add(1)),
        );
        if work > 40_000_000 {
            return Err("batch HQ work budget".into());
        }
        let r = smooth_hq_states(
            f[0].parse()?,
            f[1].parse()?,
            &p,
            &clips,
            f[7].parse()?,
            config,
        )?;
        output.push_str(&format!("{}\t", r.radius));
        for a in [&r.kernel, &r.probabilities] {
            output.push_str(
                &a.iter()
                    .map(|v| format!("{v:.17e}"))
                    .collect::<Vec<_>>()
                    .join(","),
            );
            output.push('\t');
        }
        output.push_str(
            &r.active
                .iter()
                .map(|&v| if v { '1' } else { '0' })
                .collect::<String>(),
        );
        output.push('\t');
        let regions = gatk_rust::activity_regions::finalize_profile(
            &r,
            f[1].parse()?,
            gatk_rust::activity_regions::RegionConfig {
                active_threshold: config.active_threshold,
                min_size: 2,
                max_size: 5,
                padding: 3,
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
