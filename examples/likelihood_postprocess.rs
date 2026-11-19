//! TSV reference-index/cap/include-reference/error-rate/lengths/semicolon rows.
use gatk_rust::likelihood_postprocess::{FixedPostprocess, normalize_and_filter};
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
            return Err("profile budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 6 {
            return Err("six columns required".into());
        }
        let lengths: Vec<usize> = if f[4] == "." {
            vec![]
        } else {
            f[4].split(',').map(str::parse).collect::<Result<_, _>>()?
        };
        let matrix: Vec<Vec<f64>> = f[5]
            .split(';')
            .map(|r| {
                if r == "." {
                    Ok(vec![])
                } else {
                    r.split(',').map(str::parse).collect::<Result<_, _>>()
                }
            })
            .collect::<Result<_, _>>()?;
        cells += matrix.iter().map(Vec::len).sum::<usize>();
        if cells > 1000000 {
            return Err("batch entry budget".into());
        }
        let r = normalize_and_filter(
            &matrix,
            f[0].parse()?,
            &lengths,
            FixedPostprocess {
                log10_cap: f[1].parse()?,
                include_reference_in_best: f[2].parse()?,
                expected_error_rate: f[3].parse()?,
            },
        )?;
        let ids = |a: &[usize]| {
            if a.is_empty() {
                ".".to_string()
            } else {
                a.iter().map(usize::to_string).collect::<Vec<_>>().join(",")
            }
        };
        let data = |m: &[Vec<f64>]| {
            m.iter()
                .map(|r| {
                    if r.is_empty() {
                        ".".to_string()
                    } else {
                        r.iter()
                            .map(|v| format!("{v:.17e}"))
                            .collect::<Vec<_>>()
                            .join(",")
                    }
                })
                .collect::<Vec<_>>()
                .join(";")
        };
        output.push_str(&format!(
            "{}\t{}\t{}\t{}\n",
            ids(&r.retained_indices),
            ids(&r.rejected_indices),
            data(&r.normalized),
            data(&r.filtered)
        ));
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
