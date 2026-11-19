use gatk_rust::diploid_genotyping::{DiploidLikelihoods, marginalize_and_genotype};
use std::io::{self, Read};
fn formatted(r: &DiploidLikelihoods) -> String {
    let row = |v: &[f64]| {
        if v.is_empty() {
            ".".to_string()
        } else {
            v.iter()
                .map(|v| format!("{v:.17e}"))
                .collect::<Vec<_>>()
                .join(",")
        }
    };
    format!(
        "{};{}\t{}\t{}\t{}",
        row(&r.allele_likelihoods[0]),
        row(&r.allele_likelihoods[1]),
        row(&r.log10_genotypes),
        r.pl.iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        r.genotype
            .map_or("./.".to_string(), |g| format!("{}/{}", g[0], g[1]))
    )
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin only".into());
    }
    let mut s = String::new();
    io::stdin().take(1024 * 1024 + 1).read_to_string(&mut s)?;
    if s.len() > 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut out = String::new();
    for (i, line) in s.lines().enumerate() {
        if i >= 10000 {
            return Err("profile budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 2 {
            return Err("groups/matrix required".into());
        }
        let groups = f[0]
            .split(',')
            .map(str::parse)
            .collect::<Result<Vec<u8>, _>>()?;
        let matrix = f[1]
            .split(';')
            .map(|r| {
                if r == "." {
                    Ok(vec![])
                } else {
                    r.split(',')
                        .map(str::parse)
                        .collect::<Result<Vec<f64>, _>>()
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        out.push_str(&formatted(&marginalize_and_genotype(&matrix, &groups)?));
        out.push('\n');
    }
    print!("{out}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
