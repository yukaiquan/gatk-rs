//! Developer TSV: reference/base-string/quality-list/ploidy/min-quality. Dot = empty evidence.
use gatk_rust::activity_evidence::snp_likelihoods;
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
    let mut count = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 10000 {
            return Err("locus budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 5 || f[0].len() != 1 {
            return Err("five columns and single reference base required".into());
        }
        let bases = if f[1] == "." {
            b"".as_slice()
        } else {
            f[1].as_bytes()
        };
        let q: Vec<u8> = if f[2] == "." {
            vec![]
        } else {
            f[2].split(',').map(str::parse).collect::<Result<_, _>>()?
        };
        count += bases.len();
        if count > 1000000 {
            return Err("batch depth budget".into());
        }
        let r = snp_likelihoods(f[0].as_bytes()[0], bases, &q, f[3].parse()?, f[4].parse()?)?;
        output.push_str(&format!(
            "{}\t{}\t{}\n",
            r.reference_depth,
            r.nonreference_depth,
            r.log10_likelihoods
                .iter()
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
