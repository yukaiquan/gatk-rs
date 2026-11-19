//! One comma-separated log10 likelihood vector per line; PLs and activity out.
use gatk_rust::activity_posterior::from_snp_likelihoods;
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
    let mut output = String::new();
    for (i, line) in input.lines().enumerate() {
        if i >= 100000 {
            return Err("locus budget".into());
        }
        let gl: Vec<f64> = line.split(',').map(str::parse).collect::<Result<_, _>>()?;
        let r = from_snp_likelihoods(&gl)?;
        output.push_str(&format!(
            "{}\t{:.17e}\n",
            r.pls
                .iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(","),
            r.probability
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
