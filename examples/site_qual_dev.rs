//! Independent posterior diagnostic only; not GenotypeGVCFs or a VCF writer.
#[path = "../joint-oracle/site-qual/model.rs"]
mod model;
fn evidence(s: &str) -> Result<model::Evidence, String> {
    if s == "missing" {
        return Ok(model::Evidence::Missing);
    }
    let (dp, pl) = s
        .split_once(':')
        .ok_or("expected DP:PL0,...,PL5 or missing")?;
    let depth = dp.parse().map_err(|_| "invalid depth")?;
    let values = pl
        .split(',')
        .map(str::parse::<u32>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "invalid PL")?;
    let pl = values
        .try_into()
        .map_err(|_| "exactly six PL values required")?;
    Ok(model::Evidence::Present { depth, pl })
}
fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1).collect::<Vec<_>>();
    let mle = args.first().is_some_and(|x| x == "--mle");
    if mle {
        args.remove(0);
    }
    let [a, b] = args.as_slice() else {
        return Err("usage: site_qual_dev [--mle] SAMPLE_A SAMPLE_B".into());
    };
    let p = model::calculate(&[evidence(a)?, evidence(b)?])?;
    if mle {
        println!("{}", p.mle_snp_count);
    } else {
        println!("{:.12}\t{:.12}\t{}", p.qual, p.snp_qual, p.iterations);
    }
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("site_qual_dev: {e}");
        std::process::exit(2);
    }
}
