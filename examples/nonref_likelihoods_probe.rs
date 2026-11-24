//! Component TSV probe or isolated caller evidence probe; never emits a gVCF.
use gatk_rust::{
    bounded_caller::{
        self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
    },
    nonref_likelihoods::from_biallelic,
};
use std::io::{self, Read};
fn line(m: &[Vec<f64>; 2]) -> Result<String, Box<dyn std::error::Error>> {
    let x = from_biallelic(m)?;
    let numbers = |v: &Vec<f64>| {
        v.iter()
            .map(|n| format!("{n:.17e}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    Ok(format!(
        "{};{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        numbers(&m[0]),
        numbers(&m[1]),
        numbers(&x.nonref),
        x.pl.iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        x.genotype
            .map(|g| format!("{}/{}", g[0], g[1]))
            .unwrap_or("./.".into()),
        x.gq.min(99),
        x.ad.map(|a| format!("{},{},{}", a[0], a[1], a[2]))
            .unwrap_or(".".into()),
        x.evidence_count
    ))
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    let mut out = String::new();
    if a.is_empty() {
        let mut input = String::new();
        io::stdin()
            .lock()
            .take(4 * 1024 * 1024 + 1)
            .read_to_string(&mut input)?;
        if input.len() > 4 * 1024 * 1024 || input.lines().count() > 1024 {
            return Err("probe input budget".into());
        }
        for l in input.lines() {
            let rows: Vec<_> = l
                .split(';')
                .map(|r| {
                    r.split(',')
                        .map(str::parse::<f64>)
                        .collect::<Result<Vec<_>, _>>()
                })
                .collect::<Result<_, _>>()?;
            let m: [Vec<f64>; 2] = rows.try_into().map_err(|_| "two rows")?;
            out += &line(&m)?;
        }
    } else {
        if a.len() != 3 {
            return Err("BAM FASTA INTERVAL, or stdin two allele rows".into());
        }
        let config = Config {
            bam: a[0].clone().into(),
            fasta: a[1].clone().into(),
            intervals: Some(a[2].clone()),
            pcr_model: PcrModel::Conservative,
            evidence: EvidenceProfile::QuietInterval,
            read_access: ReadAccess::Scan,
            clipping: Clipping::DisjointIndel,
            inactive: InactivePolicy::CoveredReference,
        };
        let (output, sites) = bounded_caller::call_with_allele_evidence(&config)?;
        if sites.len() != 1 || sites[0].reference.len() != 1 || sites[0].alternate.len() != 1 {
            return Err("one isolated SNP required".into());
        }
        assert_eq!(output, bounded_caller::call(&config)?);
        out += &format!(
            "SITE\t{}\t{}\t{}\n",
            sites[0].position,
            String::from_utf8_lossy(&sites[0].reference),
            String::from_utf8_lossy(&sites[0].alternate)
        );
        out += &line(&sites[0].matrix)?;
    }
    print!("{out}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
