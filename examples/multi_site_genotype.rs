//! Explicit regional haplotypes and full likelihood matrix, not pileup genotyping.
use gatk_rust::{
    assembly_paths::{CandidatePath, prune_and_extract},
    multi_site::genotype_snps,
};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let annotations = args.iter().any(|x| x == "--annotations");
    let mixed = match args.as_slice() {
        [] => false,
        [x] if x == "--mixed-events" => true,
        [x, y] if x == "--mixed-events" && y == "--annotations" => true,
        _ => return Err("only --mixed-events supported".into()),
    };
    let mut input = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut input)?;
    if input.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    for (n, line) in input.lines().enumerate() {
        if n >= 1000 {
            return Err("profile budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 6 {
            return Err("contig/start/k/ref/comma haplotypes/semicolon matrix required".into());
        }
        let mut a = prune_and_extract(f[2].parse()?, f[3].as_bytes(), &[], 0)?;
        a.candidates = f[4]
            .split(',')
            .map(|s| CandidatePath {
                bases: s.as_bytes().to_vec(),
                score: 0.,
            })
            .collect();
        let matrix = f[5]
            .split(';')
            .map(|s| {
                s.split(',')
                    .map(str::parse)
                    .collect::<Result<Vec<f64>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let g = if mixed {
            gatk_rust::multi_site::genotype_mixed_sites(&a, &matrix, f[0], f[1].parse()?)?
        } else {
            genotype_snps(&a, &matrix, f[0], f[1].parse()?)?
        };
        let annotation_values = if annotations {
            g.iter()
                .map(|x| gatk_rust::diploid_genotyping::annotate_biallelic(&x.likelihoods))
                .collect::<Result<Vec<_>, _>>()?
        } else {
            vec![]
        };
        let sites: Vec<_> = g
            .iter()
            .map(|x| {
                let e = &x.event;
                let l = &x.likelihoods;
                format!(
                    "{},{},{},{},{}\t{}\t{}\t{}\t{}\t{}",
                    e.contig,
                    e.start,
                    e.end,
                    String::from_utf8_lossy(&e.reference),
                    String::from_utf8_lossy(&e.alternate),
                    x.haplotype_alleles
                        .iter()
                        .map(u8::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    l.allele_likelihoods
                        .iter()
                        .map(|r| r
                            .iter()
                            .map(|v| format!("{v:.17e}"))
                            .collect::<Vec<_>>()
                            .join(","))
                        .collect::<Vec<_>>()
                        .join(";"),
                    l.log10_genotypes
                        .iter()
                        .map(|v| format!("{v:.17e}"))
                        .collect::<Vec<_>>()
                        .join(","),
                    l.pl.iter()
                        .map(i32::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    l.genotype
                        .map_or("./.".to_owned(), |v| format!("{}/{}", v[0], v[1]))
                )
            })
            .collect();
        let sites: Vec<_> = sites
            .into_iter()
            .enumerate()
            .map(|(i, s)| {
                if !annotations {
                    return s;
                }
                let a = &annotation_values[i];
                format!(
                    "{}\t{}\t{}",
                    s,
                    a.gq,
                    a.allele_depths
                        .map_or(".".to_owned(), |d| format!("{},{}", d[0], d[1]))
                )
            })
            .collect();
        output.push_str(&sites.join("|"));
        output.push('\n');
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
