//! Prepared exact-match read diagnostic, not a gVCF producer or BAM caller.
use gatk_rust::reference_confidence::{
    ReferenceRead, reference_blocks, reference_sites, snps_flanking_sites,
};
use std::io::Read;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 4 && args.len() != 5 {
        return Err("reference-text reads.tsv start end [observed-position:alt,...]".into());
    }
    let mut reference = String::new();
    std::fs::File::open(&args[0])?
        .take(4098)
        .read_to_string(&mut reference)?;
    let mut text = String::new();
    std::fs::File::open(&args[1])?
        .take(1_000_001)
        .read_to_string(&mut text)?;
    if reference.len() > 4097 || text.len() > 1_000_000 {
        return Err("input bounds".into());
    }
    let reads: Result<Vec<_>, Box<dyn std::error::Error>> = text
        .lines()
        .map(|l| {
            let f: Vec<_> = l.split('\t').collect();
            if f.len() != 3 {
                return Err("read row".into());
            }
            Ok(ReferenceRead {
                start: f[0].parse()?,
                bases: f[1].as_bytes().to_vec(),
                qualities: f[2].split(',').map(str::parse).collect::<Result<_, _>>()?,
            })
        })
        .collect();
    let reads = reads?;
    let sites = if args.len() == 5 {
        let events = args[4]
            .split(',')
            .map(|x| {
                let (pos, alt) = x.split_once(':').ok_or("event syntax")?;
                if alt.len() != 1 {
                    return Err("one ALT base".into());
                }
                Ok((pos.parse::<usize>()?, alt.as_bytes()[0]))
            })
            .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
        snps_flanking_sites(
            reference.trim().as_bytes(),
            &reads,
            args[2].parse()?,
            args[3].parse()?,
            &events,
        )?
    } else {
        reference_sites(
            reference.trim().as_bytes(),
            &reads,
            args[2].parse()?,
            args[3].parse()?,
        )?
    };
    let blocks = reference_blocks(&sites)?;
    let mut output = String::new();
    for s in sites {
        output += &format!(
            "S\t{}\t{}\t{}\t{}\t{},{},{}\n",
            s.position,
            s.dp,
            s.informative_depth,
            s.gq.min(99),
            s.pl[0],
            s.pl[1],
            s.pl[2]
        );
    }
    for b in blocks {
        output += &format!(
            "B\t{}\t{}\t{}\t{}\t{}\t{},{},{}\n",
            b.start, b.end, b.dp, b.min_dp, b.gq, b.pl[0], b.pl[1], b.pl[2]
        );
    }
    print!("{output}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
