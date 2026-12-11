//! Compare computed mixed-ploidy transport with independently generated Broad rows.
//! Not a merger or joint genotyper: INFO, QUAL and final calls are not generated.
use gatk_rust::mixed_ploidy_input::{Sample, project};
use std::{collections::BTreeMap, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
struct Record {
    chrom: String,
    pos: u64,
    end: u64,
    reference: String,
    alts: Vec<String>,
    format: String,
    samples: Vec<String>,
}
fn read(path: &Path) -> Result<(Vec<String>, Vec<Record>)> {
    let data = std::fs::read_to_string(path)?;
    if data.len() > 1 << 20 {
        return Err("development input budget".into());
    }
    let mut names = None;
    let mut rows = Vec::new();
    for line in data.lines() {
        if line.starts_with("#CHROM\t") {
            if names.is_some() {
                return Err("duplicate header".into());
            }
            names = Some(
                line.split('\t')
                    .skip(9)
                    .map(str::to_owned)
                    .collect::<Vec<_>>(),
            );
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 9 + names.as_ref().ok_or("missing header")?.len() {
            return Err("sample width mismatch".into());
        }
        let pos: u64 = f[1].parse()?;
        let mut end = pos
            .checked_add(f[3].len() as u64)
            .and_then(|n| n.checked_sub(1))
            .ok_or("REF span overflow")?;
        let mut saw = false;
        for v in f[7].split(';') {
            if let Some(x) = v.strip_prefix("END=") {
                if saw {
                    return Err("duplicate END".into());
                }
                saw = true;
                end = x.parse()?;
            }
        }
        if end < pos {
            return Err("invalid END".into());
        }
        rows.push(Record {
            chrom: f[0].into(),
            pos,
            end,
            reference: f[3].into(),
            alts: f[4].split(',').map(str::to_owned).collect(),
            format: f[8].into(),
            samples: f[9..].iter().map(|x| (*x).into()).collect(),
        });
    }
    let names = names.ok_or("missing header")?;
    for (i, n) in names.iter().enumerate() {
        if n.is_empty() || names[..i].contains(n) {
            return Err("duplicate/empty sample".into());
        }
    }
    Ok((names, rows))
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() < 2 {
        return Err("MERGED.g.vcf CALLER.g.vcf...".into());
    }
    let mut sources = BTreeMap::new();
    for p in &a[1..] {
        let (names, rows) = read(Path::new(p))?;
        if names.len() != 1 || sources.insert(names[0].clone(), rows).is_some() {
            return Err("unique single-sample inputs required".into());
        }
    }
    let (names, merged) = read(Path::new(&a[0]))?;
    if names.len() != sources.len() {
        return Err("sample set mismatch".into());
    }
    let mut checks = 0;
    let mut values = 0;
    let mut stars = 0;
    for row in &merged {
        for (i, name) in names.iter().enumerate() {
            let records = sources.get(name).ok_or("unknown sample")?;
            let covering: Vec<_> = records
                .iter()
                .filter(|r| r.chrom == row.chrom && r.pos <= row.pos && r.end >= row.pos)
                .collect();
            let variant: Vec<_> = covering
                .iter()
                .copied()
                .filter(|r| r.alts.iter().any(|x| x != "<NON_REF>"))
                .collect();
            let source = if variant.len() == 1 {
                variant[0]
            } else if variant.is_empty() && covering.len() == 1 {
                covering[0]
            } else {
                return Err("ambiguous source coverage".into());
            };
            let sample = Sample::parse(&source.format, &source.samples[0], source.alts.len() + 1)?;
            let expected = Sample::parse(&row.format, &row.samples[i], row.alts.len() + 1)?;
            let nonref = source
                .alts
                .iter()
                .position(|s| s == "<NON_REF>")
                .ok_or("NON_REF required")?
                + 1;
            let mut map = vec![0];
            let mut ad_map = vec![Some(0)];
            for alt in &row.alts {
                let allele = if alt == "*" {
                    if source.pos < row.pos {
                        let del: Vec<_> = source
                            .alts
                            .iter()
                            .enumerate()
                            .filter(|(_, s)| {
                                s.len() == 1
                                    && source.reference.len() > 1
                                    && source.reference.starts_with(s.as_str())
                                    && row.pos - source.pos < source.reference.len() as u64
                            })
                            .collect();
                        if del.len() > 1 {
                            return Err("ambiguous deletion".into());
                        }
                        del.first().map(|(j, _)| j + 1)
                    } else {
                        None
                    }
                } else {
                    source.alts.iter().position(|s| s == alt).map(|j| j + 1)
                };
                if alt == "*" && allele.is_some() {
                    stars += 1;
                }
                map.push(allele.unwrap_or(nonref));
                ad_map.push(allele);
            }
            let got = project(
                sample.pl.as_deref(),
                sample.ploidy,
                source.alts.len() + 1,
                &map,
            )?;
            if got != expected.pl {
                return Err(format!("PL differs at {} sample {name}", row.pos).into());
            }
            let ad = sample.ad.as_ref().map(|x| {
                ad_map
                    .iter()
                    .map(|j| j.map(|n| x[n]).unwrap_or(0))
                    .collect::<Vec<_>>()
            });
            if ad != expected.ad
                || sample.ploidy != expected.ploidy
                || expected.gt.iter().any(Option::is_some)
            {
                return Err(
                    format!("AD/ploidy/combined GT differs at {} sample {name}", row.pos).into(),
                );
            }
            values += got.as_ref().map_or(0, Vec::len);
            checks += 1;
        }
    }
    println!(
        "{} merged records; {checks} sample GT-width/AD/PL comparisons; {values} computed PL values; {stars} deletion-span mappings. INFO/QUAL/final genotyping NOT covered.",
        merged.len()
    );
    Ok(())
}
