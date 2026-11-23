//! Synthetic-only one-SNP joint workflow; Java is never a runtime dependency.
#[allow(dead_code)]
#[path = "combine_gvcfs_dev.rs"]
mod combine;
#[allow(dead_code)]
#[path = "joint_genotype_projection_dev.rs"]
mod projection;
#[path = "../joint-oracle/site-qual/model.rs"]
mod quality;
use gatk_rust::output_pair::write_new_file;
use std::{collections::BTreeMap, fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn joint(merged: &str) -> Result<String> {
    // Only the existing merge() validator can supply this canonical intermediate.
    let header = merged
        .lines()
        .find(|l| l.starts_with("#CHROM\t"))
        .ok_or("missing header")?;
    let names: Vec<_> = header.split('\t').skip(9).collect();
    if names.len() != 2 {
        return Err("requires two samples".into());
    }
    let rows: Vec<_> = merged
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    let variants: Vec<_> = rows.iter().filter(|f| f[4] != "<NON_REF>").collect();
    if variants.len() != 1 {
        return Err("exactly one real SNP required".into());
    }
    let f = variants[0];
    let alt = f[4].strip_suffix(",<NON_REF>").ok_or("unsupported ALT")?;
    let keys: Vec<_> = f[8].split(':').collect();
    let samples: Vec<BTreeMap<_, _>> = f[9..]
        .iter()
        .map(|s| keys.iter().copied().zip(s.split(':')).collect())
        .collect();
    let mut evidence = [quality::Evidence::Missing, quality::Evidence::Missing];
    let mut total_depth = 0_u32;
    for (i, s) in samples.iter().enumerate() {
        if let Some(pl) = s.get("PL").filter(|p| **p != ".") {
            let depth: u32 = s.get("DP").ok_or("PL requires DP")?.parse()?;
            let pl: [u32; 6] = pl
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "six likelihoods required")?;
            evidence[i] = quality::Evidence::Present { depth, pl };
            total_depth = total_depth.checked_add(depth).ok_or("depth overflow")?;
        }
    }
    // Infer site before projection; DP0 is NOT missing and flat PL is not removed.
    let q = quality::calculate(&evidence)?;
    let _convergence_iterations = q.iterations;
    let mut values = Vec::new();
    let (mut ac, mut an) = (0, 0);
    for sample in &samples {
        let args: Vec<String> = ["DP", "GQ", "MIN_DP", "PL", "AD"]
            .iter()
            .map(|k| sample.get(k).copied().unwrap_or(".").to_string())
            .collect();
        let text = projection::project_fields(&args)?;
        let p: Vec<_> = text.split('\t').collect();
        match p[0] {
            "0/0" => an += 2,
            "0/1" => {
                an += 2;
                ac += 1;
            }
            "1/1" => {
                an += 2;
                ac += 2;
            }
            "./." => (),
            _ => return Err("unsupported genotype".into()),
        }
        values.push(if p[1] == "." {
            "./.".to_string()
        } else {
            format!("{}:{}:{}:{}:{}", p[0], p[4], p[1], p[2], p[3])
        });
    }
    let contig = merged
        .lines()
        .find(|l| l.starts_with("##contig="))
        .ok_or("missing contig")?;
    let mut output =
        format!("##fileformat=VCFv4.2\n##source=gatk-rust-bounded-joint-dev\n{contig}\n");
    output.push_str("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in called genotypes\">\n##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total called alleles\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Input depth at the site\">\n");
    for line in merged
        .lines()
        .filter(|l| l.starts_with("##FORMAT=") && !l.starts_with("##FORMAT=<ID=MIN_DP,"))
    {
        output.push_str(line);
        output.push('\n');
    }
    output.push_str(header);
    output.push('\n');
    // Restricted, fixed-default threshold; low-confidence result is header-only.
    if q.qual >= 30.0 && q.snp_qual >= 30.0 {
        output.push_str(&format!("{}\t{}\t.\t{}\t{}\t{:.2}\t.\tAC={ac};AN={an};DP={total_depth}\tGT:AD:DP:GQ:PL\t{}\t{}\n",f[0],f[1],f[3],alt,q.qual,values[0],values[1]));
    }
    Ok(output)
}
fn run() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, o] = args.as_slice() else {
        return Err("usage: bounded_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf".into());
    };
    let dest = Path::new(o);
    let name = dest
        .file_name()
        .and_then(|x| x.to_str())
        .ok_or("invalid output path")?;
    let stem = name
        .strip_suffix(".vcf")
        .filter(|s| !s.trim().is_empty())
        .ok_or("plain .vcf required")?;
    if stem.ends_with(".g") || stem.ends_with(".gvcf") {
        return Err("gVCF output unsupported".into());
    }
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = dest.as_os_str().to_os_string();
        p.push(suffix);
        match fs::symlink_metadata(Path::new(&p)) {
            Ok(_) => return Err("existing output index sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    let merged = combine::merge(
        &combine::read_small(Path::new(r))?,
        &combine::read_small(Path::new(a))?,
        &combine::read_small(Path::new(b))?,
    )?;
    let output = joint(&merged)?;
    write_new_file(dest, output.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("bounded_joint_dev: {e}");
        std::process::exit(2);
    }
}
