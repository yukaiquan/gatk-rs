//! Command line of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs.
use crate::{Failure, options::boolean};
use gatk_rust::calling::combine::{self, CombineConfig};
use gatk_rust::calling::genotype::AfPriors;
use gatk_rust::calling::gvcf;
use gatk_rust::calling::hc::{self, HcConfig};
use gatk_rust::calling::io::Reference;
use gatk_rust::calling::joint::{self, JointConfig};
use std::path::PathBuf;

/// Accepted so that command lines written for versions up to 0.1.1 still run:
/// this was the switch from the early experimental modes, which are gone.
fn check_mode(v: &str) -> Result<(), Failure> {
    if v == "general" {
        return Ok(());
    }
    Err(Failure::cli(format!("--rust-mode: unknown mode {v}")))
}

fn parse_num<T: std::str::FromStr>(key: &str, v: &str) -> Result<T, Failure> {
    v.parse()
        .map_err(|_| Failure::cli(format!("{key}: invalid value {v}")))
}

/// Parse `contig`, `contig:start-end` or `contig:start` (1-based, inclusive).
fn parse_interval(reference: &Reference, s: &str) -> Result<(usize, i64, i64), Failure> {
    if let Some(t) = reference.tid(s) {
        return Ok((t, 0, reference.contigs[t].len));
    }
    let (name, range) = s
        .rsplit_once(':')
        .ok_or_else(|| Failure::cli(format!("-L {s}: unknown contig")))?;
    let tid = reference
        .tid(name)
        .ok_or_else(|| Failure::cli(format!("-L {s}: unknown contig {name}")))?;
    let len = reference.contigs[tid].len;
    let range = range.replace(',', "");
    let (a, b) = match range.split_once('-') {
        Some((a, b)) => (parse_num::<i64>("-L", a)?, parse_num::<i64>("-L", b)?),
        None => {
            let a = parse_num::<i64>("-L", &range)?;
            (a, a)
        }
    };
    if a < 1 || b < a || b > len {
        return Err(Failure::cli(format!(
            "-L {s}: interval outside contig (length {len})"
        )));
    }
    Ok((tid, a - 1, b))
}

pub fn haplotype_caller(args: &[String]) -> Result<(), Failure> {
    let mut cfg = HcConfig::default();
    let (mut r, mut i, mut o, mut erc) = (None, None, None, None);
    let mut intervals: Vec<String> = Vec::new();
    let mut k = 0;
    while k < args.len() {
        let key = args[k].as_str();
        let val = args
            .get(k + 1)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?
            .as_str();
        match key {
            "--rust-mode" => check_mode(val)?,
            "-R" | "--reference" => r = Some(PathBuf::from(val)),
            "-I" | "--input" => {
                if i.is_some() {
                    return Err(Failure::cli(
                        "HaplotypeCaller takes one -I, the reads of one sample",
                    ));
                }
                i = Some(PathBuf::from(val))
            }
            "-O" | "--output" => o = Some(PathBuf::from(val)),
            "-L" | "--intervals" => intervals.push(val.to_string()),
            "-ERC" | "--emit-ref-confidence" => erc = Some(val.to_string()),
            "-ploidy" | "--sample-ploidy" => cfg.ploidy = parse_num(key, val)?,
            "--threads" | "--rust-threads" | "--native-pair-hmm-threads" => {
                cfg.threads = parse_num(key, val)?
            }
            "--minimum-mapping-quality" | "-mmq" => cfg.min_mapq = parse_num(key, val)?,
            "--max-reads-per-alignment-start" => cfg.max_reads_per_start = parse_num(key, val)?,
            "--heterozygosity" => cfg.call.priors.snp_heterozygosity = parse_num(key, val)?,
            "--indel-heterozygosity" => cfg.call.priors.indel_heterozygosity = parse_num(key, val)?,
            "--max-alternate-alleles" => cfg.call.max_alt_alleles = parse_num(key, val)?,
            "-OVI" | "--create-output-variant-index" => cfg.index = boolean(val)?,
            _ => {
                return Err(Failure::cli(format!("unsupported argument: {key}")));
            }
        }
        k += 2;
    }
    match erc.as_deref() {
        Some("GVCF") => {}
        Some("BP_RESOLUTION") => cfg.bp_resolution = true,
        _ => {
            return Err(Failure::cli(
                "HaplotypeCaller requires -ERC GVCF or -ERC BP_RESOLUTION",
            ));
        }
    }
    if !(1..=20).contains(&cfg.ploidy) {
        return Err(Failure::cli("-ploidy must be between 1 and 20"));
    }
    cfg.call.ploidy = cfg.ploidy;
    let r = r.ok_or_else(|| Failure::cli("missing -R"))?;
    let i = i.ok_or_else(|| Failure::cli("missing -I"))?;
    let o = o.ok_or_else(|| Failure::cli("missing -O"))?;
    if !intervals.is_empty() {
        let reference = Reference::open(&r).map_err(|e| Failure::cli(e.to_string()))?;
        let mut v = Vec::new();
        for s in &intervals {
            v.push(parse_interval(&reference, s)?);
        }
        v.sort();
        cfg.intervals = Some(gvcf::merge_intervals(&v));
    }
    let command = format!("HaplotypeCaller {}", args.join(" "));
    hc::run(&r, &i, &o, &cfg, &command).map_err(|e| Failure::cli(e.to_string()))
}

pub fn combine_gvcfs(args: &[String]) -> Result<(), Failure> {
    let (mut r, mut o) = (None, None);
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut threads = 1usize;
    let mut index = true;
    let mut intervals: Vec<String> = Vec::new();
    let mut k = 0;
    while k < args.len() {
        let key = args[k].as_str();
        let val = args
            .get(k + 1)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?
            .as_str();
        match key {
            "--rust-mode" => check_mode(val)?,
            "-R" | "--reference" => r = Some(PathBuf::from(val)),
            "-V" | "--variant" => {
                let lower = val.to_ascii_lowercase();
                if lower.ends_with(".list") || lower.ends_with(".args") {
                    inputs.extend(
                        combine::input_list(std::path::Path::new(val))
                            .map_err(|e| Failure::cli(e.to_string()))?,
                    );
                } else {
                    inputs.push(PathBuf::from(val));
                }
            }
            "-O" | "--output" => o = Some(PathBuf::from(val)),
            "-L" | "--intervals" => intervals.push(val.to_string()),
            "--threads" | "--rust-threads" => threads = parse_num(key, val)?,
            "-OVI" | "--create-output-variant-index" => index = boolean(val)?,
            _ => {
                return Err(Failure::cli(format!("unsupported argument: {key}")));
            }
        }
        k += 2;
    }
    let r = r.ok_or_else(|| Failure::cli("missing -R"))?;
    let o = o.ok_or_else(|| Failure::cli("missing -O"))?;
    if inputs.is_empty() {
        return Err(Failure::cli("missing -V"));
    }
    let intervals = if intervals.is_empty() {
        None
    } else {
        let reference = Reference::open(&r).map_err(|e| Failure::cli(e.to_string()))?;
        let mut v = Vec::new();
        for s in &intervals {
            v.push(parse_interval(&reference, s)?);
        }
        v.sort();
        Some(v)
    };
    let cfg = CombineConfig {
        reference: r,
        inputs,
        output: o,
        intervals,
        threads,
        index,
    };
    let command = format!("CombineGVCFs {}", args.join(" "));
    combine::run(&cfg, &command).map_err(|e| Failure::cli(e.to_string()))
}

pub fn genotype_gvcfs(args: &[String]) -> Result<(), Failure> {
    let (mut r, mut v, mut o) = (None, None, None);
    let mut intervals: Vec<String> = Vec::new();
    let mut call_conf = 30.0;
    let mut max_alt = 6usize;
    let mut priors = AfPriors::default();
    let mut threads = 1usize;
    let mut index = true;
    let mut k = 0;
    while k < args.len() {
        let key = args[k].as_str();
        let val = args
            .get(k + 1)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?
            .as_str();
        match key {
            "--rust-mode" => check_mode(val)?,
            "-R" | "--reference" => r = Some(PathBuf::from(val)),
            "-V" | "--variant" => {
                if v.is_some() {
                    return Err(Failure::cli(
                        "GenotypeGVCFs takes one -V; combine inputs with CombineGVCFs first",
                    ));
                }
                v = Some(PathBuf::from(val));
            }
            "-O" | "--output" => o = Some(PathBuf::from(val)),
            "-L" | "--intervals" => intervals.push(val.to_string()),
            "-stand-call-conf" | "--standard-min-confidence-threshold-for-calling" => {
                call_conf = parse_num(key, val)?
            }
            "--max-alternate-alleles" => max_alt = parse_num(key, val)?,
            "--heterozygosity" => priors.snp_heterozygosity = parse_num(key, val)?,
            "--indel-heterozygosity" => priors.indel_heterozygosity = parse_num(key, val)?,
            "--heterozygosity-stdev" => priors.heterozygosity_sd = parse_num(key, val)?,
            "--threads" | "--rust-threads" => threads = parse_num(key, val)?,
            "-OVI" | "--create-output-variant-index" => index = boolean(val)?,
            _ => {
                return Err(Failure::cli(format!("unsupported argument: {key}")));
            }
        }
        k += 2;
    }
    let r = r.ok_or_else(|| Failure::cli("missing -R"))?;
    let v = v.ok_or_else(|| Failure::cli("missing -V"))?;
    let o = o.ok_or_else(|| Failure::cli("missing -O"))?;
    if max_alt == 0 {
        return Err(Failure::cli("--max-alternate-alleles must be at least 1"));
    }
    let intervals = if intervals.is_empty() {
        None
    } else {
        let reference = Reference::open(&r).map_err(|e| Failure::cli(e.to_string()))?;
        let mut iv = Vec::new();
        for s in &intervals {
            iv.push(parse_interval(&reference, s)?);
        }
        iv.sort();
        Some(iv)
    };
    let cfg = JointConfig {
        reference: r,
        input: v,
        output: o,
        intervals,
        call_conf,
        max_alt_alleles: max_alt,
        priors,
        threads,
        index,
    };
    let command = format!("GenotypeGVCFs {}", args.join(" "));
    joint::run(&cfg, &command).map_err(|e| Failure::cli(e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn message(run: fn(&[String]) -> Result<(), Failure>, args: &[&str]) -> String {
        let args: Vec<String> = args.iter().map(|a| a.to_string()).collect();
        run(&args).unwrap_err().message
    }

    #[test]
    fn mode_option_is_optional() {
        for run in [haplotype_caller, combine_gvcfs, genotype_gvcfs] {
            let without = message(run, &["-O", "out"]);
            assert_eq!(
                message(run, &["--rust-mode", "general", "-O", "out"]),
                without
            );
            assert!(!without.contains("rust-mode"));
            assert!(message(run, &["--rust-mode", "strict"]).contains("unknown mode strict"));
        }
    }

    #[test]
    fn unknown_options_stop() {
        for run in [haplotype_caller, combine_gvcfs, genotype_gvcfs] {
            let text = message(run, &["--rust-experimental", "true"]);
            assert_eq!(text, "unsupported argument: --rust-experimental");
        }
    }
}
