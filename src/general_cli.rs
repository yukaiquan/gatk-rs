//! Command-line front end for the general (`--rust-mode general`) pipeline.
use crate::Failure;
use gatk_rust::general::combine::{self, CombineConfig};
use gatk_rust::general::genotype::AfPriors;
use gatk_rust::general::gvcf;
use gatk_rust::general::hc::{self, HcConfig};
use gatk_rust::general::io::Reference;
use gatk_rust::general::joint::{self, JointConfig};
use std::path::PathBuf;

pub fn wants_general(args: &[String]) -> bool {
    args.windows(2)
        .any(|w| w[0] == "--rust-mode" && w[1] == "general")
}

const HC_HELP: &str = "gatkrs HaplotypeCaller --rust-mode general: general single-sample GVCF calling.\n\
Usage: gatkrs HaplotypeCaller --rust-mode general -R ref.fa -I sample.bam|sample.cram -O sample.g.vcf.gz -ERC GVCF|BP_RESOLUTION\n\
\x20 [-L contig[:start-end]]... [-ploidy N] [--threads N]\n\
\x20 [--minimum-mapping-quality 20] [--max-reads-per-alignment-start 50]\n\
\x20 [--heterozygosity 0.001] [--indel-heterozygosity 1.25e-4]\n\
Input: indexed BAM (.bai/.csi) or CRAM 3.0/3.1 (.crai) with one sample in its read groups;\n\
\x20 indexed FASTA (.fai), which must be the reference a CRAM was written against.\n\
Output: .g.vcf.gz with .tbi (or .csi for contigs >= 2^29), or plain .g.vcf.\n\
Follows GATK 4.7 HaplotypeCaller defaults; records identical to GATK 4.7.0.0 on the simulated test cohorts (see README).";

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
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{HC_HELP}");
        return Ok(());
    }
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
            "--rust-mode" => {}
            "-R" | "--reference" => r = Some(PathBuf::from(val)),
            "-I" | "--input" => {
                if i.is_some() {
                    return Err(Failure::cli("general mode takes one -I per sample"));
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
            "--create-output-variant-index" => {}
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported argument in general mode: {key}"
                )));
            }
        }
        k += 2;
    }
    match erc.as_deref() {
        Some("GVCF") => {}
        Some("BP_RESOLUTION") => cfg.bp_resolution = true,
        _ => {
            return Err(Failure::cli(
                "general mode requires -ERC GVCF or -ERC BP_RESOLUTION",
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

const COMBINE_HELP: &str = "gatkrs CombineGVCFs --rust-mode general: merge GVCFs into one multi-sample GVCF.\n\
Usage: gatkrs CombineGVCFs --rust-mode general -R ref.fa -V a.g.vcf.gz -V b.g.vcf.gz ... -O cohort.g.vcf.gz\n\
\x20 [-V inputs.list] [-L contig[:start-end]]... [--threads 1]\n\
Inputs: GVCFs from HaplotypeCaller -ERC GVCF (or earlier CombineGVCFs output), plain or bgzipped,\n\
\x20 sorted in reference order; a -V ending in .list or .args is a file with one path per line.\n\
Output: .g.vcf.gz with .tbi (or .csi), or plain .g.vcf. Samples are written in name order.\n\
Follows GATK 4.7 CombineGVCFs; records matched GATK on the simulated diploid and hexaploid cohorts.";

pub fn combine_gvcfs(args: &[String]) -> Result<(), Failure> {
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{COMBINE_HELP}");
        return Ok(());
    }
    let (mut r, mut o) = (None, None);
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut threads = 1usize;
    let mut intervals: Vec<String> = Vec::new();
    let mut k = 0;
    while k < args.len() {
        let key = args[k].as_str();
        let val = args
            .get(k + 1)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?
            .as_str();
        match key {
            "--rust-mode" => {}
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
            "--create-output-variant-index" => {}
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported argument in general mode: {key}"
                )));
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
    };
    let command = format!("CombineGVCFs {}", args.join(" "));
    combine::run(&cfg, &command).map_err(|e| Failure::cli(e.to_string()))
}

const GENOTYPE_HELP: &str = "gatkrs GenotypeGVCFs --rust-mode general: joint-genotype a multi-sample GVCF into a VCF.\n\
Usage: gatkrs GenotypeGVCFs --rust-mode general -R ref.fa -V cohort.g.vcf.gz -O cohort.vcf.gz\n\
\x20 [-L contig[:start-end]]... [-stand-call-conf 30] [--max-alternate-alleles 6]\n\
\x20 [--heterozygosity 0.001] [--indel-heterozygosity 1.25e-4] [--heterozygosity-stdev 0.01]\n\
\x20 [--threads 1]\n\
Input: one GVCF from CombineGVCFs (or a single-sample HaplotypeCaller GVCF), any ploidy.\n\
Output: .vcf.gz with .tbi (or .csi), or plain .vcf. Sites below -stand-call-conf are dropped.\n\
Follows GATK 4.7 GenotypeGVCFs; records identical to GATK 4.7.0.0 on the simulated test cohorts (see README).";

pub fn genotype_gvcfs(args: &[String]) -> Result<(), Failure> {
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{GENOTYPE_HELP}");
        return Ok(());
    }
    let (mut r, mut v, mut o) = (None, None, None);
    let mut intervals: Vec<String> = Vec::new();
    let mut call_conf = 30.0;
    let mut max_alt = 6usize;
    let mut priors = AfPriors::default();
    let mut threads = 1usize;
    let mut k = 0;
    while k < args.len() {
        let key = args[k].as_str();
        let val = args
            .get(k + 1)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?
            .as_str();
        match key {
            "--rust-mode" => {}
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
            "--create-output-variant-index" => {}
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported argument in general mode: {key}"
                )));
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
    };
    let command = format!("GenotypeGVCFs {}", args.join(" "));
    joint::run(&cfg, &command).map_err(|e| Failure::cli(e.to_string()))
}
