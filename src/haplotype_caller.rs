//! Explicit bounded single/shared-SNP and reference-only experiments; no inference fallback.
use crate::Failure;
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{collections::BTreeMap, fs, path::Path};
const HELP: &str = "Explicit --rust-single-deletion true under --rust-experimental true selects the existing bounded diploid heterozygous, nonrepeat anchored 1bp deletion kernel; plain gVCF only, no reference-only or bundle combination. All evidence must span the event, be unpaired full M or internal 1D, and pass the kernel checks. No downstream overlap admission is implied. See docs/DIPLOID-OVERLAP-CALLER.md.\nEXPERIMENTAL, not general HaplotypeCaller.\nUsage: gatkrs HaplotypeCaller --rust-experimental true -R REF.fa -I READS.bam -L CONTIG:START-END -ERC GVCF -O NEW.g.vcf --create-output-variant-index false\nOpt-in: bounded unpaired single-sample isolated heterozygous SNP, or exactly two heterozygous biallelic SNPs in one joint assembly window with every retained read spanning both events, or two nonoverlapping active/padded windows with disjoint complete SNP evidence and per-read uniform Q39/Q40. Separated output uses its own development source. An unpaired single SNP with one disjoint exact-reference read cluster outside its active padding is also admitted under a distinct checked source, uniform Q39/Q40 and MAPQ60; see docs/CALLER-REMOTE-REFERENCE.md. Its downstream contract is limited to the separately validated three-sample remote-reference profile; see docs/GENOTYPE-REMOTE-REFERENCE.md. For separated-SNP, checked remote-reference SNP or explicit reference-only output only, replace --create-output-variant-index false with --rust-output-bundle CSI and use -O NEWDIR to atomically publish sample.g.vcf.gz and sample.g.vcf.gz.csi. Other Caller shapes remain plain-only. See docs/CALLER-SEPARATED-BUNDLE.md and docs/COHORT-NATIVE-CALLER-CHAIN.md for tested three-stage chains. See docs/SEPARATED-SNP-INSTALLED.md. Optional --rust-reference-only true selects the separate MAPQ60 forward/reverse exact-reference single-M block profile. The same experimental switch also admits a separately validated proper-FR, complete nonoverlapping single-M diploid single-SNP paired profile, with distinct source and plain output only; see docs/PAIRED-CALLER-INSTALLED.md. The same switch admits a separately validated homogeneous overlapping FR single-M diploid single-SNP profile (BQ20..40, complete mates, all evidence spanning the SNP), plain only with a distinct source; see docs/OVERLAP-CALLER-INSTALLED.md. No reference-only fallback, orphan/arbitrary or mixed-overlap paired reads, arbitrary multiple sites, indels without the separate single-deletion opt-in, ordinary VCF or other ploidies. See docs/SHARED-SNP-INSTALLED.md for tested shapes and limits.";
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    let mut options = BTreeMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        if !matches!(
            key.as_str(),
            "--rust-experimental"
                | "-R"
                | "-I"
                | "-L"
                | "-ERC"
                | "-O"
                | "--create-output-variant-index"
                | "--rust-reference-only"
                | "--rust-single-deletion"
                | "--rust-output-bundle"
        ) {
            return Err(Failure::cli(format!(
                "unsupported HaplotypeCaller argument: {key}"
            )));
        }
        let value = iter
            .next()
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        if value.starts_with('-') || options.insert(key.as_str(), value.as_str()).is_some() {
            return Err(Failure::cli("duplicate/missing option value"));
        }
    }
    if ["--rust-experimental", "-R", "-I", "-L", "-ERC", "-O"]
        .iter()
        .any(|k| !options.contains_key(k))
        || options
            .get("--rust-reference-only")
            .is_some_and(|v| *v != "true")
        || options
            .get("--rust-single-deletion")
            .is_some_and(|v| *v != "true")
        || (options.contains_key("--rust-single-deletion")
            && (options.contains_key("--rust-reference-only")
                || options.contains_key("--rust-output-bundle")))
        || options.get("--rust-experimental") != Some(&"true")
        || options.get("-ERC") != Some(&"GVCF")
        || match options.get("--rust-output-bundle") {
            None => options.get("--create-output-variant-index") != Some(&"false"),
            Some(&"CSI") => options.contains_key("--create-output-variant-index"),
            _ => true,
        }
    {
        return Err(Failure::cli(HELP));
    }
    execute(&options).map_err(|e| Failure::from(e.to_string()))
}
fn execute(o: &BTreeMap<&str, &str>) -> Result<(), Box<dyn std::error::Error>> {
    let dest = o["-O"];
    let bundle = o.get("--rust-output-bundle") == Some(&"CSI");
    if !bundle
        && !Path::new(dest)
            .file_name()
            .and_then(|s| s.to_str())
            .is_some_and(|s| {
                s.strip_suffix(".g.vcf")
                    .is_some_and(|s| !s.trim().is_empty())
            })
    {
        return Err("new plain .g.vcf required".into());
    }
    let (contig, range) = o["-L"]
        .split_once(':')
        .ok_or("one explicit interval required")?;
    let (start, end) = range.split_once('-').ok_or("explicit start-end required")?;
    if contig.is_empty()
        || !start.bytes().all(|b| b.is_ascii_digit())
        || !end.bytes().all(|b| b.is_ascii_digit())
    {
        return Err("one explicit interval required".into());
    }
    let (start, end) = (start.parse::<u32>()?, end.parse::<u32>()?);
    if start == 0 || end < start || end > 2000 {
        return Err("bounded interval required".into());
    }
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        match fs::symlink_metadata(format!("{dest}{suffix}")) {
            Ok(_) => return Err("existing output or sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    if o.get("--rust-reference-only") == Some(&"true") {
        let output = gatk_rust::reference_confidence_bam::call(
            Path::new(o["-I"]),
            Path::new(o["-R"]),
            contig,
            start as usize,
            end as usize,
            gatk_rust::reference_confidence_bam::OutputMode::Blocks,
        )?;
        publish(dest, &output, bundle)?;
        return Ok(());
    }
    let config = Config {
        bam: o["-I"].into(),
        fasta: o["-R"].into(),
        intervals: Some(o["-L"].into()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let output = if o.get("--rust-single-deletion") == Some(&"true") {
        gatk_rust::deletion_annotations_dev::call(&config)?
    } else {
        gatk_rust::isolated_snp_annotations::experimental_call(&config)?
    };
    publish(dest, &output, bundle)?;
    Ok(())
}

// Only text computed by the checked Caller paths reaches this transport adapter.
// No reference reopen or source relabeling is needed to publish the same bytes.
fn publish(dest: &str, output: &str, bundle: bool) -> Result<(), Box<dyn std::error::Error>> {
    if bundle {
        let sources: Vec<_> = output
            .lines()
            .filter(|l| l.starts_with("##source="))
            .collect();
        if sources != ["##source=gatk-rust-separated-snps-development"]
            && sources != ["##source=gatk-rust-reference-only-development"]
            && sources != ["##source=gatk-rust-snp-remote-reference-development-v1"]
        {
            return Err(
                "Caller CSI bundle supports only separated-SNP, checked remote-reference SNP or explicit reference-only output"
                    .into(),
            );
        }
        crate::core_gvcf_output::publish_computed_caller_bundle(Path::new(dest), output)?;
    } else {
        gatk_rust::output_pair::write_new_file(Path::new(dest), output.as_bytes())?;
    }
    Ok(())
}
