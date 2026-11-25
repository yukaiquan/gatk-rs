//! Explicit experiment over the already validated merged-input reader/model.
#[path = "../native-gvcf-oracle/merged_input.rs"]
mod input;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
use crate::{
    Failure,
    combine_gvcfs::native::{block, read_small, schema},
};
use std::{fs, path::Path};
const HELP: &str = "EXPERIMENTAL, not general GATK GenotypeGVCFs.\nUsage: gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa -V MERGED.g.vcf -O NEW.vcf --create-output-variant-index false\nTwo samples, one SNP, validated original/Rust merged schema only; local plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs) to new ordinary .vcf or standard BGZF .vcf.gz (not gVCF). Missing evidence is not zero. Explicit --rust-input-mode rust-pair accepts the strict native-producer pair merge schema. See docs/GENOTYPE-EXPERIMENTAL.md.";
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    let mut reference = None;
    let mut variant = None;
    let mut output = None;
    let mut experimental = false;
    let mut no_index = false;
    let mut csi = false;
    let mut rust_pair = false;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        if !matches!(
            arg.as_str(),
            "-R" | "-V"
                | "-O"
                | "--rust-experimental"
                | "--create-output-variant-index"
                | "--rust-input-mode"
                | "--rust-index-format"
        ) {
            return Err(Failure::cli(format!(
                "unsupported GenotypeGVCFs argument: {arg}"
            )));
        }
        let value = iter
            .next()
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        if value.starts_with('-') {
            return Err(Failure::cli(
                "missing value; dash-prefixed paths unsupported",
            ));
        }
        match arg.as_str() {
            "--rust-index-format" if !csi && value == "CSI" => csi = true,
            "--rust-input-mode" if !rust_pair && value == "rust-pair" => rust_pair = true,
            "-R" if reference.is_none() => reference = Some(value),
            "-V" if variant.is_none() => variant = Some(value),
            "-O" if output.is_none() => output = Some(value),
            "--rust-experimental" if !experimental && value == "true" => experimental = true,
            "--create-output-variant-index" if !no_index && value == "false" => no_index = true,
            _ => return Err(Failure::cli("duplicate or unsupported option value")),
        }
    }
    let (Some(reference), Some(variant), Some(output)) = (reference, variant, output) else {
        return Err(Failure::cli(HELP));
    };
    let valid_input = Path::new(variant)
        .file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|n| {
            [".g.vcf", ".gvcf", ".g.vcf.gz"].iter().any(|s| {
                n.strip_suffix(s)
                    .is_some_and(|stem| !stem.trim().is_empty())
            })
        });
    if !experimental || !no_index || !valid_input {
        return Err(Failure::cli(HELP));
    }
    execute(reference, variant, output, rust_pair, csi).map_err(|e| Failure::from(e.to_string()))
}
fn execute(
    reference: &str,
    variant: &str,
    output: &str,
    rust_pair: bool,
    csi: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    // Reject every existing directory entry, including dangling symlinks and hard
    // links to inputs, before reading. Publication checks again without replacing.
    match fs::symlink_metadata(output) {
        Ok(_) => return Err("existing output (including same-file aliases)".into()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }
    let reference = read_small(Path::new(reference))?;
    let merged = crate::core_gvcf_input::read(Path::new(variant), csi)?;
    // Select from explicit producer metadata, never try one parser after another.
    let original = merged
        .lines()
        .filter(|l| *l == "##source=CombineGVCFs")
        .count();
    let rust = merged
        .lines()
        .filter(|l| *l == "##source=gatk-rust-native-combine-dev")
        .count();
    let producer = if rust_pair {
        if (original, rust) != (0, 1) {
            return Err("explicit Rust-pair producer mismatch".into());
        }
        input::Producer::RustPair
    } else {
        match (original, rust) {
            (1, 0) => input::Producer::Original,
            (0, 1) => input::Producer::Rust,
            _ => return Err("missing, duplicate or ambiguous merged producer".into()),
        }
    };
    let checked = input::validate(&reference, &merged, producer)?;
    let result = if checked.zero_depth {
        joint::native_zero_depth_snp(&merged)?
    } else {
        joint::native_joint(&merged)?
    };
    if output.ends_with(".vcf.gz") {
        crate::core_gvcf_output::publish(Path::new(output), &result, false)
    } else {
        joint::publish(Path::new(output), &result)
    }
}
