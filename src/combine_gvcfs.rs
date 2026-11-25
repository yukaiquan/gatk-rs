//! Explicit experimental contract over the existing validated native merger.
#[allow(dead_code)]
#[path = "../examples/native_combine_gvcfs_dev.rs"]
pub(crate) mod native;
use crate::Failure;
use std::{fs, path::Path};
const HELP: &str = "EXPERIMENTAL: not general GATK CombineGVCFs compatibility.\nUsage: gatkrs CombineGVCFs --rust-experimental true -R REF.fa -V A.g.vcf -V B.g.vcf -O NEW.g.vcf --create-output-variant-index false\nDefault: pinned original single-sample producer schema; --rust-input-mode rust-pair selects the separately validated Rust SNP/reference pair. Requires two samples, one heterozygous SNP contributor and one reference track. Input: plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs); output plain or standard BGZF .g.vcf.gz, bounded inputs, no overwrite, no indexes. Explicit --rust-region-input true: pinned original bcftools single-window plain inputs, indexed reference <=4096 bases, bounded five-row merge. See docs/COMBINE-REGION-INPUT.md and docs/COMBINE-EXPERIMENTAL.md.";
fn gvcf(s: &str) -> bool {
    Path::new(s)
        .file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|n| {
            [".g.vcf", ".gvcf"].iter().any(|suffix| {
                n.strip_suffix(suffix)
                    .is_some_and(|stem| !stem.trim().is_empty())
            })
        })
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    let mut reference = None;
    let mut output = None;
    let mut variants = Vec::new();
    let mut experimental = false;
    let mut no_index = false;
    let mut csi = false;
    let mut region = false;
    let mut input_mode = None;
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
                | "--rust-region-input"
        ) {
            return Err(Failure::cli(format!(
                "unsupported CombineGVCFs argument: {arg}"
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
            "--rust-region-input" if !region && value == "true" => region = true,
            "--rust-index-format" if !csi && value == "CSI" => csi = true,
            "--rust-input-mode" if input_mode.is_none() && value == "rust-pair" => {
                input_mode = Some(value)
            }
            "-R" if reference.is_none() => reference = Some(value),
            "-O" if output.is_none() => output = Some(value),
            "-V" if variants.len() < 2 => variants.push(value),
            "--rust-experimental" if !experimental && value == "true" => experimental = true,
            "--create-output-variant-index" if !no_index && value == "false" => no_index = true,
            _ => {
                return Err(Failure::cli(
                    "duplicate, excess or unsupported option value",
                ));
            }
        }
    }
    let (Some(reference), Some(output)) = (reference, output) else {
        return Err(Failure::cli(HELP));
    };
    if !experimental
        || !no_index
        || variants.len() != 2
        || (!gvcf(output) && !output.ends_with(".g.vcf.gz"))
        || variants
            .iter()
            .any(|s| !gvcf(s) && !s.ends_with(".g.vcf.gz"))
    {
        return Err(Failure::cli(HELP));
    }
    execute(
        reference,
        &variants,
        output,
        input_mode.is_some(),
        csi,
        region,
    )
    .map_err(|e| Failure::from(e.to_string()))
}
fn execute(
    reference: &str,
    inputs: &[&String],
    output: &str,
    rust_pair: bool,
    csi: bool,
    region: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        match fs::symlink_metadata(format!("{output}{suffix}")) {
            Ok(_) => return Err("existing output or index sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    if region
        && (csi
            || rust_pair
            || inputs.iter().any(|s| s.ends_with(".gz"))
            || output.ends_with(".gz"))
    {
        return Err("region profile requires original plain gVCF inputs/output".into());
    }
    let reference = if region {
        let mut indexed = crate::core_reference::BoundedReference::open(Path::new(reference))?;
        if indexed.length() > 4096 {
            return Err("region reference limit 4096".into());
        }
        let mut text = format!(">{}\n", indexed.contig());
        for position in 1..=indexed.length() {
            text.push(indexed.base(position)? as char);
        }
        text.push('\n');
        text
    } else {
        native::read_small(Path::new(reference))?
    };
    let a = crate::core_gvcf_input::read(Path::new(inputs[0]), csi)?;
    let b = crate::core_gvcf_input::read(Path::new(inputs[1]), csi)?;
    // Restrict this public experiment further than the existing merge component.
    let events: Vec<_> = [&a, &b]
        .into_iter()
        .flat_map(|s| s.lines())
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    if events.len() != 1
        || events[0]
            .split('\t')
            .nth(9)
            .and_then(|s| s.split(':').next())
            != Some("0/1")
    {
        return Err(
            "experimental contract requires exactly one heterozygous SNP contributor".into(),
        );
    }
    let merged = if region {
        native::merge_region(&reference, &a, &b)?
    } else if rust_pair {
        native::merge_rust_pair(&reference, &a, &b)?
    } else {
        native::merge(&reference, &a, &b)?
    };
    if output.ends_with(".g.vcf.gz") {
        crate::core_gvcf_output::publish(Path::new(output), &merged, true)?;
    } else {
        gatk_rust::output_pair::write_new_file(Path::new(output), merged.as_bytes())?;
    }
    Ok(())
}
