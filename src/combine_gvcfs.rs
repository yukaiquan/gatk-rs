//! Explicit experimental contract over the existing validated native merger.
#[allow(dead_code)]
#[path = "../examples/native_combine_gvcfs_dev.rs"]
pub(crate) mod native;
use crate::Failure;
use std::{fs, path::Path};
const HELP: &str = "EXPERIMENTAL: not general GATK CombineGVCFs compatibility.\nUsage: gatkrs CombineGVCFs --rust-experimental true -R REF.fa -V A.g.vcf -V B.g.vcf -O NEW.g.vcf --create-output-variant-index false\nExplicit --rust-distinct-snp true: two samples with different ALT alleles at one SNP, full/one-ALT retention or validated empty final VCF; plain input only, separate profile. See docs/CORE-DISTINCT-SNP.md. Explicit --rust-single-deletion true: separate two-sample single-contributor single-base deletion with a validated adjacent interior star; plain input only, no other profiles. See docs/CORE-DELETION.md. Explicit --rust-single-insertion true: two original plain gVCFs, one or two heterozygous contributors, one isolated nonrepeat-anchor single-base insertion, plain merged output only; no other profiles or compression. See docs/COMBINE-INSERTION.md. Default: pinned original single-sample producer schema; --rust-input-mode rust-pair selects the separately validated Rust SNP/reference pair. Requires two samples, one heterozygous SNP contributor and one reference track. Input: plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs); output plain or standard BGZF .g.vcf.gz, bounded inputs, no overwrite, no indexes. Explicit --rust-region-input true: pinned original bcftools single-window plain inputs, indexed reference <=4096 bases, bounded five-row merge. Explicit --rust-three-sample true: three original plain inputs, one shared biallelic SNP, one or two heterozygous contributors, reference-only remaining sample(s); merge only. Explicit --rust-cohort-size 4 or 5 uses the same bounded single-SNP original input axis with BGZF/TBI or explicit CSI input and optional BGZF output; see docs/CORE-FOUR-FIVE-SAMPLES.md. Explicit --rust-output-bundle CSI with --rust-region-input true or --rust-cohort-size 4/5 publishes merged.g.vcf.gz and its CSI in a NEW Linux directory given by -O; omit --create-output-variant-index. Region input remains plain original files; four/five input keeps its existing plain/BGZF TBI or explicit CSI contract. Three-sample and rust-pair bundles remain unsupported. See docs/COMBINE-COHORT-CSI-BUNDLE.md and docs/COMBINE-REGION-CSI-BUNDLE.md. See docs/COMBINE-THREE-SAMPLE.md and docs/COMBINE-REGION-INPUT.md and docs/COMBINE-EXPERIMENTAL.md.";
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
    let mut distinct = false;
    let mut insertion = false;
    let mut deletion = false;
    let mut reference = None;
    let mut output = None;
    let mut variants = Vec::new();
    let mut experimental = false;
    let mut no_index = false;
    let mut csi = false;
    let mut region = false;
    let mut output_bundle = false;
    let mut three = false;
    let mut cohort_size = None;
    let mut input_mode = None;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        if !matches!(
            arg.as_str(),
            "-R" | "-V"
                | "-O"
                | "--rust-distinct-snp"
                | "--rust-single-deletion"
                | "--rust-single-insertion"
                | "--rust-experimental"
                | "--create-output-variant-index"
                | "--rust-input-mode"
                | "--rust-index-format"
                | "--rust-region-input"
                | "--rust-output-bundle"
                | "--rust-three-sample"
                | "--rust-cohort-size"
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
            "--rust-distinct-snp" if !distinct && value == "true" => distinct = true,
            "--rust-single-deletion" if !deletion && value == "true" => deletion = true,
            "--rust-single-insertion" if !insertion && value == "true" => insertion = true,
            "--rust-cohort-size"
                if cohort_size.is_none() && matches!(value.as_str(), "4" | "5") =>
            {
                cohort_size = Some(if value == "4" { 4 } else { 5 })
            }
            "--rust-output-bundle" if !output_bundle && value == "CSI" => output_bundle = true,
            "--rust-three-sample" if !three && value == "true" => three = true,
            "--rust-region-input" if !region && value == "true" => region = true,
            "--rust-index-format" if !csi && value == "CSI" => csi = true,
            "--rust-input-mode" if input_mode.is_none() && value == "rust-pair" => {
                input_mode = Some(value)
            }
            "-R" if reference.is_none() => reference = Some(value),
            "-O" if output.is_none() => output = Some(value),
            "-V" if variants.len() < 5 => variants.push(value),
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
        || (no_index == output_bundle)
        || variants.len() != cohort_size.unwrap_or(if three { 3 } else { 2 })
        || (three && cohort_size.is_some())
        || (!output_bundle && !gvcf(output) && !output.ends_with(".g.vcf.gz"))
        || variants
            .iter()
            .any(|s| !gvcf(s) && !s.ends_with(".g.vcf.gz"))
    {
        return Err(Failure::cli(HELP));
    }
    if (distinct && (insertion || deletion)) || (insertion && deletion) {
        return Err(Failure::cli(
            "distinct-SNP, insertion and deletion profiles are mutually exclusive",
        ));
    }
    if (insertion || deletion || distinct)
        && (region
            || csi
            || input_mode.is_some()
            || three
            || cohort_size.is_some()
            || output_bundle
            || output.ends_with(".gz")
            || variants.iter().any(|v| v.ends_with(".gz")))
    {
        return Err(Failure::cli(
            "selected isolated-variant profile requires exactly two original plain gVCFs and plain merged output; no other profile or index option",
        ));
    }
    if output_bundle && ((!region && cohort_size.is_none()) || three || input_mode.is_some()) {
        return Err(Failure::cli(
            "Combine CSI bundle requires the validated original region or explicit four/five-sample profile",
        ));
    }
    if three
        && (region
            || csi
            || input_mode.is_some()
            || output.ends_with(".gz")
            || variants.iter().any(|v| v.ends_with(".gz")))
    {
        return Err(Failure::cli(
            "three-sample mode requires plain original inputs/output; no other profile options",
        ));
    }
    if cohort_size.is_some() && (region || input_mode.is_some()) {
        return Err(Failure::cli(
            "cohort transport cannot combine region or rust-pair profiles",
        ));
    }
    execute(
        reference,
        &variants,
        output,
        input_mode.is_some(),
        csi,
        region,
        three,
        cohort_size,
        output_bundle,
        insertion,
        deletion,
        distinct,
    )
    .map_err(|e| Failure::from(e.to_string()))
}
#[allow(clippy::too_many_arguments)]
fn execute(
    reference: &str,
    inputs: &[&String],
    output: &str,
    rust_pair: bool,
    csi: bool,
    region: bool,
    three: bool,
    cohort_size: Option<usize>,
    output_bundle: bool,
    insertion: bool,
    deletion: bool,
    distinct: bool,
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
            || (!output_bundle && output.ends_with(".gz")))
    {
        return Err("region profile requires original plain gVCF inputs/output".into());
    }
    let mut indexed_reference = if region {
        let indexed = crate::core_reference::BoundedReference::open(Path::new(reference))?;
        if indexed.length() > 4096 {
            return Err("region reference limit 4096".into());
        }
        indexed.require_acgt()?;
        Some(indexed)
    } else {
        None
    };
    let reference = if region {
        String::new()
    } else {
        native::read_small(Path::new(reference))?
    };
    let a = crate::core_gvcf_input::read(Path::new(inputs[0]), csi)?;
    let b = crate::core_gvcf_input::read(Path::new(inputs[1]), csi)?;
    let extra: Vec<String> = inputs
        .iter()
        .skip(2)
        .map(|s| crate::core_gvcf_input::read(Path::new(s), csi))
        .collect::<Result<_, _>>()?;
    let cohort = three || cohort_size.is_some();
    // Restrict this public experiment further than the existing merge component.
    let events: Vec<_> = [&a, &b]
        .into_iter()
        .chain(extra.iter())
        .flat_map(|s| s.lines())
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    let count_ok = if distinct {
        events.len() == 2
    } else if cohort || insertion {
        (1..=2).contains(&events.len())
    } else {
        events.len() == 1
    };
    if !count_ok
        || events
            .iter()
            .any(|e| e.split('\t').nth(9).and_then(|s| s.split(':').next()) != Some("0/1"))
    {
        return Err("experimental contributor count or heterozygous genotype contract".into());
    }
    let merged = if distinct {
        let result = native::merge_distinct(&reference, &a, &b)?;
        crate::genotype_gvcfs::validate_distinct_merge(&reference, &result)?;
        result
    } else if deletion {
        let result = native::merge_deletion(&reference, &a, &b)?;
        crate::genotype_gvcfs::validate_deletion_merge(&reference, &result)?;
        result
    } else if insertion {
        let result = native::merge_insertion(&reference, &a, &b)?;
        crate::genotype_gvcfs::validate_insertion_merge(&reference, &result)?;
        result
    } else if cohort_size.is_some() {
        let refs: Vec<_> = [&a, &b]
            .into_iter()
            .chain(extra.iter())
            .map(String::as_str)
            .collect();
        native::merge_cohort(&reference, &refs)?
    } else if three {
        native::merge_three(
            &reference,
            [
                &a,
                &b,
                extra.first().map(String::as_str).ok_or("third source")?,
            ],
        )?
    } else if region {
        let indexed = indexed_reference
            .as_mut()
            .ok_or("indexed reference required")?;
        let contig = indexed.contig().to_owned();
        native::merge_region_indexed(
            &contig,
            indexed.length(),
            &mut |pos| indexed.base(pos),
            &a,
            &b,
        )?
    } else if rust_pair {
        native::merge_rust_pair(&reference, &a, &b)?
    } else {
        native::merge(&reference, &a, &b)?
    };
    if cohort {
        // This entry does not admit missing or zero-depth evidence at the SNP.
        let sites: Vec<_> = merged
            .lines()
            .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
            .collect();
        if sites.len() != 1 {
            return Err("three-sample single SNP required".into());
        }
        let fields: Vec<_> = sites[0].split('\t').collect();
        let keys: Vec<_> = fields[8].split(':').collect();
        let dp = keys.iter().position(|k| *k == "DP").ok_or("DP required")?;
        if fields[9..].iter().any(|s| {
            s.split(':')
                .nth(dp)
                .and_then(|v| v.parse::<u32>().ok())
                .is_none_or(|v| v == 0)
        }) {
            return Err("three-sample positive SNP depth required".into());
        }
    }
    if output_bundle {
        crate::core_gvcf_output::publish_merged_csi_bundle(Path::new(output), &merged)?;
    } else if output.ends_with(".g.vcf.gz") {
        crate::core_gvcf_output::publish(Path::new(output), &merged, true)?;
    } else {
        gatk_rust::output_pair::write_new_file(Path::new(output), merged.as_bytes())?;
    }
    Ok(())
}
