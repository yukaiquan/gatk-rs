//! Explicit experiment over the already validated merged-input reader/model.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct_model;
#[path = "../native-gvcf-oracle/merged_input.rs"]
pub(crate) mod input;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
use crate::{
    Failure,
    combine_gvcfs::native::{block, read_small, schema},
};
use std::{fs, path::Path};
const HELP: &str = "EXPERIMENTAL, not general GATK GenotypeGVCFs.\nExplicit --rust-check-csi-association true: requires --rust-index-format CSI and --rust-indexed-reference true, validated positive-depth two-sample region BGZF input only. Checks contig/bin/chunk geometry; same-layout substitutions may pass, not file identity. Default unchanged. See docs/GENOTYPE-CSI-ASSOCIATION.md.\nUsage: gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa -V MERGED.g.vcf -O NEW.vcf --create-output-variant-index false\nExplicit --rust-distinct-snp true: two samples with different ALT alleles at one SNP, full/one-ALT retention or validated empty final VCF; plain input only, separate profile. See docs/CORE-DISTINCT-SNP.md. Explicit --rust-single-deletion true: separate two-sample single-contributor single-base deletion with a validated adjacent interior star; plain input only, no other profiles. See docs/CORE-DELETION.md. Explicit --rust-single-insertion true: separate plain merged input, two samples, one or two heterozygous contributors, one nonrepeat anchored single-base insertion; ordinary .vcf or CSI bundle output only. No compressed input or other profile combination. See docs/GENOTYPE-INSERTION.md. Default: two samples, one SNP, validated original/Rust merged schema only; local plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs) to new ordinary .vcf or standard BGZF .vcf.gz (not gVCF). Missing evidence is not zero. Explicit --rust-input-mode rust-pair accepts the strict native-producer pair merge schema. Optional --rust-indexed-reference true: full FASTA/FAI/dictionary validation, then absolute REF fetch; one contig <=16384 bases; narrowly validated bcftools 1.21 single-window merged profile (see docs/GENOTYPE-REGION-INPUT.md). Explicit --rust-three-sample true: directly validate one original/native merged plain three-sample single-SNP gVCF, then genotype; see docs/GENOTYPE-THREE-SAMPLE.md. Explicit --rust-cohort-size 4 or 5 directly consumes bounded original/native merged single-SNP input, including BGZF with TBI or explicit CSI and optional BGZF output; see docs/CORE-FOUR-FIVE-SAMPLES.md. Explicit --rust-output-bundle CSI uses -O as a NEW Linux directory containing final.vcf.gz and final.vcf.gz.csi; omit --create-output-variant-index in this mode. Input --rust-index-format remains separate. Bundle supports the existing native two-sample, explicit three-sample and four/five-sample profiles; three-sample input remains plain only. See docs/GENOTYPE-EXPERIMENTAL.md.";
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    let mut distinct = false;
    let mut insertion = false;
    let mut deletion = false;
    let mut reference = None;
    let mut variant = None;
    let mut output = None;
    let mut experimental = false;
    let mut no_index = false;
    let mut output_bundle = false;
    let mut csi = false;
    let mut association = false;
    let mut indexed_reference = false;
    let mut rust_pair = false;
    let mut three = false;
    let mut cohort_size = None;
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
                | "--rust-check-csi-association"
                | "--rust-output-bundle"
                | "--rust-indexed-reference"
                | "--rust-three-sample"
                | "--rust-cohort-size"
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
            "--rust-distinct-snp" if !distinct && value == "true" => distinct = true,
            "--rust-single-deletion" if !deletion && value == "true" => deletion = true,
            "--rust-single-insertion" if !insertion && value == "true" => insertion = true,
            "--rust-cohort-size"
                if cohort_size.is_none() && matches!(value.as_str(), "4" | "5") =>
            {
                cohort_size = Some(if value == "4" { 4 } else { 5 })
            }
            "--rust-three-sample" if !three && value == "true" => three = true,
            "--rust-indexed-reference" if !indexed_reference && value == "true" => {
                indexed_reference = true
            }
            "--rust-output-bundle" if !output_bundle && value == "CSI" => output_bundle = true,
            "--rust-check-csi-association" if !association && value == "true" => association = true,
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
    if !experimental
        || (no_index == output_bundle)
        || !valid_input
        || (three && cohort_size.is_some())
    {
        return Err(Failure::cli(HELP));
    }
    if (distinct && (insertion || deletion)) || (insertion && deletion) {
        return Err(Failure::cli(
            "distinct-SNP, insertion and deletion profiles are mutually exclusive",
        ));
    }
    if (insertion || deletion || distinct)
        && (rust_pair
            || csi
            || indexed_reference
            || three
            || cohort_size.is_some()
            || variant.ends_with(".gz")
            || (!output_bundle && !output.ends_with(".vcf")))
    {
        return Err(Failure::cli(
            "selected isolated-variant profile requires plain two-sample merged gVCF and ordinary VCF or CSI bundle output; no other input profile",
        ));
    }
    if output_bundle && rust_pair {
        return Err(Failure::cli("CSI bundle does not support rust-pair input"));
    }
    if three
        && (rust_pair
            || csi
            || indexed_reference
            || variant.ends_with(".gz")
            || (!output_bundle && !output.ends_with(".vcf")))
    {
        return Err(Failure::cli(
            "three-sample profile requires plain original/native merged gVCF; only ordinary VCF or explicit CSI output bundle, no input CSI/indexed-reference",
        ));
    }
    if cohort_size.is_some() && (rust_pair || indexed_reference) {
        return Err(Failure::cli(
            "cohort transport cannot combine rust-pair or indexed-reference profiles",
        ));
    }
    if association
        && (!csi
            || !indexed_reference
            || rust_pair
            || three
            || cohort_size.is_some()
            || insertion
            || deletion
            || distinct
            || !variant.ends_with(".g.vcf.gz"))
    {
        return Err(Failure::cli(
            "CSI association requires explicit CSI + indexed-reference, two-sample region BGZF input",
        ));
    }
    execute(
        reference,
        variant,
        output,
        rust_pair,
        csi,
        indexed_reference,
        three,
        cohort_size,
        output_bundle,
        insertion,
        deletion,
        distinct,
        association,
    )
    .map_err(|e| Failure::from(e.to_string()))
}
#[allow(clippy::too_many_arguments)]
fn execute(
    reference: &str,
    variant: &str,
    output: &str,
    rust_pair: bool,
    csi: bool,
    indexed_reference: bool,
    three: bool,
    cohort_size: Option<usize>,
    output_bundle: bool,
    insertion: bool,
    deletion: bool,
    distinct: bool,
    association: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    // Reject every existing directory entry, including dangling symlinks and hard
    // links to inputs, before reading. Publication checks again without replacing.
    match fs::symlink_metadata(output) {
        Ok(_) => return Err("existing output (including same-file aliases)".into()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }

    let plain_reference = if indexed_reference {
        None
    } else {
        Some(read_small(Path::new(reference))?)
    };
    let merged = if association {
        crate::core_gvcf_input::read_associated(Path::new(variant))?
    } else {
        crate::core_gvcf_input::read(Path::new(variant), csi)?
    };
    if association {
        if !merged
            .lines()
            .any(|l| l.starts_with("##bcftools_viewCommand="))
        {
            return Err("CSI association currently requires the validated region profile".into());
        }
        // Keep this new option within the positive-depth evidence tested here.
        for line in merged.lines().filter(|l| !l.starts_with('#')) {
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len() != 11 {
                return Err("association requires two sample columns".into());
            }
            let format: Vec<_> = fields[8].split(':').collect();
            if let Some(dp) = format.iter().position(|x| *x == "DP") {
                for sample in &fields[9..] {
                    if sample
                        .split(':')
                        .nth(dp)
                        .and_then(|v| v.parse::<u32>().ok())
                        == Some(0)
                    {
                        return Err("explicit zero depth outside association profile".into());
                    }
                }
            }
        }
    }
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
    if output_bundle
        && !insertion
        && !deletion
        && !distinct
        && !three
        && cohort_size.is_none()
        && matches!(producer, input::Producer::Rust)
        && !merged
            .lines()
            .any(|l| l.starts_with("##bcftools_viewCommand="))
    {
        return Err("CSI bundle Rust input requires the validated region merge profile".into());
    }
    if indexed_reference {
        if !matches!(producer, input::Producer::Original | input::Producer::Rust) {
            return Err(
                "indexed reference requires original or validated native region merged producer"
                    .into(),
            );
        }
        if matches!(producer, input::Producer::Rust)
            && !merged
                .lines()
                .any(|l| l.starts_with("##bcftools_viewCommand="))
        {
            return Err("indexed Rust input requires the region merge profile".into());
        }
        let meta = fs::metadata(reference)?;
        if !meta.is_file() || meta.len() > 1 << 20 {
            return Err("indexed reference file budget: 1 MiB".into());
        }
        let mut session = gatk_rust::reference_session::Session::open(Path::new(reference))?;
        let result = input::genotype_session(&mut session, &merged, producer, true)?;
        session.check_unchanged()?;
        return publish_result(output, &result, output_bundle);
    }
    let checked = if distinct {
        input::validate_distinct(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
        )?
    } else if deletion {
        input::validate_deletion(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
        )?
    } else if insertion {
        input::validate_insertion_profile(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
        )?
    } else if let Some(count) = cohort_size {
        input::validate_cohort(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
            count,
        )?
    } else if three {
        input::validate_three(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
        )?
    } else {
        input::validate(
            plain_reference.as_deref().ok_or("reference input")?,
            &merged,
            producer,
        )?
    };
    let result = if distinct {
        distinct_model::joint(&merged)?
    } else if deletion {
        joint::native_deletion_joint(&merged)?
    } else if insertion {
        joint::native_insertion_joint(&merged)?
    } else if let Some(count) = cohort_size {
        joint::native_cohort_joint(&merged, count)?
    } else if three {
        joint::native_three_joint(&merged)?
    } else if checked.zero_depth {
        joint::native_zero_depth_snp(&merged)?
    } else {
        joint::native_joint(&merged)?
    };
    publish_result(output, &result, output_bundle)
}
fn publish_result(
    output: &str,
    result: &str,
    bundle: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    if bundle {
        return crate::core_gvcf_output::publish_csi_bundle(Path::new(output), result);
    }
    if output.ends_with(".vcf.gz") {
        crate::core_gvcf_output::publish(Path::new(output), result, false)
    } else {
        joint::publish(Path::new(output), result)
    }
}

/// Combine's explicit insertion profile must produce the independent reader's contract.
pub(crate) fn validate_insertion_merge(
    reference: &str,
    merged: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    input::validate_insertion_profile(reference, merged, input::Producer::Rust)?;
    Ok(())
}

/// Validate the entire canonical deletion merge before publication by Combine.
pub(crate) fn validate_deletion_merge(
    reference: &str,
    merged: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    input::validate_deletion(reference, merged, input::Producer::Rust)?;
    Ok(())
}

pub(crate) fn validate_distinct_merge(
    reference: &str,
    merged: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    input::validate_distinct(reference, merged, input::Producer::Rust)?;
    Ok(())
}
