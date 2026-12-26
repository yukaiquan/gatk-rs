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
/// Shown when the options of the experimental mode are incomplete.
const USAGE: &str = "the experimental mode of GenotypeGVCFs takes\n  gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa -V MERGED.g.vcf \\\n  -O NEW.vcf --create-output-variant-index false\nSee docs/GENOTYPE-EXPERIMENTAL.md. For ordinary data use --rust-mode general.";
pub fn run(args: &[String]) -> Result<(), Failure> {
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
                if cohort_size.is_none()
                    && value.parse::<usize>().is_ok_and(|n| (4..=12).contains(&n)) =>
            {
                cohort_size = Some(value.parse().map_err(|_| Failure::cli("cohort size"))?)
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
        return Err(Failure::cli(USAGE));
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
        return Err(Failure::cli(USAGE));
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
    if three
        && (csi
            || indexed_reference
            || variant.ends_with(".gz")
            || (!output_bundle && !output.ends_with(".vcf")))
    {
        return Err(Failure::cli(
            "three-sample profile requires plain original/native merged gVCF; only ordinary VCF or explicit CSI output bundle, no input CSI/indexed-reference",
        ));
    }
    if cohort_size.is_some()
        && ((rust_pair && !cohort_size.is_some_and(|n| (4..=12).contains(&n))) || indexed_reference)
    {
        return Err(Failure::cli(
            "cohort transport cannot combine rust-pair or indexed-reference profiles",
        ));
    }
    if association
        && (!csi
            || indexed_reference == rust_pair
            || three
            || cohort_size.is_some()
            || insertion
            || deletion
            || distinct
            || !variant.ends_with(".g.vcf.gz"))
    {
        return Err(Failure::cli(
            "CSI association requires explicit CSI with either indexed-reference region or separated rust-pair BGZF input",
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

    if output_bundle {
        for suffix in [".idx", ".tbi", ".csi"] {
            match fs::symlink_metadata(format!("{output}{suffix}")) {
                Ok(_) => return Err("existing bundle index sidecar".into()),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
                Err(e) => return Err(e.into()),
            }
        }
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
    if association
        && rust_pair
        && !merged
            .lines()
            .any(|l| l == "##source=gatk-rust-native-combine-separated-dev")
    {
        return Err("associated Rust-pair input requires separated merge source".into());
    }
    if association && !rust_pair {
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
    let shared = merged
        .lines()
        .any(|l| l == "##source=gatk-rust-native-combine-shared-dev");
    let separated = merged
        .lines()
        .any(|l| l == "##source=gatk-rust-native-combine-separated-dev");
    let remote_multi = merged
        .lines()
        .any(|l| l == "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1");
    if remote_multi && !matches!(cohort_size, Some(6 | 12)) {
        return Err("multi-contributor genotype requires six/twelve samples".into());
    }
    let remote = remote_multi
        || merged
            .lines()
            .any(|l| l == "##source=gatk-rust-native-combine-remote-reference-dev-v1");
    if (cohort_size.is_some_and(|n| n > 5) || (cohort_size == Some(4) && rust_pair)) && !remote {
        return Err("extended cohort requires the checked remote-reference merged source".into());
    }
    if remote
        && (!(three || cohort_size.is_some_and(|n| (4..=12).contains(&n)))
            || !rust_pair
            || (cohort_size.is_some() && !cohort_size.is_some_and(|n| (4..=12).contains(&n)))
            || original != 0
            || rust != 0
            || shared
            || separated
            || csi
            || association
            || indexed_reference
            || output_bundle
            || insertion
            || deletion
            || distinct
            || variant.ends_with(".gz")
            || output.ends_with(".gz"))
    {
        return Err("bounded remote-reference genotype requires its explicit plain profile".into());
    }
    let overlapping = merged
        .lines()
        .any(|l| l == "##source=gatk-rust-native-combine-overlapping-snp-dev-v1");
    let paired = merged
        .lines()
        .any(|l| l == "##source=gatk-rust-native-combine-paired-snp-dev-v1");
    if (paired || overlapping)
        && (!rust_pair
            || original != 0
            || rust != 0
            || shared
            || separated
            || csi
            || association
            || indexed_reference
            || (three && !overlapping)
            || (cohort_size.is_some() && !(overlapping && cohort_size == Some(5)))
            || output_bundle
            || insertion
            || deletion
            || distinct
            || variant.ends_with(".gz")
            || output.ends_with(".gz"))
    {
        return Err(
            "paired single-SNP genotype requires its explicit plain Rust-pair profile".into(),
        );
    }
    if output_bundle && rust_pair && !separated {
        return Err("Rust-pair bundle requires separated two-SNP merged source".into());
    }
    let separated_compressed = separated && association && csi && rust_pair && !indexed_reference;
    if (shared || separated)
        && (!rust_pair
            || (csi && !separated_compressed)
            || indexed_reference
            || three
            || cohort_size.is_some()
            || (output_bundle && !separated)
            || insertion
            || deletion
            || distinct
            || (variant.ends_with(".gz") && !separated_compressed)
            || output.ends_with(".gz"))
    {
        return Err("two-site genotype requires explicit Rust-pair, plain/shared or separated bundle output with validated input".into());
    }
    if (three || cohort_size.is_some_and(|n| (4..=12).contains(&n)))
        && rust_pair
        && !overlapping
        && !remote
    {
        return Err("three-sample Rust profile requires checked overlapping SNP producer".into());
    }
    let producer = if remote {
        input::Producer::RustRemoteReference
    } else if overlapping {
        input::Producer::RustOverlapping
    } else if paired {
        input::Producer::RustPaired
    } else if separated {
        if original != 0 || rust != 0 || shared {
            return Err("ambiguous separated producer".into());
        }
        input::Producer::RustSeparated
    } else if shared {
        if original != 0 || rust != 0 {
            return Err("ambiguous shared producer".into());
        }
        input::Producer::RustShared
    } else if rust_pair {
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
    if (three || cohort_size.is_some_and(|n| (4..=12).contains(&n)))
        && checked.zero_depth
        && (output_bundle || csi || variant.ends_with(".gz") || output.ends_with(".gz"))
    {
        return Err("three-sample uncovered profile is plain output only".into());
    }
    let result = if remote_multi {
        joint::native_multi_remote_reference_joint(&merged)?
    } else if remote {
        joint::native_remote_reference_joint(&merged)?
    } else if shared && !checked.phase.is_empty() {
        joint::native_shared_joint(&merged, &checked.phase)?
    } else if distinct {
        distinct_model::joint(&merged)?
    } else if deletion {
        joint::native_deletion_joint(&merged)?
    } else if insertion {
        joint::native_insertion_joint(&merged)?
    } else if cohort_size == Some(5) && checked.zero_depth {
        joint::native_five_zero_depth_snp(&merged)?
    } else if let Some(count) = cohort_size {
        joint::native_cohort_joint(&merged, count)?
    } else if three && checked.zero_depth {
        joint::native_three_zero_depth_snp(&merged)?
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

/// Validate cohort zero-depth evidence before Combine publishes its intermediate.
pub(crate) fn validate_three_merge(
    reference: &str,
    merged: &str,
    overlapping: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let producer = if overlapping {
        input::Producer::RustOverlapping
    } else {
        input::Producer::Rust
    };
    let checked = input::validate_three(reference, merged, producer)?;
    if checked.zero_depth {
        joint::native_three_zero_depth_snp(merged)?;
    }
    Ok(())
}

pub(crate) fn validate_five_merge(
    reference: &str,
    merged: &str,
    overlapping: bool,
) -> Result<bool, Box<dyn std::error::Error>> {
    let producer = if overlapping {
        input::Producer::RustOverlapping
    } else {
        input::Producer::Rust
    };
    let checked = input::validate_cohort(reference, merged, producer, 5)?;
    if checked.zero_depth {
        joint::native_five_zero_depth_snp(merged)?;
    }
    Ok(checked.zero_depth)
}
