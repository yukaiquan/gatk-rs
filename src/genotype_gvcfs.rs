//! Explicit experiment over the already validated merged-input reader/model.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct_model;
#[path = "../native-gvcf-oracle/merged_input.rs"]
pub(crate) mod input;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
use crate::combine_gvcfs::native::allele_remap as overlap_remap;
use distinct_model as distinct;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/overlap_joint.rs"]
mod overlap_model;
use crate::{
    Failure,
    combine_gvcfs::native::{block, read_small, schema},
};
use std::{fs, path::Path};
const HELP: &str = "Explicit plain --rust-single-deletion true with --rust-input-mode rust-pair and --rust-three-sample true additionally accepts the independently checked deletion/interior-SNP merge with one reference-only third sample covered at the interior SNP; the deletion anchor additionally accepts canonical zero-information evidence. Uses indel-anchor and star-specific joint inference after full source/reference/record validation. No trio compression or other event expansion. See docs/DIPLOID-OVERLAP-TRIO-JOINT.md.\nExplicit plain --rust-single-deletion true together with --rust-input-mode rust-pair selects exactly two checked diploid Rust producers: one nonrepeat anchored 1bp deletion and an independent SNP at its deleted base. Genotype independently checks the complete overlap merge and star evidence; no compressed transport or other profiles. See docs/DIPLOID-OVERLAP-JOINT.md.\nExplicit six/twelve remote-multicontributor transport: --rust-input-mode rust-pair --rust-index-format CSI --rust-check-csi-association true accepts complete BGZF gVCF inputs after full decode and CSI layout validation. Output remains plain unless --rust-output-bundle CSI selects a new atomic directory. This does not enable indexed interval execution, TBI inputs for this profile, or content identity; same-layout CSI substitutions may pass. Plain-to-bundle remains closed. See docs/COHORT-CSI-TRANSPORT.md.\nExplicit remote-reference plain Genotype accepts a bounded 3–12 diploid sample list, with per-site coverage validation, retained flat AF likelihoods and no-calls excluded from AN. Existing sample-count flag must match the file. Exactly two separated SNPs with distinct single contributors. The separately validated remote-multicontributor source accepts only six/twelve samples with same-ALT contributors, plain or the explicit associated CSI transport above; see docs/MULTI-CONTRIBUTOR-GENOTYPE.md. No other mode expansion. See docs/BOUNDED-REMOTE-GENOTYPE.md.\nPreviously verified cohort layouts (not the new general coverage rule): Explicit --rust-cohort-size 8 --rust-input-mode rust-pair supports the validated eight-diploid remote-reference two-SNP plain merge with two distinct canonical uncovered reference tracks per site. Independent per-site AF retains all likelihoods; no-calls are excluded from AN. See docs/EIGHT-REMOTE-REFERENCE-GENOTYPE.md.\nExplicit --rust-cohort-size 5 --rust-input-mode rust-pair also supports the validated remote-reference two-SNP plain cohort: two distinct single-SNP contributors, both covering the other site, and three reference-only tracks; exactly one different reference track is uncovered at each SNP. No compressed or general multi-site cohort support. See docs/FIVE-REMOTE-REFERENCE.md.\nExplicit --rust-three-sample true --rust-input-mode rust-pair also accepts the checked remote-reference merged source: two separated SNPs on different diploid contributors plus one reference-only sample, uncovered at exactly one SNP. Plain only; see docs/GENOTYPE-REMOTE-REFERENCE.md.\nExplicit --rust-cohort-size 5 with --rust-input-mode rust-pair: one checked overlapping SNP contributor, covered reference samples and one or two canonical uncovered tracks, plain only. Original-input five-sample mode also accepts this bounded shape. See docs/FIVE-UNCOVERED-JOINT.md.\nExplicit --rust-three-sample true with --rust-input-mode rust-pair accepts one checked overlapping SNP producer plus covered and canonical uncovered reference tracks, plain only. Original three-sample input also accepts this uncovered shape. See docs/THREE-UNCOVERED-JOINT.md.\nThe explicit plain rust-pair profile also accepts the independently validated nonoverlapping paired single-SNP merge plus covered reference; see docs/GENOTYPE-PAIRED-SNP.md. The separate validated overlapping paired single-SNP merge plus covered reference is also plain-only under rust-pair; see docs/GENOTYPE-OVERLAPPING-SNP.md. No paired compression or general overlap support.\nEXPERIMENTAL, not general GATK GenotypeGVCFs.\nExplicit --rust-check-csi-association true: requires --rust-index-format CSI and either --rust-indexed-reference true for the validated region profile, or --rust-input-mode rust-pair for the separately validated separated two-SNP profile (plain final output by default; optional CSI bundle for separated input). Checks contig/bin/chunk geometry; same-layout substitutions may pass, not file identity. Default unchanged. See docs/GENOTYPE-CSI-ASSOCIATION.md.\nUsage: gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa -V MERGED.g.vcf -O NEW.vcf --create-output-variant-index false\nExplicit --rust-distinct-snp true: two samples with different ALT alleles at one SNP, full/one-ALT retention or validated empty final VCF; plain input only, separate profile. See docs/CORE-DISTINCT-SNP.md. Explicit --rust-single-deletion true: separate two-sample single-contributor single-base deletion with a validated adjacent interior star; plain input only, no other profiles. See docs/CORE-DELETION.md. Explicit --rust-single-insertion true: separate plain merged input, two samples, one or two heterozygous contributors, one nonrepeat anchored single-base insertion; ordinary .vcf or CSI bundle output only. No compressed input or other profile combination. See docs/GENOTYPE-INSERTION.md. Default: two samples, one SNP, validated original/Rust merged schema only; local plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs) to new ordinary .vcf or standard BGZF .vcf.gz (not gVCF). Missing evidence is not zero. Explicit --rust-input-mode rust-pair accepts the strict native-producer pair merge schema; the shared cis/trans two-SNP plus covered reference profile is plain-only with validated phase metadata (see docs/GENOTYPE-SHARED-SNP.md). A distinct separated two-SNP merge source, plain or explicit CSI with mandatory association checking, is accepted in rust-pair mode after complete unphased, same-contributor and covered-reference validation; see docs/GENOTYPE-SEPARATED-SNP.md and docs/SEPARATED-COMPRESSED-INPUT.md. Optional --rust-indexed-reference true: full FASTA/FAI/dictionary validation, then absolute REF fetch; one contig <=16384 bases; narrowly validated bcftools 1.21 single-window merged profile (see docs/GENOTYPE-REGION-INPUT.md). Explicit --rust-three-sample true: directly validate one original/native merged plain three-sample single-SNP gVCF, then genotype; see docs/GENOTYPE-THREE-SAMPLE.md. Explicit --rust-cohort-size 4 or 5 directly consumes bounded original/native merged single-SNP input, including BGZF with TBI or explicit CSI and optional BGZF output; see docs/CORE-FOUR-FIVE-SAMPLES.md. Explicit --rust-output-bundle CSI uses -O as a NEW Linux directory containing final.vcf.gz and final.vcf.gz.csi; omit --create-output-variant-index in this mode. Input --rust-index-format remains separate. Bundle also supports the separately validated separated two-SNP rust-pair source using the existing final.vcf.gz plus CSI layout; see docs/GENOTYPE-SEPARATED-BUNDLE.md. Bundle supports the existing native two-sample, explicit three-sample and four/five-sample profiles; three-sample input remains plain only. See docs/GENOTYPE-EXPERIMENTAL.md.";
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
        && ((rust_pair && !deletion)
            || (rust_pair && deletion && output_bundle)
            || csi
            || indexed_reference
            || (three && !(rust_pair && deletion))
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
            || (cohort_size.is_some() && !matches!(cohort_size, Some(6 | 12)))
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
    let overlap_audit = if deletion && rust_pair {
        Some(crate::combine_gvcfs::overlap_reference_audit(reference)?)
    } else {
        None
    };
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
        && !merged.lines().any(|l| {
            l == "##source=gatk-rust-native-combine-separated-dev"
                || (matches!(cohort_size, Some(6 | 12))
                    && l == "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1")
        })
    {
        return Err("associated Rust-pair input requires separated or six/twelve remote-multicontributor merge source".into());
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
    if deletion && rust_pair {
        let reference = plain_reference.as_deref().ok_or("reference input")?;
        let result = if three {
            input::validate_rust_deletion_overlap_three(reference, &merged)?;
            overlap_model::joint_three(&merged)?
        } else {
            input::validate_rust_deletion_overlap(reference, &merged)?;
            overlap_model::joint(&merged)?
        };
        overlap_audit
            .ok_or("overlap reference audit")?
            .check_unchanged()?;
        return publish_result(output, &result, false);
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
    let remote_transport =
        remote_multi && matches!(cohort_size, Some(6 | 12)) && association && csi;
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
            || ((csi || association || output_bundle || variant.ends_with(".gz"))
                && !remote_transport)
            || indexed_reference
            || insertion
            || deletion
            || distinct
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
    if output_bundle && rust_pair && !separated && !remote_transport {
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
        && !remote_transport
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
