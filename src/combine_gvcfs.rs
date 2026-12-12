//! Explicit experimental contract over the existing validated native merger.
#[allow(dead_code)]
#[path = "../examples/native_combine_gvcfs_dev.rs"]
pub(crate) mod native;
use crate::Failure;
use std::{fs, path::Path};
const HELP: &str = "Explicit plain --rust-single-deletion true with --rust-input-mode rust-pair and --rust-three-sample true additionally accepts one checked deletion producer, one SNP at its deleted base, and one reference-only track covered at the interior SNP; its deletion anchor may be covered or canonical zero-information. All three must share the complete interval and audited reference. Independent plain Genotype supports this checked trio under the same explicit selectors. See docs/DIPLOID-OVERLAP-TRIO.md.\nExplicit plain --rust-single-deletion true together with --rust-input-mode rust-pair selects exactly two checked diploid Rust producers: one nonrepeat anchored 1bp deletion and an independent SNP at its deleted base. Genotype independently checks the complete overlap merge and star evidence; no compressed transport or other profiles. See docs/DIPLOID-OVERLAP-JOINT.md.\nExplicit six/twelve remote-multicontributor transport: --rust-input-mode rust-pair --rust-index-format CSI --rust-check-csi-association true accepts complete BGZF gVCF inputs after full decode and CSI layout validation. Output remains plain unless --rust-output-bundle CSI selects a new atomic directory. This does not enable indexed interval execution, TBI inputs for this profile, or content identity; same-layout CSI substitutions may pass. Plain-to-bundle remains closed. See docs/COHORT-CSI-TRANSPORT.md.\nRemote-reference Combine now uses actual per-site evidence for bounded 3–12 sample plain cohorts, with the existing explicit sample count required (three-sample flag or cohort-size). Normally two single-SNP producers and one contributor per site are required. Explicit six/twelve-sample remote cohorts additionally accept checked same-ALT contributors per site, with reference/no-coverage tracks; their distinct merged source is accepted by the separately validated experimental Genotype path. See docs/MULTI-CONTRIBUTOR-COMBINE.md. The old single-contributor Genotype contract is unchanged (docs/BOUNDED-REMOTE-GENOTYPE.md). See docs/BOUNDED-REMOTE-COMBINE.md. Previously verified layouts:\nExplicit --rust-cohort-size 8 --rust-input-mode rust-pair supports only the checked remote-reference two-SNP plain merge: two distinct contributors and six reference tracks, with two different uncovered reference tracks per SNP. Independent Genotype accepts this verified plain profile; see docs/EIGHT-REMOTE-REFERENCE-GENOTYPE.md. See docs/EIGHT-REMOTE-REFERENCE-COMBINE.md.\nExplicit --rust-cohort-size 5 --rust-input-mode rust-pair also supports the validated remote-reference two-SNP plain cohort: two distinct single-SNP contributors, both covering the other site, and three reference-only tracks; exactly one different reference track is uncovered at each SNP. No compressed or general multi-site cohort support. See docs/FIVE-REMOTE-REFERENCE.md.\nExplicit three-sample rust-pair also accepts two checked remote-reference SNP producers at distinct separated sites and one reference-only track, covered at one site and canonical uncovered at the other. Plain merge only; Genotype accepts this source only under its explicit three-sample remote-reference profile. See docs/COMBINE-REMOTE-REFERENCE.md.\nExplicit --rust-cohort-size 5 with --rust-input-mode rust-pair: one checked overlapping SNP contributor, covered reference samples and one or two canonical uncovered tracks, plain only. Original-input five-sample mode also accepts this bounded shape. See docs/FIVE-UNCOVERED-JOINT.md.\nExplicit --rust-three-sample true with --rust-input-mode rust-pair accepts one checked overlapping SNP producer and two checked reference tracks (one covered, one canonical uncovered at the SNP), plain only. See docs/THREE-UNCOVERED-JOINT.md.\nEXPERIMENTAL: not general GATK CombineGVCFs compatibility.\nUsage: gatkrs CombineGVCFs --rust-experimental true -R REF.fa -V A.g.vcf -V B.g.vcf -O NEW.g.vcf --create-output-variant-index false\nExplicit --rust-distinct-snp true: two samples with different ALT alleles at one SNP, full/one-ALT retention or validated empty final VCF; plain input only, separate profile. See docs/CORE-DISTINCT-SNP.md. Explicit --rust-single-deletion true: separate two-sample single-contributor single-base deletion with a validated adjacent interior star; plain input only, no other profiles. See docs/CORE-DELETION.md. Explicit --rust-single-insertion true: two original plain gVCFs, one or two heterozygous contributors, one isolated nonrepeat-anchor single-base insertion, plain merged output only; no other profiles or compression. See docs/COMBINE-INSERTION.md. Default: pinned original single-sample producer schema; --rust-input-mode rust-pair selects the separately validated Rust SNP/reference pair. Requires two samples, one heterozygous SNP contributor and one reference track. A separate plain-only profile accepts the checked nonoverlapping-paired single-SNP producer plus a covered reference producer; its distinct merged source is admitted by the separately validated plain Genotype profile. See docs/COMBINE-PAIRED-SNP.md. A distinct plain-only overlapping paired SNP producer plus covered reference is accepted under rust-pair; Plain Genotype supports the checked source; compressed output remains unsupported. See docs/COMBINE-OVERLAPPING-SNP.md. The rust-pair plain-only path also accepts a strictly validated cis/trans shared two-SNP Rust producer with coherent phase metadata; plain independent Genotype supports the same narrow profile. See docs/COMBINE-SHARED-SNP.md. The rust-pair path separately accepts exactly two separated unphased SNPs on the gatk-rust-separated-snps-development track plus one covered reference track, with equal contiguous coverage and minimum site distance 250; its distinct merged source is validated by the separated Genotype profile. Explicit --rust-check-csi-association true with --rust-index-format CSI accepts two BGZF inputs only for this separated pair, with complete decoding and CSI layout association; output defaults to plain, or explicit --rust-output-bundle CSI publishes a new atomic directory containing merged.g.vcf.gz and its CSI. Same-layout index substitutions may pass; this is not content identity or indexed interval merging. See docs/COMBINE-SEPARATED-BGZF.md. See docs/COMBINE-SEPARATED-SNP.md. Input: plain .g.vcf/.gvcf or standard BGZF .g.vcf.gz with TBI by default or explicit --rust-index-format CSI (CSI-only inputs); output plain or standard BGZF .g.vcf.gz, bounded inputs, no overwrite, no indexes. Explicit --rust-region-input true: pinned original bcftools single-window plain inputs, indexed reference <=4096 bases, bounded five-row merge. Explicit --rust-three-sample true: three original plain inputs, one shared biallelic SNP, one or two heterozygous contributors, reference-only remaining sample(s); merge only. Explicit --rust-cohort-size 4 or 5 uses the same bounded single-SNP original input axis with BGZF/TBI or explicit CSI input and optional BGZF output; see docs/CORE-FOUR-FIVE-SAMPLES.md. Explicit --rust-output-bundle CSI with --rust-region-input true or --rust-cohort-size 4/5 publishes merged.g.vcf.gz and its CSI in a NEW Linux directory given by -O; omit --create-output-variant-index. Region input remains plain original files; four/five input keeps its existing plain/BGZF TBI or explicit CSI contract. Three-sample and other rust-pair bundles remain unsupported; the separated two-SNP pair supports the same atomic directory layout with plain or explicitly associated CSI inputs. See docs/COMBINE-SEPARATED-BUNDLE.md. See docs/COMBINE-COHORT-CSI-BUNDLE.md and docs/COMBINE-REGION-CSI-BUNDLE.md. See docs/COMBINE-THREE-SAMPLE.md and docs/COMBINE-REGION-INPUT.md and docs/COMBINE-EXPERIMENTAL.md.";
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
    let mut association = false;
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
                | "--rust-check-csi-association"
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
                if cohort_size.is_none()
                    && value.parse::<usize>().is_ok_and(|n| (4..=12).contains(&n)) =>
            {
                cohort_size = Some(value.parse().map_err(|_| Failure::cli("cohort size"))?)
            }
            "--rust-output-bundle" if !output_bundle && value == "CSI" => output_bundle = true,
            "--rust-three-sample" if !three && value == "true" => three = true,
            "--rust-region-input" if !region && value == "true" => region = true,
            "--rust-check-csi-association" if !association && value == "true" => association = true,
            "--rust-index-format" if !csi && value == "CSI" => csi = true,
            "--rust-input-mode" if input_mode.is_none() && value == "rust-pair" => {
                input_mode = Some(value)
            }
            "-R" if reference.is_none() => reference = Some(value),
            "-O" if output.is_none() => output = Some(value),
            "-V" if variants.len() < 12 => variants.push(value),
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
            || (input_mode.is_some() && !deletion)
            || (three && !(deletion && input_mode.is_some()))
            || cohort_size.is_some()
            || output_bundle
            || output.ends_with(".gz")
            || variants.iter().any(|v| v.ends_with(".gz")))
    {
        return Err(Failure::cli(
            "selected isolated-variant profile requires exactly two original plain gVCFs and plain merged output; no other profile or index option",
        ));
    }
    if output_bundle && ((!region && cohort_size.is_none() && input_mode.is_none()) || three) {
        return Err(Failure::cli(
            "Combine CSI bundle requires validated region, four/five-sample or separated Rust-pair profile",
        ));
    }
    if three
        && (region || csi || output.ends_with(".gz") || variants.iter().any(|v| v.ends_with(".gz")))
    {
        return Err(Failure::cli(
            "three-sample mode requires plain original or checked overlapping Rust inputs/output",
        ));
    }
    if cohort_size.is_some()
        && (region || (input_mode.is_some() && !cohort_size.is_some_and(|n| (4..=12).contains(&n))))
    {
        return Err(Failure::cli(
            "cohort transport cannot combine region or rust-pair profiles",
        ));
    }
    if association
        && (!csi
            || input_mode.is_none()
            || region
            || three
            || (cohort_size.is_some() && !matches!(cohort_size, Some(6 | 12)))
            || insertion
            || deletion
            || distinct
            || output.ends_with(".gz")
            || variants.iter().any(|v| !v.ends_with(".g.vcf.gz")))
    {
        return Err(Failure::cli(
            "associated Combine input requires explicit rust-pair CSI, a separated pair or six/twelve checked remote inputs, and plain or bundle output",
        ));
    }
    execute(
        reference,
        &variants,
        output,
        input_mode.is_some(),
        association,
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
    association: bool,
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
    let overlap_audit = if deletion && rust_pair {
        Some(overlap_reference_audit(reference)?)
    } else {
        None
    };
    let reference = if region {
        String::new()
    } else {
        native::read_small(Path::new(reference))?
    };
    let read = |p: &Path| {
        if association {
            crate::core_gvcf_input::read_associated(p)
        } else {
            crate::core_gvcf_input::read(p, csi)
        }
    };
    let a = read(Path::new(inputs[0]))?;
    let b = read(Path::new(inputs[1]))?;
    let extra: Vec<String> = inputs
        .iter()
        .skip(2)
        .map(|s| read(Path::new(s)))
        .collect::<Result<_, _>>()?;
    let cohort = three || cohort_size.is_some();
    // Restrict this public experiment further than the existing merge component.
    let events: Vec<_> = [&a, &b]
        .into_iter()
        .chain(extra.iter())
        .flat_map(|s| s.lines())
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    let shared = rust_pair
        && [&a, &b].iter().any(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-joint-snps-diagnostic-v1")
        });
    let separated = rust_pair
        && [&a, &b].iter().any(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-separated-snps-development")
        });
    let remote = (three || cohort_size.is_some())
        && rust_pair
        && [&a, &b].into_iter().chain(extra.iter()).any(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-snp-remote-reference-development-v1")
        });
    if (cohort_size.is_some_and(|n| n > 5) || (cohort_size == Some(4) && rust_pair)) && !remote {
        return Err("extended cohort requires checked remote-reference SNP producers".into());
    }
    let remote_transport = remote && matches!(cohort_size, Some(6 | 12)) && association && csi;
    if remote
        && !remote_transport
        && (csi
            || association
            || output_bundle
            || output.ends_with(".gz")
            || inputs.iter().any(|s| s.ends_with(".gz")))
    {
        return Err("remote reference cohort is plain only".into());
    }
    let overlapping = rust_pair
        && [&a, &b].into_iter().chain(extra.iter()).any(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-overlapping-paired-snp-development-v1")
        });
    let paired = rust_pair
        && [&a, &b].iter().any(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-nonoverlapping-paired-snp-development-v1")
        });
    if (three || cohort_size == Some(5)) && rust_pair && !overlapping && !remote && !deletion {
        return Err(
            "three-sample Rust input requires overlapping SNP and reference producers".into(),
        );
    }
    if (paired || overlapping)
        && (shared
            || separated
            || csi
            || association
            || output_bundle
            || output.ends_with(".gz")
            || inputs.iter().any(|s| s.ends_with(".gz")))
    {
        return Err("paired SNP plus covered reference requires separate plain profile".into());
    }
    if association && ((!separated && !remote_transport) || shared) {
        return Err("associated Combine requires separated SNP plus reference producer".into());
    }
    if output_bundle && rust_pair && !separated && !remote_transport {
        return Err("Rust-pair bundle requires separated two-SNP producer".into());
    }
    if (shared || separated)
        && ((csi && !association)
            || (output_bundle && !separated)
            || output.ends_with(".gz")
            || (inputs.iter().any(|s| s.ends_with(".gz")) && !association))
    {
        return Err(
            "two-site merge requires plain/shared or separated bundle output and validated input"
                .into(),
        );
    }
    let deletion_overlap = deletion && rust_pair;
    let count_ok = if deletion_overlap {
        events.len() == 2
    } else if remote && matches!(cohort_size, Some(6 | 12)) {
        (2..inputs.len()).contains(&events.len())
    } else if shared || separated || distinct {
        events.len() == 2
    } else if cohort || insertion {
        (1..=2).contains(&events.len())
    } else {
        events.len() == 1
    };
    if !count_ok
        || events.iter().any(|e| {
            let gt = e.split('\t').nth(9).and_then(|s| s.split(':').next());
            if shared {
                !matches!(gt, Some("0|1" | "1|0" | "0/1"))
            } else {
                gt != Some("0/1")
            }
        })
    {
        return Err("experimental contributor count or heterozygous genotype contract".into());
    }
    let merged = if deletion_overlap {
        if three {
            native::merge_rust_deletion_overlap_three(
                &reference,
                [&a, &b, extra.first().ok_or("third source")?],
            )?
        } else {
            native::merge_rust_deletion_overlap(&reference, &a, &b)?
        }
    } else if remote {
        native::merge_remote_reference_cohort(
            &reference,
            &[
                vec![a.as_str(), b.as_str()],
                extra.iter().map(String::as_str).collect(),
            ]
            .concat(),
        )?
    } else if overlapping && !three && cohort_size.is_none() {
        native::merge_overlapping_snp_pair(&reference, &a, &b)?
    } else if paired {
        native::merge_paired_snp_pair(&reference, &a, &b)?
    } else if separated {
        native::merge_separated_pair(&reference, &a, &b)?
    } else if shared {
        native::merge_shared_pair(&reference, &a, &b)?
    } else if distinct {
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
    } else if cohort_size == Some(5) && rust_pair {
        let sources: Vec<_> = [&a, &b]
            .into_iter()
            .chain(extra.iter())
            .map(String::as_str)
            .collect();
        native::merge_overlapping_snp_cohort(&reference, &sources)?
    } else if cohort_size.is_some() {
        let refs: Vec<_> = [&a, &b]
            .into_iter()
            .chain(extra.iter())
            .map(String::as_str)
            .collect();
        native::merge_cohort(&reference, &refs)?
    } else if three && rust_pair {
        native::merge_overlapping_snp_three(
            &reference,
            [&a, &b, extra.first().ok_or("third source")?],
        )?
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
    if let Some(mut audit) = overlap_audit {
        if three {
            crate::genotype_gvcfs::input::validate_rust_deletion_overlap_three(
                &reference, &merged,
            )?;
        } else {
            crate::genotype_gvcfs::input::validate_rust_deletion_overlap(&reference, &merged)?;
        }
        audit.check_unchanged()?;
    }
    if remote_transport
        && !merged
            .lines()
            .any(|line| line == "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1")
    {
        return Err(
            "compressed remote cohort requires validated six/twelve multi-contributor output"
                .into(),
        );
    }
    if cohort && !remote && !deletion_overlap {
        // Cohorts above three still require positive depth. Three-sample zero
        // evidence is validated canonically before publication below.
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
        if !three
            && cohort_size != Some(5)
            && fields[9..].iter().any(|s| {
                s.split(':')
                    .nth(dp)
                    .and_then(|v| v.parse::<u32>().ok())
                    .is_none_or(|v| v == 0)
            })
        {
            return Err("three-sample positive SNP depth required".into());
        }
    }
    if three && !remote && !deletion_overlap {
        crate::genotype_gvcfs::validate_three_merge(&reference, &merged, rust_pair)?;
    }
    if cohort_size == Some(5) && !remote {
        let zero = crate::genotype_gvcfs::validate_five_merge(&reference, &merged, rust_pair)?;
        if zero
            && (output_bundle
                || csi
                || inputs.iter().any(|p| p.ends_with(".gz"))
                || output.ends_with(".gz"))
        {
            return Err("uncovered cohort is plain only".into());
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

/// New overlap contract audits FASTA/FAI/dictionary (including present M5) as one session.
pub(crate) fn overlap_reference_audit(
    path: &str,
) -> Result<gatk_rust::reference_session::Session, Box<dyn std::error::Error>> {
    let meta = fs::metadata(path)?;
    if !meta.is_file() || meta.len() > 8192 {
        return Err("overlap reference byte budget".into());
    }
    gatk_rust::reference_session::Session::open(Path::new(path))
}
