//! Shared bounded joint workflow; merge validators supply canonical intermediates.
#[path = "depth_annotations.rs"]
pub(crate) mod depth_annotations;
#[allow(dead_code)]
#[path = "../examples/joint_genotype_projection_dev.rs"]
pub(crate) mod projection;
#[path = "qd_annotation.rs"]
mod qd_annotation;
#[path = "qd_rng.rs"]
pub(crate) mod qd_rng;
#[path = "../joint-oracle/site-qual/model.rs"]
mod quality;
#[path = "strand_annotations.rs"]
pub(crate) mod strands;
use gatk_rust::output_pair::write_new_file;
use std::{collections::BTreeMap, fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub fn joint(merged: &str) -> Result<String> {
    joint_mode(merged, false, None)
}

/// Caller must use the strict native merge validator first.
pub fn native_joint(merged: &str) -> Result<String> {
    native_joint_mode(merged, None)
}

pub struct Phase {
    pub sample: usize,
    pub pgt: String,
    pub pid: String,
    pub ps: u32,
}

/// Validated shared input: inferred GT order and physical PGT remain distinct.
pub fn native_shared_joint(merged: &str, phase: &BTreeMap<u32, Phase>) -> Result<String> {
    let result = native_joint(merged)?;
    let mut output = String::new();
    let mut count = 0;
    for line in result.lines() {
        if line.starts_with("#CHROM") {
            for id in ["PGT", "PID", "PS"] {
                let declaration = merged
                    .lines()
                    .find(|l| l.starts_with(&format!("##FORMAT=<ID={id},")))
                    .ok_or("phase declaration missing")?;
                output.push_str(declaration);
                output.push('\n');
            }
        }
        if line.starts_with('#') {
            output.push_str(line);
            output.push('\n');
            continue;
        }
        let mut f: Vec<String> = line.split('\t').map(str::to_owned).collect();
        let pos: u32 = f[1].parse()?;
        let p = phase.get(&pos).ok_or("unvalidated output site")?;
        if f[8] != "GT:AD:DP:GQ:PL" || f.len() != 11 {
            return Err("unexpected shared model output".into());
        }
        for (sample, value) in f[9..].iter_mut().enumerate() {
            let v: Vec<_> = value.split(':').collect();
            if v.len() != 5 {
                return Err("unexpected called sample fields".into());
            }
            *value = if sample == p.sample {
                if v[0] != "0/1" {
                    return Err(
                        "computed genotype disagrees with validated heterozygous phase".into(),
                    );
                }
                format!(
                    "{}:{}:{}:{}:{}:{}:{}:{}",
                    v[0].replace('/', "|"),
                    v[1],
                    v[2],
                    v[3],
                    p.pgt,
                    p.pid,
                    v[4],
                    p.ps
                )
            } else {
                if v[0] != "0/0" {
                    return Err("shared reference genotype changed".into());
                }
                format!("{}:{}:{}:{}:.:.:{}", v[0], v[1], v[2], v[3], v[4])
            };
        }
        f[8] = "GT:AD:DP:GQ:PGT:PID:PL:PS".into();
        output.push_str(&f.join("\t"));
        output.push('\n');
        count += 1;
    }
    if count != 2 {
        return Err("shared final must contain two validated SNPs".into());
    }
    Ok(output)
}

/// Explicit bounded two-site developer entry only; one stream per complete invocation.
pub fn native_joint_with_qd_stream(merged: &str) -> Result<String> {
    let sites: Vec<_> = merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    if sites.len() != 2
        || sites
            .iter()
            .any(|l| l.split('\t').nth(8) != Some("GT:AD:DP:GQ:PL:SB"))
    {
        return Err(
            "high-QD entry requires two sites and two native SNP contributors per site".into(),
        );
    }
    let mut state = qd_rng::QdStream::default();
    native_joint_mode(merged, Some(&mut state))
}

fn native_joint_mode(merged: &str, mut state: Option<&mut qd_rng::QdStream>) -> Result<String> {
    let header: String = merged
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut output = String::new();
    for row in merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
    {
        // Fresh per-site inference; the optional QD stream spans this invocation.
        // Publish only after every site succeeds.
        let result = joint_mode(&format!("{header}{row}\n"), true, state.as_deref_mut())?;
        if output.is_empty() {
            output.push_str(&result);
        } else {
            for line in result.lines().filter(|l| !l.starts_with('#')) {
                output.push_str(line);
                output.push('\n');
            }
        }
    }
    if output.is_empty() {
        return Err("no native SNP sites".into());
    }
    Ok(output)
}

pub(crate) fn joint_mode(
    merged: &str,
    native: bool,
    state: Option<&mut qd_rng::QdStream>,
) -> Result<String> {
    joint_kind(merged, native, state, false)
}
/// Only the strict isolated single-base insertion merge may call this entry.
pub fn native_insertion_joint(merged: &str) -> Result<String> {
    native_indel_anchor_joint(merged)
}
/// A single concrete indel anchor from a validated native merge; no symbolic interior rows.
pub fn native_indel_anchor_joint(merged: &str) -> Result<String> {
    joint_kind(merged, true, None, true)
}
pub fn native_indel_anchor_three(merged: &str) -> Result<String> {
    let zero = merged.lines().filter(|l| !l.starts_with('#')).any(|l| {
        let f: Vec<_> = l.split('\t').collect();
        f.iter().skip(9).any(|v| v.split(':').nth(2) == Some("0"))
    });
    joint_count(merged, true, None, true, 3, zero)
}
/// Only canonical output of merge_deletion: one anchor and its one interior star.
pub fn native_deletion_joint(merged: &str) -> Result<String> {
    let rows: Vec<Vec<&str>> = merged
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    if rows.iter().any(|r| r.len() != 11) {
        return Err("deletion row layout".into());
    }
    let events: Vec<_> = rows
        .iter()
        .filter(|r| r[4] != "<NON_REF>" && r[4] != "*,<NON_REF>")
        .collect();
    let stars: Vec<_> = rows.iter().filter(|r| r[4] == "*,<NON_REF>").collect();
    if events.len() != 1 || stars.len() != 1 {
        return Err("one deletion anchor and one interior star required".into());
    }
    let e = events[0];
    let t = stars[0];
    let pos = e[1].parse::<u32>()?;
    if e[3].len() != 2
        || !e[3].bytes().all(|b| b"ACGT".contains(&b))
        || e[4] != format!("{},<NON_REF>", &e[3][..1])
        || t[0] != e[0]
        || t[1].parse::<u32>()? != pos + 1
        || t[3] != &e[3][1..]
    {
        return Err("star does not belong to the single-base deletion".into());
    }
    // The interior symbolic allele belongs to this anchor, not a second concrete variant.
    let anchor_input: String = merged
        .lines()
        .filter(|l| l.starts_with('#') || l.split('\t').nth(4) != Some("*,<NON_REF>"))
        .map(|l| format!("{l}\n"))
        .collect();
    joint_kind(&anchor_input, true, None, true)
}
fn joint_kind(
    merged: &str,
    native: bool,
    state: Option<&mut qd_rng::QdStream>,
    insertion: bool,
) -> Result<String> {
    joint_count(merged, native, state, insertion, 2, false)
}
/// Full merged input must first pass the independent remote-reference validator.
pub fn native_remote_reference_joint(merged: &str) -> Result<String> {
    remote_reference_joint(merged, false)
}
/// Input must pass the independent multi-contributor merged validator.
pub fn native_multi_remote_reference_joint(merged: &str) -> Result<String> {
    remote_reference_joint(merged, true)
}
fn remote_reference_joint(merged: &str, multi: bool) -> Result<String> {
    let header: String = merged
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut output = String::new();
    let mut count = 0;
    for row in merged
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
    {
        let fields: Vec<_> = row.split('\t').collect();
        let keys: Vec<_> = fields[8].split(':').collect();
        let dp = keys.iter().position(|k| *k == "DP").ok_or("DP required")?;
        let zero = fields[9..]
            .iter()
            .any(|s| s.split(':').nth(dp) == Some("0"));
        let samples = fields.len() - 9;
        if !(3..=12).contains(&samples) {
            return Err("3–12 validated remote samples required".into());
        }
        let result = joint_count_profile(
            &format!("{header}{row}\n"),
            true,
            None,
            false,
            samples,
            zero,
            if multi { 2 } else { 1 },
        )?;
        if output.is_empty() {
            output = result;
        } else {
            for line in result.lines().filter(|l| !l.starts_with('#')) {
                output.push_str(line);
                output.push('\n');
            }
        }
        count += 1;
    }
    if count != 2 {
        return Err("two validated remote SNPs required".into());
    }
    Ok(output)
}
/// Only canonical merge_three output: one biallelic SNP and a reference-only source.
pub fn native_three_joint(merged: &str) -> Result<String> {
    joint_count(merged, true, None, false, 3, false)
}
/// Only canonical merge_cohort output; sample count validated independently of row contents.
pub fn native_cohort_joint(merged: &str, sample_count: usize) -> Result<String> {
    if !(4..=5).contains(&sample_count) {
        return Err("joint cohort requires four or five samples".into());
    }
    joint_count(merged, true, None, false, sample_count, false)
}
/// Independent original-gVCF file profile only: one biallelic SNP and one
/// explicit flat, zero-depth reference sample. Existing caller/cohort APIs do
/// not request this mode. Inference must retain zero-depth PL evidence.
#[allow(dead_code)]
pub fn native_zero_depth_snp(merged: &str) -> Result<String> {
    joint_count(merged, true, None, false, 2, true)
}
/// Three diploid SNP samples: one canonical zero-depth track, one called
/// reference and one heterozygous contributor. Keep all PLs in AF inference.
pub fn native_three_zero_depth_snp(merged: &str) -> Result<String> {
    joint_count(merged, true, None, false, 3, true)
}
pub fn native_five_zero_depth_snp(merged: &str) -> Result<String> {
    joint_count(merged, true, None, false, 5, true)
}
fn joint_count(
    merged: &str,
    native: bool,
    state: Option<&mut qd_rng::QdStream>,
    insertion: bool,
    sample_count: usize,
    zero_depth_profile: bool,
) -> Result<String> {
    joint_count_profile(
        merged,
        native,
        state,
        insertion,
        sample_count,
        zero_depth_profile,
        0,
    )
}
fn joint_count_profile(
    merged: &str,
    native: bool,
    state: Option<&mut qd_rng::QdStream>,
    insertion: bool,
    sample_count: usize,
    zero_depth_profile: bool,
    remote_mode: u8,
) -> Result<String> {
    let remote = remote_mode != 0;
    let multi = remote_mode == 2;
    if multi && !matches!(sample_count, 6 | 12) {
        return Err("six/twelve multi-contributor profile".into());
    }
    // Only the existing merge() validator can supply this canonical intermediate.
    let header = merged
        .lines()
        .find(|l| l.starts_with("#CHROM\t"))
        .ok_or("missing header")?;
    let names: Vec<_> = header.split('\t').skip(9).collect();
    if names.len() != sample_count {
        return Err("unexpected bounded sample count".into());
    }
    let rows: Vec<_> = merged
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    if rows.iter().any(|r| r.len() != 9 + sample_count) {
        return Err("joint row sample cardinality".into());
    }
    let variants: Vec<_> = rows.iter().filter(|f| f[4] != "<NON_REF>").collect();
    if variants.len() != 1 {
        return Err("exactly one real SNP required".into());
    }
    let f = variants[0];
    let alt = f[4].strip_suffix(",<NON_REF>").ok_or("unsupported ALT")?;
    let keys: Vec<_> = f[8].split(':').collect();
    let samples: Vec<BTreeMap<_, _>> = f[9..]
        .iter()
        .map(|s| keys.iter().copied().zip(s.split(':')).collect())
        .collect();
    let overlap_zero = zero_depth_profile
        && insertion
        && sample_count == 3
        && merged
            .lines()
            .any(|l| l == "##source=gatk-rust-native-combine-deletion-overlap-dev-v1")
        && f[3].len() == 2
        && alt.len() == 1
        && f[3].starts_with(alt);
    if zero_depth_profile {
        if !native
            || (insertion && !overlap_zero)
            || !(matches!(sample_count, 2 | 3 | 5 | 8)
                || (remote && (3..=12).contains(&sample_count)))
            || (f[3].len() != 1 && !overlap_zero)
            || alt.len() != 1
        {
            return Err("zero-depth profile requires one bounded diploid biallelic SNP".into());
        }
        let mut zero = 0;
        for sample in &samples {
            if sample.get("DP") == Some(&"0") {
                if sample.get("GT") != Some(&"./.")
                    || sample.get("GQ") != Some(&"0")
                    || sample.get("MIN_DP") != Some(&"0")
                    || sample.get("PL") != Some(&"0,0,0,0,0,0")
                    || sample.get("AD").is_some_and(|s| *s != ".")
                    || sample.get("SB").is_some_and(|s| *s != ".")
                {
                    return Err(
                        "zero-depth profile requires explicit canonical reference evidence".into(),
                    );
                }
                zero += 1;
            }
        }
        if !(1..=if remote {
            sample_count - 2
        } else if matches!(sample_count, 5 | 8) {
            2
        } else {
            1
        })
            .contains(&zero)
        {
            return Err("zero-depth profile exceeds canonical uncovered sample budget".into());
        }
    }
    // Native entry deliberately remains narrower than the component contracts.
    let mut annotations = if native {
        for sample in &samples {
            let dp: u32 = sample.get("DP").ok_or("native DP required")?.parse()?;
            if zero_depth_profile && dp == 0 {
                continue; // Validated above; retained below for AF inference.
            }
            if dp == 0 || dp > 200 {
                return Err("native joint requires DP 1..200".into());
            }
            let pl = sample.get("PL").ok_or("native PL required")?;
            if *pl == "0,0,0,0,0,0" {
                return Err("native flat likelihoods unverified".into());
            }
        }
        let sb: Vec<_> = samples.iter().filter_map(|s| s.get("SB")).collect();
        if sb.is_empty() || sb.len() > if multi { sample_count - 1 } else { 2 } {
            return Err("one or two native SB contributors required".into());
        }
        let mut counts = Vec::new();
        for contributor in sb {
            let v: [u32; 4] = contributor
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "SB cardinality")?;
            if v.iter()
                .try_fold(0_u32, |a, &b| a.checked_add(b))
                .ok_or("SB overflow")?
                <= 2
            {
                return Err("small SB contributor unverified".into());
            }
            counts.push(v);
        }
        let (fs, sor) = strands::annotations_by_sample(&counts)?;
        format!(";FS={fs};SOR={sor}")
    } else {
        String::new()
    };
    let mut evidence = vec![quality::Evidence::Missing; sample_count];
    let mut total_depth = 0_u32;
    for (i, s) in samples.iter().enumerate() {
        if let Some(pl) = s.get("PL").filter(|p| **p != ".") {
            let depth: u32 = s.get("DP").ok_or("PL requires DP")?.parse()?;
            let pl: [u32; 6] = pl
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "six likelihoods required")?;
            evidence[i] = quality::Evidence::Present { depth, pl };
            total_depth = total_depth.checked_add(depth).ok_or("depth overflow")?;
        }
    }
    // Infer before GT projection; DP0 is not missing. The new three-sample
    // branch maps away NON_REF first, preserving the sample and its flat PL.
    let q = if remote || (zero_depth_profile && matches!(sample_count, 3 | 5 | 8)) {
        // GenotypeGVCFsEngine.callRegion merges with removeNonRef=true.
        // Retain the zero-information sample while mapping PL to REF/real ALT.
        let inputs: Vec<_> = evidence
            .iter()
            .map(|e| gatk_rust::mixed_af::Input {
                ploidy: 2,
                pl: match e {
                    quality::Evidence::Present { pl, .. } => Some(&pl[..3]),
                    quality::Evidence::Missing => None,
                },
            })
            .collect();
        let p = if overlap_zero {
            // Broad callRegion removes NON_REF before AF, retaining the flat sample.
            // This is a concrete indel: retain its established indel pseudocount.
            gatk_rust::mixed_af::calculate(&inputs, &[10.0, 0.00125], None)?
        } else if remote {
            gatk_rust::mixed_af::calculate_remote_diploid_snp(&inputs)?
        } else if sample_count == 8 {
            gatk_rust::mixed_af::calculate_diploid_snp_cohort(&inputs)?
        } else if sample_count == 5 {
            gatk_rust::mixed_af::calculate_diploid_five(&inputs)?
        } else {
            gatk_rust::mixed_af::calculate(&inputs, &[10.0, 0.01], None)?
        };
        quality::Posterior {
            qual: p.qual,
            snp_qual: p.qual,
            iterations: p.iterations,
            mle_snp_count: p.mle[0],
            mle_nonref_count: 0,
        }
    } else if sample_count >= 4 {
        quality::calculate_cohort(&evidence)?
    } else if sample_count == 3 && insertion {
        quality::calculate_indel_three(evidence.as_slice().try_into()?)?
    } else if sample_count == 3 {
        quality::calculate_three(evidence.as_slice().try_into()?)?
    } else if insertion {
        quality::calculate_indel(evidence.as_slice().try_into()?)?
    } else {
        quality::calculate(evidence.as_slice().try_into()?)?
    };
    let _convergence_iterations = q.iterations;
    if native && (q.qual < 30.0 || q.snp_qual < 30.0) {
        return Err("native low-confidence output is unverified".into());
    }
    let mut values = Vec::new();
    let mut projected_depths = Vec::new();
    let mut projected_pls = Vec::new();
    let (mut ac, mut an) = (0, 0);
    for sample in &samples {
        let args: Vec<String> = ["DP", "GQ", "MIN_DP", "PL", "AD"]
            .iter()
            .map(|k| sample.get(k).copied().unwrap_or(".").to_string())
            .collect();
        let text = if native {
            projection::project_fields_capped(&args)?
        } else {
            projection::project_fields(&args)?
        };
        let p: Vec<_> = text.split('\t').collect();
        match p[0] {
            "0/0" => an += 2,
            "0/1" => {
                an += 2;
                ac += 1;
            }
            "1/1" => {
                an += 2;
                ac += 2;
            }
            "./." => (),
            _ => return Err("unsupported genotype".into()),
        }
        if native && zero_depth_profile && sample.get("DP") == Some(&"0") {
            if p != ["./.", ".", ".", ".", "."] {
                return Err("unexpected zero-depth projection".into());
            }
            values.push("./.".to_string());
            continue; // No projected annotation evidence, but AF already used PL.
        }
        if native {
            let ad: [u32; 2] = p[4]
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "QD AD cardinality")?;
            projected_depths.push((p[0].to_string(), ad));
            let pl: [u32; 3] = p[3]
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "ExcessHet PL cardinality")?;
            projected_pls.push(pl);
        }
        values.push(if p[1] == "." {
            "./.".to_string()
        } else {
            format!("{}:{}:{}:{}:{}", p[0], p[4], p[1], p[2], p[3])
        });
    }
    if native {
        let samples: Vec<_> = projected_depths
            .iter()
            .map(|(gt, ad)| depth_annotations::Sample { gt, ad: *ad })
            .collect();
        if zero_depth_profile
            && sample_count == 3
            && (samples.iter().filter(|s| s.gt == "0/1").count() != 1
                || samples.iter().filter(|s| s.gt == "0/0").count() != samples.len() - 1)
        {
            return Err(
                "three-sample zero-depth profile requires one called SNP and covered reference"
                    .into(),
            );
        }
        let qd = if remote {
            depth_annotations::qd_remote(q.qual, &samples)?
        } else if zero_depth_profile && sample_count == 8 && samples.len() == 6 {
            depth_annotations::qd_artificial(q.qual, &samples)?
        } else if zero_depth_profile && samples.len() == 4 {
            depth_annotations::qd_cohort(q.qual, &samples)?
        } else if zero_depth_profile && samples.len() == 3 {
            depth_annotations::qd_three(q.qual, samples.as_slice().try_into()?)?
        } else if zero_depth_profile && samples.len() == 2 {
            depth_annotations::qd(q.qual, samples.as_slice().try_into()?)?
        } else if zero_depth_profile {
            let [sample] = samples.as_slice() else {
                return Err("zero-depth QD requires one called contributor".into());
            };
            if sample.gt != "0/1" {
                return Err("zero-depth profile requires heterozygous contributor".into());
            }
            let raw = depth_annotations::raw_qd_single(q.qual, sample)?;
            if raw >= 35.0 {
                return Err("zero-depth high QD unverified".into());
            }
            depth_annotations::decimal_two(raw)?
        } else if sample_count >= 4 {
            depth_annotations::qd_cohort(q.qual, &samples)?
        } else if sample_count == 3 {
            depth_annotations::qd_three(q.qual, samples.as_slice().try_into()?)?
        } else if let Some(state) = state {
            qd_annotation::annotate(q.qual, samples.as_slice().try_into()?, state)?
        } else {
            depth_annotations::qd(q.qual, samples.as_slice().try_into()?)?
        };
        let raw_mq = f[7]
            .split(';')
            .find_map(|x| x.strip_prefix("RAW_MQandDP="))
            .ok_or("missing raw MQ")?;
        let mq = depth_annotations::mq(raw_mq)?;
        // The explicit zero-depth profile counts only the called samples.
        // Other profiles still require every admitted diploid sample called.
        if an
            != 2 * if zero_depth_profile {
                projected_pls.len() as u32
            } else {
                sample_count as u32
            }
        {
            return Err("native MLEAF requires all diploid samples called".into());
        }
        let af = gatk_rust::bounded_annotations::vcf_double(f64::from(ac) / f64::from(an))?;
        annotations.push_str(&format!(";AF={af}"));
        let mleac = q.mle_snp_count;
        let frequency = (f64::from(mleac) / f64::from(an)).min(1.0);
        let mleaf = if remote {
            gatk_rust::bounded_annotations::vcf_double(frequency)?
        } else if frequency == 0.0 || frequency == 1.0 {
            format!("{frequency:.2}")
        } else {
            format!("{frequency:.3}")
        };
        annotations.push_str(&format!(";MQ={mq};QD={qd};MLEAC={mleac};MLEAF={mleaf}"));
        let eh = if remote {
            gatk_rust::bounded_annotations::excess_het_remote(&projected_pls)?
        } else if zero_depth_profile && sample_count == 8 && projected_pls.len() == 6 {
            gatk_rust::bounded_annotations::excess_het_artificial(&projected_pls)?
        } else if zero_depth_profile && projected_pls.len() == 4 {
            gatk_rust::bounded_annotations::excess_het_cohort(&projected_pls)?
        } else if zero_depth_profile && projected_pls.len() == 3 {
            gatk_rust::bounded_annotations::excess_het_three(projected_pls.as_slice().try_into()?)?
        } else if zero_depth_profile && projected_pls.len() == 2 {
            gatk_rust::bounded_annotations::excess_het(projected_pls.as_slice().try_into()?)?
        } else if zero_depth_profile {
            let [pl] = projected_pls.as_slice() else {
                return Err("zero-depth ExcessHet requires one projected contributor".into());
            };
            gatk_rust::bounded_annotations::excess_het_single(pl)?
        } else if sample_count >= 4 {
            gatk_rust::bounded_annotations::excess_het_cohort(&projected_pls)?
        } else if sample_count == 3 {
            gatk_rust::bounded_annotations::excess_het_three(projected_pls.as_slice().try_into()?)?
        } else {
            gatk_rust::bounded_annotations::excess_het(projected_pls.as_slice().try_into()?)?
        };
        annotations.push_str(&format!(";ExcessHet={eh}"));
        if multi {
            use gatk_rust::inbreeding_coeff::{Call, Sample};
            let inputs: Vec<_> = projected_pls
                .iter()
                .map(|pl| Sample {
                    call: Call::Uncalled,
                    pl: Some(*pl),
                    gq: None,
                })
                .collect();
            if let Some(value) = gatk_rust::inbreeding_coeff::annotate(&inputs)?.value {
                annotations.push_str(&format!(";InbreedingCoeff={value}"));
            }
        }
        for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"] {
            if let Some(value) = f[7]
                .split(';')
                .find_map(|term| term.strip_prefix(&format!("{key}=")))
            {
                let formatted = gatk_rust::bounded_annotations::vcf_double(value.parse()?)?;
                annotations.push_str(&format!(";{key}={formatted}"));
            }
        }
    }
    let contig = merged
        .lines()
        .find(|l| l.starts_with("##contig="))
        .ok_or("missing contig")?;
    let mut output =
        format!("##fileformat=VCFv4.2\n##source=gatk-rust-bounded-joint-dev\n{contig}\n");
    output.push_str("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in called genotypes\">\n##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total called alleles\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Input depth at the site\">\n");
    if multi {
        output.push_str("##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Likelihood-based diploid inbreeding coefficient\">\n");
    }
    if native {
        output = output.replace("gatk-rust-bounded-joint-dev", "gatk-rust-native-joint-dev");
        output.push_str("##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled two-sided Fisher strand test\">\n##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric strand odds ratio\">\n");
        output.push_str("##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Root mean square mapping quality from raw moments\">\n##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant confidence normalized by variant-sample depth\">\n");
        output.push_str("##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Rounded effective allele count from the AF model\">\n##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Model allele count divided by called allele count\">\n");
        output.push_str("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency in called genotypes\">\n##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled exact test for excess heterozygosity\">\n");
        for line in merged.lines().filter(|line| {
            ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"]
                .iter()
                .any(|key| line.starts_with(&format!("##INFO=<ID={key},")))
        }) {
            output.push_str(line);
            output.push('\n');
        }
    }
    for line in merged.lines().filter(|l| {
        l.starts_with("##FORMAT=")
            && !l.starts_with("##FORMAT=<ID=MIN_DP,")
            && (!native || !l.starts_with("##FORMAT=<ID=SB,"))
    }) {
        output.push_str(line);
        output.push('\n');
    }
    output.push_str(header);
    output.push('\n');
    // Restricted, fixed-default threshold; low-confidence result is header-only.
    if q.qual >= 30.0 && q.snp_qual >= 30.0 {
        let info = format!("AC={ac};AN={an};DP={total_depth}{annotations}");
        let info = if native {
            let mut entries: Vec<_> = info.split(';').collect();
            entries.sort_unstable();
            entries.join(";")
        } else {
            info
        };
        let qual = if sample_count >= 4 {
            depth_annotations::cohort_qual(q.qual)?
        } else {
            format!("{:.2}", q.qual)
        };
        output.push_str(&format!(
            "{}\t{}\t.\t{}\t{}\t{}\t.\t{info}\tGT:AD:DP:GQ:PL\t{}\n",
            f[0],
            f[1],
            f[3],
            alt,
            qual,
            values.join("\t")
        ));
    }
    Ok(output)
}
/// Plain VCF only, new destination and no pre-existing index sidecars.
pub fn publish(dest: &Path, output: &str) -> Result<()> {
    let name = dest
        .file_name()
        .and_then(|x| x.to_str())
        .ok_or("invalid output path")?;
    let stem = name
        .strip_suffix(".vcf")
        .filter(|s| !s.trim().is_empty())
        .ok_or("plain .vcf required")?;
    if stem.ends_with(".g") || stem.ends_with(".gvcf") {
        return Err("gVCF output unsupported".into());
    }
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = dest.as_os_str().to_os_string();
        p.push(suffix);
        match fs::symlink_metadata(Path::new(&p)) {
            Ok(_) => return Err("existing output index sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    write_new_file(dest, output.as_bytes())?;
    Ok(())
}

#[cfg(test)]
mod zero_depth_tests {
    use super::*;
    fn merged(second: &str) -> String {
        format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=900>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr1\t451\t.\tT\tA,<NON_REF>\t.\t.\tDP=24;RAW_MQandDP=86400,24\tGT:AD:DP:GQ:MIN_DP:PL:SB\t./.:12,12,0:24:99:.:465,0,465,501,501,1002:12,0,12,0\t{second}\n"
        )
    }
    #[test]
    fn five_zero_depth_counts_called_samples_from_fields() {
        let zero = "./.:.:0:0:0:0,0,0,0,0,0";
        let reference = "./.:.:30:90:30:0,90,1343,90,1343,1343";
        for (last, expected_an) in [(zero, 6), (reference, 8)] {
            let input = merged(reference)
                .replace("\tA\tB\n", "\tA\tB\tC\tD\tE\n")
                .replace(
                    &format!("{reference}\n"),
                    &format!("{reference}\t{zero}\t{reference}\t{last}\n"),
                );
            let output = native_five_zero_depth_snp(&input).unwrap();
            let row = output.lines().find(|l| !l.starts_with('#')).unwrap();
            assert!(row.contains(&format!("AN={expected_an};")));
            let mut fields: Vec<_> = input.lines().last().unwrap().split('\t').collect();
            fields[9..].reverse();
            let reordered = input.lines().take(3).collect::<Vec<_>>().join("\n")
                + "\n"
                + &fields.join("\t")
                + "\n";
            let swapped = native_five_zero_depth_snp(&reordered).unwrap();
            let values: Vec<_> = swapped
                .lines()
                .find(|l| !l.starts_with('#'))
                .unwrap()
                .split('\t')
                .collect();
            assert_eq!(&values[..9], &row.split('\t').collect::<Vec<_>>()[..9]);
            assert!(native_five_zero_depth_snp(&input.replace(reference, zero)).is_err());
            assert!(native_five_zero_depth_snp(&input.replace(zero, "./.:.:0:0:0:.")).is_err());
        }
    }
    #[test]
    fn three_zero_depth_keeps_af_but_not_called_annotations() {
        let zero = "./.:.:0:0:0:0,0,0,0,0,0";
        let reference = "./.:.:30:90:30:0,90,1343,90,1343,1343";
        let two = merged(reference);
        let input = two
            .replace("\tA\tB\n", "\tA\tB\tC\n")
            .replace(&format!("{reference}\n"), &format!("{reference}\t{zero}\n"));
        let output = native_three_zero_depth_snp(&input).unwrap();
        let row = output.lines().find(|l| !l.starts_with('#')).unwrap();
        assert!(row.contains("AC=1;AF=0.250;AN=4;"));
        assert!(row.ends_with("\t0/0:30,0:30:90:0,90,1343\t./."));
        let pair = native_joint(&two).unwrap();
        assert_ne!(
            row.split('\t').nth(5),
            pair.lines()
                .find(|l| !l.starts_with('#'))
                .unwrap()
                .split('\t')
                .nth(5)
        );
        let permuted = input.replace(
            &format!("{reference}\t{zero}"),
            &format!("{zero}\t{reference}"),
        );
        let swapped = native_three_zero_depth_snp(&permuted).unwrap();
        let fields: Vec<_> = swapped
            .lines()
            .find(|l| !l.starts_with('#'))
            .unwrap()
            .split('\t')
            .collect();
        assert_eq!(&fields[..9], &row.split('\t').collect::<Vec<_>>()[..9]);
        assert_eq!(fields[10], "./.");
        for bad in [
            "./.:.:0:1:0:0,0,0,0,0,0",
            "./.:.:0:0:0:0,1,2,3,4,5",
            "./.:.:0:0:0:.",
            "./.:.:1:0:1:0,0,0,0,0,0",
        ] {
            assert!(native_three_zero_depth_snp(&input.replace(zero, bad)).is_err());
        }
        assert!(native_three_zero_depth_snp(&input.replace(reference, zero)).is_err());
    }
    #[test]
    fn zero_depth_is_opt_in_and_not_annotation_evidence() {
        let input = merged("./.:.:0:0:0:0,0,0,0,0,0");
        assert!(
            joint_mode(&input, true, None)
                .unwrap_err()
                .to_string()
                .contains("DP 1..200")
        );
        let output = native_zero_depth_snp(&input).unwrap();
        let row = output.lines().find(|l| !l.starts_with('#')).unwrap();
        assert!(row.contains("\t458.41\t"));
        assert!(row.contains("AC=1;AF=0.500;AN=2;"));
        assert!(row.contains("MLEAF=0.500"));
        assert!(row.contains("QD=19.10"));
        assert!(row.ends_with("\t0/1:12,12:24:99:465,0,465\t./."));
        for value in [
            "./.",
            "./.:.:12:0:12:0,0,0,0,0,0",
            "./.:.:0:0:0:.",
            "./.:.:0:1:0:0,0,0,0,0,0",
            "./.:.:0:0:0:0,1,40,1,40,40",
            "./.:1,0,0:0:0:0:0,0,0,0,0,0",
        ] {
            assert!(native_zero_depth_snp(&merged(value)).is_err(), "{value}");
        }
        let high = input.replace("465,0,465,501,501,1002", "1000,0,1000,1040,1040,2080");
        assert!(
            native_zero_depth_snp(&high)
                .unwrap_err()
                .to_string()
                .contains("high QD")
        );
    }
}
