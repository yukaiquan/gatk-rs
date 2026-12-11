//! Isolated three-product contracts: covered reference plus balanced SNPs and empty or 2/6 SNPs.
use crate::{
    absolute_pair_replay::{self, Product, snapshot},
    bounded_caller::{Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess},
    reference_session::Session,
};
use std::path::{Path, PathBuf};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Role {
    TwoSnps,
    Covered,
    Empty,
    Dosage,
}
pub struct Input {
    pub role: Role,
    pub bam: PathBuf,
    pub gvcf: PathBuf,
}
fn validate(window: (u64, u64), inputs: &[Input]) -> Result<()> {
    validate_profile(window, inputs, false)
}
fn validate_profile(window: (u64, u64), inputs: &[Input], dosage: bool) -> Result<()> {
    let (start, end) = window;
    if inputs.len() != 3
        || start == 0
        || end < start
        || end - start >= 2000
        || [
            Role::TwoSnps,
            Role::Covered,
            if dosage { Role::Dosage } else { Role::Empty },
        ]
        .iter()
        .any(|r| inputs.iter().filter(|p| p.role == *r).count() != 1)
    {
        return Err("three distinct roles and one bounded complete window required".into());
    }
    Ok(())
}
pub fn merge(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
) -> Result<String> {
    validate(window, inputs)?;
    let mut session = Session::open(reference)?;
    merge_in_session(reference, contig, window, inputs, &mut session)
}
fn merge_in_session(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    session: &mut Session,
) -> Result<String> {
    validate(window, inputs)?;
    let (start, end) = window;
    let before = inputs
        .iter()
        .map(|p| {
            Ok((
                snapshot(&p.bam)?,
                snapshot(Path::new(&format!("{}.csi", p.bam.display())))?,
                snapshot(&p.gvcf)?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let pair = inputs
        .iter()
        .filter(|p| p.role != Role::Empty)
        .map(|p| Product {
            reference: p.role == Role::Covered,
            bam: p.bam.clone(),
            gvcf: p.gvcf.clone(),
        })
        .collect::<Vec<_>>();
    // Existing pair validator checks each source against independent BAM replay.
    // Its merged string is not used as input to the trio merge.
    absolute_pair_replay::merge_profile(
        reference,
        contig,
        start,
        end,
        &pair,
        session,
        ([6, 6], 2),
    )?;
    let empty_index = inputs.iter().position(|p| p.role == Role::Empty).unwrap();
    let empty = &inputs[empty_index];
    let config = Config {
        fasta: reference.to_owned(),
        bam: empty.bam.clone(),
        intervals: Some(format!("{contig}:{start}-{end}")),
        clipping: Clipping::DisjointIndel,
        evidence: EvidenceProfile::QuietInterval,
        inactive: InactivePolicy::CoveredReference,
        pcr_model: PcrModel::Conservative,
        read_access: ReadAccess::Indexed,
    };
    let expected = crate::absolute_reference_dev::empty_in_session(&config, session)?;
    if expected.as_bytes() != before[empty_index].2 {
        return Err("empty Caller product differs from independent replay".into());
    }
    let texts = before
        .iter()
        .map(|p| String::from_utf8(p.2.clone()))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let result = merge_texts(contig, window, inputs, &texts, session)?;
    session.check_unchanged()?;
    for (p, old) in inputs.iter().zip(before) {
        if old
            != (
                snapshot(&p.bam)?,
                snapshot(Path::new(&format!("{}.csi", p.bam.display())))?,
                snapshot(&p.gvcf)?,
            )
        {
            return Err("trio source changed during replay".into());
        }
    }
    Ok(result)
}

fn merge_texts(
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    texts: &[String],
    session: &mut Session,
) -> Result<String> {
    let (start, end) = window;
    let sources = inputs
        .iter()
        .map(|p| match p.role {
            Role::TwoSnps => "gatk-rust-absolute-hexaploid-two-snp-development-v1",
            Role::Covered => "gatk-rust-absolute-six-reference-development-v1",
            Role::Empty => "gatk-rust-absolute-empty-six-development-v1",
            Role::Dosage => "gatk-rust-absolute-hexaploid-two-dosage-development-v1",
        })
        .collect::<Vec<_>>();
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs.iter().position(|(n, _)| *n == contig).ok_or("contig")?;
        let length = cs[i].1;
        let w = v.record_window(contig, start, end)?;
        let bases = v.fetch_acgt_window(i, start, end)?;
        let merge = if inputs.iter().any(|p| p.role == Role::Dosage) {
            crate::offline_mixed_merge::merge_absolute_dosage_trio
        } else {
            crate::offline_mixed_merge::merge_absolute_empty_trio
        };
        merge(texts, &w, contig, length, window, &bases, &sources).map_err(Into::into)
    })?;
    Ok(result)
}
/// Complete sequential BGZF read plus finite CSI layout association; not random access.
pub fn merge_csi(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
) -> Result<String> {
    with_csi_merge(reference, contig, window, inputs, |_, result| Ok(result))
}
fn with_csi_merge(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    finish: impl FnOnce(&mut Session, String) -> Result<String>,
) -> Result<String> {
    with_csi_merge_profile(reference, contig, window, inputs, false, finish)
}
/// Isolated native-input two-contributor merge; no finalization admission.
pub fn merge_dosage_csi(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
) -> Result<String> {
    with_csi_merge_profile(reference, contig, window, inputs, true, |_, text| Ok(text))
}
fn with_csi_merge_profile(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    dosage: bool,
    finish: impl FnOnce(&mut Session, String) -> Result<String>,
) -> Result<String> {
    validate_profile(window, inputs, dosage)?;
    let mut originals = Vec::new();
    let mut texts = Vec::new();
    for p in inputs {
        let name = p.gvcf.to_str().ok_or("gVCF path")?;
        if !name.ends_with(".g.vcf.gz") {
            return Err("explicit CSI requires .g.vcf.gz".into());
        }
        for suffix in [".tbi", ".idx"] {
            match std::fs::symlink_metadata(format!("{name}{suffix}")) {
                Ok(_) => return Err("ambiguous gVCF sidecar".into()),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
                Err(e) => return Err(e.into()),
            }
        }
        let original = (
            snapshot(&p.bam)?,
            snapshot(Path::new(&format!("{}.csi", p.bam.display())))?,
            snapshot(&p.gvcf)?,
            snapshot(Path::new(&format!("{name}.csi")))?,
        );
        texts.push(crate::csi_association::read_snapshots(
            &original.2,
            &original.3,
        )?);
        originals.push(original);
    }
    let mut session = Session::open(reference)?;
    for (p, text) in inputs.iter().zip(&texts) {
        let config = Config {
            fasta: reference.to_owned(),
            bam: p.bam.clone(),
            intervals: Some(format!("{contig}:{}-{}", window.0, window.1)),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Indexed,
        };
        let expected = match p.role {
            Role::TwoSnps => {
                crate::isolated_snp_annotations::absolute_two_snp_in_session(&config, &mut session)?
            }
            Role::Covered => crate::bounded_caller::absolute_window::with_session(
                &config,
                &mut session,
                |b, n, a, z| {
                    crate::absolute_reference_dev::compute_for_ploidy(&config, b, n, a, z, 6)
                },
            )?,
            Role::Empty => crate::absolute_reference_dev::empty_in_session(&config, &mut session)?,
            Role::Dosage => crate::isolated_snp_annotations::absolute_two_dosage_in_session(
                &config,
                &mut session,
            )?,
        };
        if *text != expected {
            return Err("compressed Caller product differs from input-bound replay".into());
        }
    }
    let result = merge_texts(contig, window, inputs, &texts, &mut session)?;
    let result = finish(&mut session, result)?;
    session.check_unchanged()?;
    for (p, old) in inputs.iter().zip(originals) {
        if old
            != (
                snapshot(&p.bam)?,
                snapshot(Path::new(&format!("{}.csi", p.bam.display())))?,
                snapshot(&p.gvcf)?,
                snapshot(Path::new(&format!("{}.csi", p.gvcf.display())))?,
            )
        {
            return Err("compressed trio source or CSI changed".into());
        }
    }
    Ok(result)
}

/// Standalone finalization of independently read, exact-replayed trio merge bytes.
/// No public CLI admission; only the existing complete two-SNP trio contract.
pub fn genotype(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    merged: &Path,
) -> Result<String> {
    validate(window, inputs)?;
    let original = snapshot(merged)?;
    let text = String::from_utf8(original.clone())?;
    let mut session = Session::open(reference)?;
    let expected = merge_in_session(reference, contig, window, inputs, &mut session)?;
    if text != expected {
        return Err("persisted trio merge/replay mismatch".into());
    }
    let report = render_final(&text, contig, window, &mut session)?;
    session.check_unchanged()?;
    if snapshot(merged)? != original {
        return Err("merged file changed".into());
    }
    if report.len() > 1 << 20 {
        return Err("output budget".into());
    }
    Ok(report)
}

fn render_final(
    text: &str,
    contig: &str,
    window: (u64, u64),
    session: &mut Session,
) -> Result<String> {
    render_final_profile(text, contig, window, session, false)
}
fn render_final_profile(
    text: &str,
    contig: &str,
    window: (u64, u64),
    session: &mut Session,
    dosage: bool,
) -> Result<String> {
    // Parse persisted bytes, not the replay output or any external oracle.
    let parsed = session.request(|v| {
        let w = v.record_window(contig, window.0, window.1)?;
        crate::combined_block_input::parse_with_singletons(text, &w, window.0, window.1)
            .map_err(Into::into)
    })?;
    if parsed.ploidies != [6, 6, 6]
        || parsed
            .records
            .iter()
            .filter(|r| r.kind == crate::combined_block_input::Kind::Variant)
            .count()
            != 2
        || parsed
            .records
            .iter()
            .any(|r| r.kind == crate::combined_block_input::Kind::DeletionShadow)
    {
        return Err("two SNP six-ploid replay-bound trio only".into());
    }
    let contigs = session.request(|v| {
        Ok(v.contigs()
            .iter()
            .map(|(n, l)| (n.to_string(), *l))
            .collect::<Vec<_>>())
    })?;
    let report = crate::absolute_pair_genotype::render(
        text,
        &parsed,
        &contigs,
        if dosage {
            "gatk-rust-absolute-dosage-trio-final-development-v1"
        } else {
            "gatk-rust-absolute-empty-trio-final-development-v1"
        },
        true,
    )?;
    if report.len() > 1 << 20 {
        return Err("output budget".into());
    }
    Ok(report)
}
/// Complete compressed merge and Caller receipt input; no random-access claim.
pub fn genotype_csi(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    merged: &Path,
) -> Result<String> {
    genotype_csi_profile(reference, contig, window, inputs, merged, false)
}
/// Isolated dosage trio; exact persisted merge replay is required before inference.
pub fn genotype_dosage_csi(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    merged: &Path,
) -> Result<String> {
    genotype_csi_profile(reference, contig, window, inputs, merged, true)
}
fn genotype_csi_profile(
    reference: &Path,
    contig: &str,
    window: (u64, u64),
    inputs: &[Input],
    merged: &Path,
    dosage: bool,
) -> Result<String> {
    validate_profile(window, inputs, dosage)?;
    let name = merged.to_str().ok_or("merged path")?;
    if !name.ends_with(".g.vcf.gz") {
        return Err("explicit CSI requires .g.vcf.gz".into());
    }
    for suffix in [".tbi", ".idx"] {
        match std::fs::symlink_metadata(format!("{name}{suffix}")) {
            Ok(_) => return Err("ambiguous merged sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    let index = PathBuf::from(format!("{name}.csi"));
    let original = (snapshot(merged)?, snapshot(&index)?);
    let text = crate::csi_association::read_snapshots(&original.0, &original.1)?;
    with_csi_merge_profile(
        reference,
        contig,
        window,
        inputs,
        dosage,
        |session, expected| {
            if text != expected {
                return Err("persisted compressed trio merge/replay mismatch".into());
            }
            let report = render_final_profile(&text, contig, window, session, dosage)?;
            session.check_unchanged()?;
            if original != (snapshot(merged)?, snapshot(&index)?) {
                return Err("merged BGZF/CSI changed".into());
            }
            Ok(report)
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_roles_and_window_do_not_open_inputs_or_reference() {
        let input = |role| Input {
            role,
            bam: "must-not-open.bam".into(),
            gvcf: "must-not-open.g.vcf".into(),
        };
        for (window, inputs) in [
            (
                (1, 10),
                vec![
                    input(Role::TwoSnps),
                    input(Role::Covered),
                    input(Role::Covered),
                ],
            ),
            (
                (0, 10),
                vec![
                    input(Role::TwoSnps),
                    input(Role::Covered),
                    input(Role::Empty),
                ],
            ),
        ] {
            let before = crate::reference_session::thread_audit_runs();
            let err = merge(
                Path::new("must-not-open.fa"),
                "placeholder",
                window,
                &inputs,
            )
            .unwrap_err();
            assert_eq!(
                err.to_string(),
                "three distinct roles and one bounded complete window required"
            );
            assert_eq!(crate::reference_session::thread_audit_runs(), before);
        }
    }
}

#[cfg(test)]
mod profile_tests {
    use super::*;
    fn inputs(roles: &[Role]) -> Vec<Input> {
        roles
            .iter()
            .map(|&role| Input {
                role,
                bam: PathBuf::new(),
                gvcf: PathBuf::new(),
            })
            .collect()
    }
    #[test]
    fn old_and_dosage_contracts_do_not_fall_back() {
        let old = inputs(&[Role::TwoSnps, Role::Covered, Role::Empty]);
        let new = inputs(&[Role::Dosage, Role::TwoSnps, Role::Covered]);
        assert!(validate((1, 1001), &old).is_ok());
        assert!(validate((1, 1001), &new).is_err());
        assert!(validate_profile((1, 1001), &new, true).is_ok());
        assert!(validate_profile((1, 1001), &old, true).is_err());
        let before = crate::reference_session::thread_audit_runs();
        for error in [
            genotype_csi(
                Path::new("absent.fa"),
                "placeholder",
                (1, 1001),
                &new,
                Path::new("absent.g.vcf.gz"),
            )
            .unwrap_err(),
            genotype_dosage_csi(
                Path::new("absent.fa"),
                "placeholder",
                (1, 1001),
                &old,
                Path::new("absent.g.vcf.gz"),
            )
            .unwrap_err(),
        ] {
            assert_eq!(
                error.to_string(),
                "three distinct roles and one bounded complete window required"
            );
        }
        assert_eq!(before, crate::reference_session::thread_audit_runs());
        assert!(
            validate_profile(
                (1, 1001),
                &inputs(&[Role::Dosage, Role::Dosage, Role::Covered]),
                true
            )
            .is_err()
        );
        for window in [(0, 1), (10, 9), (1, 2001)] {
            assert!(validate_profile(window, &new, true).is_err());
        }
    }
}
