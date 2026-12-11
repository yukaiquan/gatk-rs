//! Explicit two-six-ploid absolute development merge, admission by exact Caller replay.
//! Existing three-sample and public CLI contracts remain separate.
use crate::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{
    io::Read,
    path::{Path, PathBuf},
};
pub struct Product {
    pub deletion: bool,
    pub bam: PathBuf,
    pub gvcf: PathBuf,
}
/// Separate insertion roles: never relabel an insertion as a deletion producer.
pub struct InsertionProduct {
    pub insertion: bool,
    pub bam: PathBuf,
    pub gvcf: PathBuf,
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum MergeKind {
    Deletion,
    Overlap,
    Insertion,
}
pub fn merge_insertion(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[InsertionProduct],
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.insertion).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute six-ploid insertion pair/window budget".into());
    }
    // The existing private transport uses this boolean solely as the primary
    // event role. MergeKind determines the actual producer and event contract.
    let products: Vec<_> = products
        .iter()
        .map(|p| Product {
            deletion: p.insertion,
            bam: p.bam.clone(),
            gvcf: p.gvcf.clone(),
        })
        .collect();
    let mut session = crate::reference_session::Session::open(reference)?;
    merge_in_session(
        reference,
        contig,
        start,
        end,
        &products,
        &mut session,
        MergeKind::Insertion,
    )
}
fn snapshot(p: &Path) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let f = std::fs::File::open(p)?;
    if !f.metadata()?.is_file() {
        return Err("regular input required".into());
    }
    let mut b = Vec::new();
    f.take((1 << 20) + 1).read_to_end(&mut b)?;
    if b.len() > 1 << 20 {
        return Err("replay byte budget".into());
    }
    Ok(b)
}
pub fn merge(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.deletion).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute six-ploid deletion pair/window budget".into());
    }
    let mut session = crate::reference_session::Session::open(reference)?;
    merge_in_session(
        reference,
        contig,
        start,
        end,
        products,
        &mut session,
        MergeKind::Deletion,
    )
}
/// Separate development contract: `deletion=false` denotes a replayed SNP, not reference.
pub fn merge_overlap(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.deletion).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute six-ploid overlap pair/window budget".into());
    }
    let mut session = crate::reference_session::Session::open(reference)?;
    merge_in_session(
        reference,
        contig,
        start,
        end,
        products,
        &mut session,
        MergeKind::Overlap,
    )
}

fn merge_in_session(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    session: &mut crate::reference_session::Session,
    kind: MergeKind,
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.deletion).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute six-ploid deletion pair/window budget".into());
    }
    let mut texts = Vec::new();
    let mut sources = Vec::new();
    let mut originals = Vec::new();
    for p in products {
        let csi = PathBuf::from(format!("{}.csi", p.bam.display()));
        let bam = snapshot(&p.bam)?;
        let index = snapshot(&csi)?;
        let text = String::from_utf8(snapshot(&p.gvcf)?)?;
        let config = Config {
            fasta: reference.to_owned(),
            bam: p.bam.clone(),
            intervals: Some(format!("{contig}:{start}-{end}")),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Indexed,
        };
        let (expected, source) = if p.deletion && kind == MergeKind::Insertion {
            (
                crate::absolute_deletion_gvcf_dev::insertion_call_in_session(&config, session)?,
                "gatk-rust-absolute-six-insertion-development-v1",
            )
        } else if p.deletion {
            (
                crate::absolute_deletion_gvcf_dev::call_in_session(&config, session)?,
                "gatk-rust-absolute-six-deletion-development-v1",
            )
        } else if kind == MergeKind::Overlap {
            (
                crate::isolated_snp_annotations::absolute_hexaploid_snp_in_session(
                    &config, session,
                )?,
                "gatk-rust-absolute-hexaploid-snp-development-v1",
            )
        } else {
            (
                crate::bounded_caller::absolute_window::with_session(
                    &config,
                    session,
                    |b, n, a, z| {
                        crate::absolute_reference_dev::compute_for_ploidy(&config, b, n, a, z, 6)
                    },
                )?,
                "gatk-rust-absolute-six-reference-development-v1",
            )
        };
        if text != expected || !text.lines().any(|l| l == format!("##source={source}")) {
            return Err("product/replay or selected source mismatch".into());
        }
        originals.push((bam, index, csi, text.as_bytes().to_vec()));
        texts.push(text);
        sources.push(source);
    }
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs.iter().position(|(n, _)| *n == contig).ok_or("contig")?;
        let length = cs[i].1;
        let w = v.record_window(contig, start, end)?;
        let bases = v.fetch_acgt_window(i, start, end)?;
        let merge = if kind == MergeKind::Insertion {
            crate::offline_mixed_merge::merge_six_insertion_pair
        } else if kind == MergeKind::Overlap {
            crate::offline_mixed_merge::merge_six_deletion_overlap
        } else {
            crate::offline_mixed_merge::merge_six_deletion_pair
        };
        merge(&texts, &w, contig, length, (start, end), &bases, &sources).map_err(Into::into)
    })?;
    session.check_unchanged()?;
    for (p, (bam, index, csi, text)) in products.iter().zip(originals) {
        if snapshot(&p.bam)? != bam || snapshot(&csi)? != index || snapshot(&p.gvcf)? != text {
            return Err("replay source changed".into());
        }
    }
    Ok(result)
}

/// Isolated plain final stage. Parse persisted bytes only after exact source replay.
pub fn genotype(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    merged: &Path,
) -> Result<String, Box<dyn std::error::Error>> {
    genotype_profile(
        reference,
        contig,
        start,
        end,
        products,
        merged,
        MergeKind::Deletion,
    )
}
/// Separate overlap final path; never admits SNP products to the old reference role.
pub fn genotype_overlap(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    merged: &Path,
) -> Result<String, Box<dyn std::error::Error>> {
    genotype_profile(
        reference,
        contig,
        start,
        end,
        products,
        merged,
        MergeKind::Overlap,
    )
}
/// Plain final insertion path, only after exact original Caller and merge replay.
pub fn genotype_insertion(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[InsertionProduct],
    merged: &Path,
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.insertion).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute six-ploid insertion pair/window budget".into());
    }
    let products: Vec<_> = products
        .iter()
        .map(|p| Product {
            deletion: p.insertion,
            bam: p.bam.clone(),
            gvcf: p.gvcf.clone(),
        })
        .collect();
    genotype_profile(
        reference,
        contig,
        start,
        end,
        &products,
        merged,
        MergeKind::Insertion,
    )
}
fn genotype_profile(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    merged: &Path,
    kind: MergeKind,
) -> Result<String, Box<dyn std::error::Error>> {
    let original = snapshot(merged)?;
    let text = std::str::from_utf8(&original)?;
    let mut session = crate::reference_session::Session::open(reference)?;
    let replay = merge_in_session(reference, contig, start, end, products, &mut session, kind)?;
    if replay != text {
        return Err(if kind == MergeKind::Insertion {
            "persisted insertion merge/replay mismatch"
        } else {
            "persisted deletion merge/replay mismatch"
        }
        .into());
    }
    let parsed = session.request(|v| {
        let w = v.record_window(contig, start, end)?;
        if kind == MergeKind::Insertion {
            crate::combined_block_input::parse_insertion_output(text, &w, start, end)
                .map_err(Into::into)
        } else {
            crate::combined_block_input::parse_with_singletons(text, &w, start, end)
                .map_err(Into::into)
        }
    })?;
    // The parser has verified every shadow against the originating REF span,
    // including per-sample PL/AD. Count actual deleted bases, not a fixed 1D.
    let shadows = if matches!(kind, MergeKind::Deletion | MergeKind::Overlap) {
        let variant = parsed
            .records
            .iter()
            .find(|r| r.kind == crate::combined_block_input::Kind::Variant && r.reference.len() > 1)
            .ok_or("deletion variant missing")?;
        if !(2..=3).contains(&variant.reference.len()) {
            return Err("bounded one/two-base deletion required".into());
        }
        // The terminal SNP occupies one deleted base; other bases remain pure shadows.
        variant.reference.len() - 1 - usize::from(kind == MergeKind::Overlap)
    } else {
        0
    };
    if parsed.ploidies != [6, 6]
        || parsed
            .records
            .iter()
            .filter(|r| r.kind == crate::combined_block_input::Kind::Variant)
            .count()
            != if kind == MergeKind::Overlap { 2 } else { 1 }
        || parsed
            .records
            .iter()
            .filter(|r| r.kind == crate::combined_block_input::Kind::DeletionShadow)
            .count()
            != shadows
    {
        return Err(if kind == MergeKind::Insertion {
            "six-ploid insertion final record profile mismatch"
        } else if kind == MergeKind::Overlap {
            "six-ploid overlap final record profile mismatch"
        } else {
            "one six-ploid deletion and covered reference pair required"
        }
        .into());
    }
    let contigs = session.request(|v| {
        Ok(v.contigs()
            .iter()
            .map(|(n, l)| (n.to_string(), *l))
            .collect::<Vec<_>>())
    })?;
    let output = crate::absolute_pair_genotype::render(
        text,
        &parsed,
        &contigs,
        if kind == MergeKind::Insertion {
            "gatk-rust-absolute-six-insertion-final-development-v1"
        } else if kind == MergeKind::Overlap {
            "gatk-rust-absolute-six-overlap-final-development-v1"
        } else {
            "gatk-rust-absolute-six-deletion-final-development-v1"
        },
        false,
    )?;
    session.check_unchanged()?;
    if snapshot(merged)? != original {
        return Err(if kind == MergeKind::Insertion {
            "persisted insertion merge changed"
        } else {
            "persisted deletion merge changed"
        }
        .into());
    }
    if output.len() > 1 << 20 {
        return Err("final output budget".into());
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_pair_fails_before_files() {
        assert_eq!(
            merge(Path::new("absent"), "test", 0, 10, &[])
                .unwrap_err()
                .to_string(),
            "absolute six-ploid deletion pair/window budget"
        );
    }
}
