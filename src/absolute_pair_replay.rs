//! Restricted SNP/reference products validated by input-bound replay in one reference Session.
use crate::{
    bounded_caller::{
        Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess, absolute_window,
    },
    reference_session::Session,
};
use std::{
    io::Read,
    path::{Path, PathBuf},
};
pub struct Product {
    pub reference: bool,
    pub bam: PathBuf,
    pub gvcf: PathBuf,
}
pub(crate) fn snapshot(p: &Path) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let f = std::fs::File::open(p)?;
    if !f.metadata()?.is_file() {
        return Err("regular replay file required".into());
    }
    let mut b = Vec::new();
    f.take((1 << 20) + 1).read_to_end(&mut b)?;
    if b.len() > 1 << 20 {
        return Err("small replay file budget".into());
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
    validate(start, end, products)?;
    let mut session = Session::open(reference)?;
    merge_in_session(reference, contig, start, end, products, &mut session)
}
/// Restricted balanced six-ploid SNP plus covered diploid reference, not final genotyping.
pub fn merge_hexaploid_reference(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    validate(start, end, products)?;
    let mut session = Session::open(reference)?;
    merge_profile(
        reference,
        contig,
        start,
        end,
        products,
        &mut session,
        ([6, 2], 1),
    )
}
/// Explicit homogeneous six-ploid single-SNP/reference development pair.
pub fn merge_six_pair(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    validate(start, end, products)?;
    let mut session = Session::open(reference)?;
    merge_profile(
        reference,
        contig,
        start,
        end,
        products,
        &mut session,
        ([6, 6], 1),
    )
}
/// Two independent balanced six-ploid SNPs plus covered six-ploid reference.
pub fn merge_two_snp_pair(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    validate(start, end, products)?;
    let mut session = Session::open(reference)?;
    merge_profile(
        reference,
        contig,
        start,
        end,
        products,
        &mut session,
        ([6, 6], 2),
    )
}
pub(crate) fn merge_in_session(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    session: &mut Session,
) -> Result<String, Box<dyn std::error::Error>> {
    merge_profile(
        reference,
        contig,
        start,
        end,
        products,
        session,
        ([2, 2], 1),
    )
}
pub(crate) fn merge_profile(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    session: &mut Session,
    profile: ([usize; 2], usize),
) -> Result<String, Box<dyn std::error::Error>> {
    let (ploidies, count) = profile;
    if count != 1 && !(count == 2 && ploidies == [6, 6]) {
        return Err("unsupported event count".into());
    }
    validate(start, end, products)?;
    if !matches!(ploidies, [2, 2] | [6, 2] | [6, 6]) {
        return Err("unsupported absolute pair ploidies".into());
    }
    let hexaploid = ploidies[0] == 6;
    let mut texts = Vec::new();
    let mut sources = Vec::new();
    let mut originals = Vec::new();
    for p in products {
        let csi = PathBuf::from(format!("{}.csi", p.bam.display()));
        let before = (snapshot(&p.bam)?, snapshot(&csi)?, snapshot(&p.gvcf)?);
        let config = Config {
            bam: p.bam.clone(),
            fasta: reference.to_owned(),
            intervals: Some(format!("{contig}:{start}-{end}")),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Indexed,
        };
        let expected = if p.reference {
            absolute_window::with_session(&config, session, |b, n, a, z| {
                crate::absolute_reference_dev::compute_for_ploidy(&config, b, n, a, z, ploidies[1])
            })?
        } else if count == 2 {
            crate::isolated_snp_annotations::absolute_two_snp_in_session(&config, session)?
        } else if hexaploid {
            crate::isolated_snp_annotations::absolute_hexaploid_snp_in_session(&config, session)?
        } else {
            crate::isolated_snp_annotations::absolute_snp_in_session(&config, session)?
        };
        if before.2 != expected.as_bytes() {
            return Err("absolute Caller product differs from input-bound replay".into());
        }
        // Merge the captured product bytes after exact replay, not generated replay evidence.
        texts.push(String::from_utf8(before.2.clone())?);
        sources.push(if p.reference {
            if ploidies[1] == 6 {
                "gatk-rust-absolute-six-reference-development-v1"
            } else {
                "gatk-rust-absolute-reference-development-v1"
            }
        } else if count == 2 {
            "gatk-rust-absolute-hexaploid-two-snp-development-v1"
        } else if hexaploid {
            "gatk-rust-absolute-hexaploid-snp-development-v1"
        } else {
            "gatk-rust-absolute-snp-development-v1"
        });
        originals.push((csi, before));
    }
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs.iter().position(|(n, _)| *n == contig).ok_or("contig")?;
        let len = cs[i].1;
        let w = v.record_window(contig, start, end)?;
        let b = v.fetch_acgt_window(i, start, end)?;
        let merge = if count == 2 {
            crate::offline_mixed_merge::merge_absolute_two_snp_pair
        } else if hexaploid {
            crate::offline_mixed_merge::merge_absolute_hexaploid_pair
        } else {
            crate::offline_mixed_merge::merge_absolute_snp_pair
        };
        merge(&texts, &w, contig, len, (start, end), &b, &sources).map_err(Into::into)
    })?;
    session.check_unchanged()?;
    for (p, (csi, before)) in products.iter().zip(originals) {
        if before != (snapshot(&p.bam)?, snapshot(&csi)?, snapshot(&p.gvcf)?) {
            return Err("absolute replay source changed".into());
        }
    }
    Ok(result)
}

fn validate(start: u64, end: u64, products: &[Product]) -> Result<(), Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().filter(|p| p.reference).count() != 1
        || start == 0
        || end < start
        || end - start >= 2000
    {
        return Err("absolute SNP/reference pair contract".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_contract_precedes_reference_open() {
        let error = merge(
            Path::new("nonexistent-reference-must-not-open"),
            "placeholder",
            0,
            0,
            &[],
        )
        .unwrap_err();
        assert_eq!(error.to_string(), "absolute SNP/reference pair contract");
        let error = merge_hexaploid_reference(
            Path::new("nonexistent-reference-must-not-open"),
            "placeholder",
            0,
            0,
            &[],
        )
        .unwrap_err();
        assert_eq!(error.to_string(), "absolute SNP/reference pair contract");
    }
}
