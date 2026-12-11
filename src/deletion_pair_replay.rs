//! Explicit two-diploid development merge, admission by exact Caller replay.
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
        || end - start >= 4096
    {
        return Err("diploid deletion pair/window budget".into());
    }
    let mut session = crate::reference_session::Session::open(reference)?;
    let mut texts = Vec::new();
    let mut sources = Vec::new();
    let mut originals = Vec::new();
    for p in products {
        let bam = snapshot(&p.bam)?;
        let text = String::from_utf8(snapshot(&p.gvcf)?)?;
        let config = Config {
            fasta: reference.to_owned(),
            bam: p.bam.clone(),
            intervals: Some(format!("{contig}:{start}-{end}")),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Scan,
        };
        let (expected, source) = if p.deletion {
            (
                crate::deletion_annotations_dev::call(&config)?,
                "gatk-rust-single-deletion-development",
            )
        } else {
            (
                crate::rust_caller_replay::produce(&config, 2)?,
                "gatk-rust-reference-only-development",
            )
        };
        if text != expected || !text.lines().any(|l| l == format!("##source={source}")) {
            return Err("product/replay or selected source mismatch".into());
        }
        originals.push((bam, text.as_bytes().to_vec()));
        texts.push(text);
        sources.push(source);
    }
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs.iter().position(|(n, _)| *n == contig).ok_or("contig")?;
        let length = cs[i].1;
        let w = v.record_window(contig, start, end)?;
        let bases = v.fetch_acgt_window(i, start, end)?;
        crate::offline_mixed_merge::merge_deletion_pair(
            &texts,
            &w,
            contig,
            length,
            (start, end),
            &bases,
            &sources,
        )
        .map_err(Into::into)
    })?;
    session.check_unchanged()?;
    for (p, (bam, text)) in products.iter().zip(originals) {
        if snapshot(&p.bam)? != bam || snapshot(&p.gvcf)? != text {
            return Err("replay source changed".into());
        }
    }
    Ok(result)
}
