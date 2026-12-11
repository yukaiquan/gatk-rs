//! Data-row comparison only; no file publisher.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("REF BAM INTERVAL (numeric evidence only)".into());
    }
    let config = Config {
        fasta: a[0].clone().into(),
        bam: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        clipping: Clipping::DisjointIndel,
        evidence: EvidenceProfile::QuietInterval,
        inactive: InactivePolicy::CoveredReference,
        pcr_model: PcrModel::Conservative,
        read_access: ReadAccess::Indexed,
    };
    let text = gatk_rust::absolute_deletion_gvcf_dev::records(&config)?;
    print!("{text}");
    Ok(())
}
