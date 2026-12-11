//! Numeric-only deletion stage. No gVCF publication or default CLI admission.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("REF BAM INTERVAL (numeric stage only)".into());
    }
    let config = Config {
        fasta: a[0].clone().into(),
        bam: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        clipping: Clipping::DisjointIndel,
        evidence: EvidenceProfile::QuietInterval,
        inactive: InactivePolicy::CoveredReference,
        pcr_model: PcrModel::Conservative,
        read_access: ReadAccess::Scan,
    };
    print!(
        "{}",
        gatk_rust::deletion_annotations_dev::variant_row(&config)?
    );
    Ok(())
}
