//! Research data rows only; never publishes a gVCF.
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
    let before = gatk_rust::reference_session::thread_audit_runs();
    let rows = gatk_rust::absolute_deletion_gvcf_dev::insertion_records(&config)?;
    let audits = gatk_rust::reference_session::thread_audit_runs() - before;
    if audits != 1 {
        return Err("one audit required".into());
    }
    print!("{rows}");
    eprintln!("full reference audits: {audits}");
    Ok(())
}
