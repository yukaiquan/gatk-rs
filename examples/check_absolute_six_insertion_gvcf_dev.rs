//! Isolated verified plain gVCF publisher; no public CLI admission.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 4 {
        return Err("REF BAM INTERVAL NEW.g.vcf".into());
    }
    let target = std::path::Path::new(&a[3]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let before = gatk_rust::reference_session::thread_audit_runs();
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
    let text = gatk_rust::absolute_deletion_gvcf_dev::insertion_call(&config)?;
    let audits = gatk_rust::reference_session::thread_audit_runs() - before;
    if audits != 1 {
        return Err("one full reference audit required".into());
    }
    gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    eprintln!("full reference audits: {audits}");
    Ok(())
}
