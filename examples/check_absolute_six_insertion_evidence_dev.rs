//! Numeric-only isolated insertion evidence; never emits a gVCF.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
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
    let sites = bounded_caller::diagnose_single_insertion(&config)?;
    let s = &sites[0];
    let n = gatk_rust::tetraploid_caller_likelihoods::calculate_for_ploidy(&s.matrix, 6)?;
    let audits = gatk_rust::reference_session::thread_audit_runs() - before;
    if audits != 1 {
        return Err("one reference audit required".into());
    }
    println!("POS\tREF\tALT\tGT\tGQ\tAD\tPL\tEVIDENCE_COUNT");
    println!(
        "{}\t{}\t{}\t{:?}\t{}\t{:?}\t{:?}\t{}",
        s.position,
        std::str::from_utf8(&s.reference)?,
        std::str::from_utf8(&s.alternate)?,
        n.gt,
        n.gq,
        n.ad,
        n.pl,
        s.matrix[0].len()
    );
    eprintln!("full reference audits: {audits}");
    Ok(())
}
