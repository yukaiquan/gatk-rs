//! Restricted absolute-coordinate SNP diagnostic/development producer; default CLI unchanged.
use gatk_rust::{
    bounded_caller::{
        self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
    },
    nonref_likelihoods,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if !matches!(a.len(), 3 | 4) {
        return Err("REF BAM INTERVAL [NEW.g.vcf]".into());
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
    if a.len() == 4 {
        let target = std::path::Path::new(&a[3]);
        if target.symlink_metadata().is_ok() {
            return Err("output exists".into());
        }
        let before = gatk_rust::reference_session::thread_audit_runs();
        let text = gatk_rust::isolated_snp_annotations::absolute_snp_gvcf(&config)?;
        let audits = gatk_rust::reference_session::thread_audit_runs() - before;
        if audits != 1 {
            return Err("expected one full reference audit".into());
        }
        eprintln!("full reference audits: {audits}");
        gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
        return Ok(());
    }
    let sites = bounded_caller::diagnose(&config)?;
    if sites.len() != 1 {
        return Err("one independently assembled event required".into());
    }
    let s = &sites[0];
    let n = nonref_likelihoods::from_biallelic(&s.matrix)?;
    println!("POS\tREF\tALT\tGT\tGQ_UNCAPPED\tAD\tPL\tEVIDENCE_COUNT");
    println!(
        "{}\t{}\t{}\t{:?}\t{}\t{:?}\t{:?}\t{}",
        s.position,
        std::str::from_utf8(&s.reference)?,
        std::str::from_utf8(&s.alternate)?,
        n.genotype,
        n.gq,
        n.ad,
        n.pl,
        n.evidence_count
    );
    Ok(())
}
