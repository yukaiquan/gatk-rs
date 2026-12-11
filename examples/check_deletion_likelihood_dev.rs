//! Numeric-only deletion stage. No gVCF publication or default CLI admission.
use gatk_rust::{
    bounded_caller::{
        self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
    },
    nonref_likelihoods,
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
    let (_, sites) = bounded_caller::call_with_allele_evidence(&config)?;
    if sites.len() != 1 {
        return Err("one independently assembled event required".into());
    }
    let s = &sites[0];
    if s.reference.len() != 2
        || s.alternate.len() != 1
        || s.reference[0] != s.alternate[0]
        || s.reference[0] == s.reference[1]
    {
        return Err("one anchored non-homopolymer base deletion required".into());
    }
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
