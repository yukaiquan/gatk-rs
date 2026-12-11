//! Diagnostic data rows only; not an admitted gVCF producer.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn run() -> Result<String, Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("BAM FASTA CONTIG:START-END".into());
    }
    gatk_rust::isolated_snp_annotations::overlap_diagnostic_records(&Config {
        bam: a[0].clone().into(),
        fasta: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    })
}
fn main() {
    match run() {
        Ok(s) => print!("{s}"),
        Err(e) => {
            eprintln!("overlap_annotation_dev: {e}");
            std::process::exit(2)
        }
    }
}
