//! Joint two-SNP diagnostic emission, not public HaplotypeCaller.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 4 {
        return Err("BAM FASTA CONTIG:START-END NEW.g.vcf".into());
    }
    if !a[3].ends_with(".g.vcf") {
        return Err("uncompressed .g.vcf output required".into());
    }
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        if std::fs::symlink_metadata(format!("{}{suffix}", a[3])).is_ok() {
            return Err("output or sidecar exists".into());
        }
    }
    let config = Config {
        bam: a[0].clone().into(),
        fasta: a[1].clone().into(),
        intervals: Some(a[2].clone()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let output = gatk_rust::isolated_snp_annotations::shared_diagnostic_gvcf(&config)?;
    gatk_rust::output_pair::write_new_file(Path::new(&a[3]), output.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
