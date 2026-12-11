//! Restricted absolute-coordinate SNP diagnostic/development producer; default CLI unchanged.
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    let bundle = if a.first().is_some_and(|s| s == "--output-csi-bundle") {
        if a.len() < 2 {
            return Err("absolute native gatkrs indexer path required".into());
        }
        a.remove(0);
        Some(std::path::PathBuf::from(a.remove(0)))
    } else {
        None
    };
    if !matches!(a.len(), 3 | 4) {
        return Err("[--output-csi-bundle /absolute/gatkrs] REF BAM INTERVAL [NEW.g.vcf]".into());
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
        let text = gatk_rust::absolute_reference_dev::call_empty_hexaploid(&config)?;
        let audits = gatk_rust::reference_session::thread_audit_runs() - before;
        if audits != 1 {
            return Err("expected one full reference audit".into());
        }
        eprintln!("full reference audits: {audits}");
        if let Some(indexer) = bundle {
            gatk_rust::development_csi_bundle::publish_gvcf(target, &text, &indexer)?;
        } else {
            gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
        }
        return Ok(());
    }
    Err("[--output-csi-bundle /absolute/gatkrs] REF BAM INTERVAL NEW.g.vcf".into())
}
