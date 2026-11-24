//! Explicit Rust producer workflow. No subprocesses, provenance spoofing or fallback.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::path::Path;
fn snp(bam: &str, reference: &str, interval: &str) -> Result<String, Box<dyn std::error::Error>> {
    gatk_rust::isolated_snp_annotations::call(&Config {
        bam: bam.into(),
        fasta: reference.into(),
        intervals: Some(interval.into()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    })
}
fn reference(bam: &str, fasta: &str, interval: &str) -> Result<String, Box<dyn std::error::Error>> {
    let (contig, range) = interval.split_once(':').ok_or("explicit interval")?;
    let (start, end) = range.split_once('-').ok_or("explicit range")?;
    gatk_rust::reference_confidence_bam::call_joint_reference(
        Path::new(bam),
        Path::new(fasta),
        contig,
        start.parse()?,
        end.parse()?,
    )
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() == 5 && a[0] == "reference" {
        if !a[4].ends_with(".g.vcf") {
            return Err("reference output must be .g.vcf".into());
        }
        let out = reference(&a[2], &a[1], &a[3])?;
        for suffix in ["", ".idx", ".tbi", ".csi"] {
            if std::fs::symlink_metadata(format!("{}{suffix}", a[4])).is_ok() {
                return Err("output or sidecar exists".into());
            }
        }
        return gatk_rust::output_pair::write_new_file(Path::new(&a[4]), out.as_bytes())
            .map_err(Into::into);
    }
    let sources = if a.len() == 7 && a[0] == "bam" {
        vec![
            snp(&a[4], &a[1], &a[3])?,
            snp(&a[5], &a[1], &a[3])?,
            reference(&a[6], &a[1], &a[3])?,
        ]
    } else if a.len() == 6 && matches!(a[0].as_str(), "merge" | "joint") {
        a[3..]
            .iter()
            .map(|p| native::read_small(Path::new(p)))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        return Err("reference REF BAM INTERVAL NEW.g.vcf | merge|joint REF NEW.vcf SNP.g.vcf SNP.g.vcf REFERENCE.g.vcf (any order) | bam REF NEW.vcf INTERVAL SNP.bam SNP.bam REFERENCE.bam".into());
    };
    let fasta = native::read_small(Path::new(&a[1]))?;
    let merged = native::merge_rust_three(&fasta, [&sources[0], &sources[1], &sources[2]])?;
    let output = if a[0] == "merge" {
        merged
    } else {
        joint::native_three_joint(&merged)?
    };
    joint::publish(Path::new(&a[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("rust_joint_dev: {e}");
        std::process::exit(2);
    }
}
