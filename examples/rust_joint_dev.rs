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
    let sources = if a.first().is_some_and(|s| s == "bam") && (7..=11).contains(&a.len()) {
        let (contributors, paths) = if a[4] == "--contributors" {
            (a[5].parse::<usize>()?, &a[6..])
        } else {
            (2, &a[4..])
        };
        if !(1..=2).contains(&contributors) || !(3..=5).contains(&paths.len()) {
            return Err(
                "BAM mode requires three to five samples and one or two explicit SNP contributors"
                    .into(),
            );
        }
        paths
            .iter()
            .enumerate()
            .map(|(i, bam)| {
                if i < contributors {
                    snp(bam, &a[1], &a[3])
                } else {
                    reference(bam, &a[1], &a[3])
                }
            })
            .collect::<Result<Vec<_>, _>>()?
    } else if (6..=8).contains(&a.len()) && matches!(a[0].as_str(), "merge" | "joint") {
        a[3..]
            .iter()
            .map(|p| native::read_small(Path::new(p)))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        return Err("reference REF BAM INTERVAL NEW.g.vcf | merge|joint REF NEW.vcf SAMPLE.g.vcf ... (3-5, any order) | bam REF NEW.vcf INTERVAL [--contributors 1|2] BAM ... (3-5, contributors first; default 2)".into());
    };
    let fasta = native::read_small(Path::new(&a[1]))?;
    let borrowed: Vec<_> = sources.iter().map(String::as_str).collect();
    let merged = native::merge_rust_cohort(&fasta, &borrowed)?;
    let output = if a[0] == "merge" {
        merged
    } else {
        if sources.len() == 3 {
            joint::native_three_joint(&merged)?
        } else {
            joint::native_cohort_joint(&merged, sources.len())?
        }
    };
    joint::publish(Path::new(&a[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("rust_joint_dev: {e}");
        std::process::exit(2);
    }
}
