//! Strict synthetic two-sample, one-or-two-separated-SNP native gVCF -> Rust merge -> ordinary VCF.
//! Bounded validated annotations; this is not general GenotypeGVCFs.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, o] = args.as_slice() else {
        return Err("usage: native_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf".into());
    };
    let merged = native::merge(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    let output = joint::native_joint(&merged)?;
    joint::publish(Path::new(o), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_joint_dev: {e}");
        std::process::exit(2);
    }
}
