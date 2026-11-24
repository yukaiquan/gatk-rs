//! Bounded native different-ALT gVCFs -> Rust merge -> bounded retained-ALT final VCF.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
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
        return Err("usage: native_distinct_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf".into());
    };
    let merged = native::merge_distinct(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    let output = distinct::joint(&merged)?;
    joint::publish(Path::new(o), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_distinct_joint_dev: {e}");
        std::process::exit(2);
    }
}
