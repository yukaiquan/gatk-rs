//! Strict joint slice: one single-base deletion covers the other sample SNP.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/overlap_joint.rs"]
mod overlap;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, o] = args.as_slice() else {
        return Err("usage: native_overlap_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf".into());
    };
    let output = native::merge_overlap(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    joint::publish(Path::new(o), &overlap::joint(&output)?)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_overlap_joint_dev: {e}");
        std::process::exit(2);
    }
}
