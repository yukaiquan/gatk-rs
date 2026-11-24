//! Strict merge-only slice: one single-base deletion covers the other sample SNP.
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
        return Err("usage: native_overlap_merge_dev REF.fa A.g.vcf B.g.vcf NEW.vcf (merge only; no Rust joint caller)".into());
    };
    let output = native::merge_overlap(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    joint::publish(Path::new(o), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_overlap_merge_dev: {e}");
        std::process::exit(2);
    }
}
