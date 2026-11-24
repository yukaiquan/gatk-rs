//! One isolated left-anchored single-base insertion; no spanning deletion or main CLI admission.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [mode, r, a, b, o] = args.as_slice() else {
        return Err(
            "usage: native_insertion_dev merge|joint REF.fa A.g.vcf B.g.vcf NEW.vcf".into(),
        );
    };
    if mode != "merge" && mode != "joint" {
        return Err("unknown mode".into());
    }
    let merged = native::merge_insertion(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    let output = if mode == "merge" {
        merged
    } else {
        joint::native_insertion_joint(&merged)?
    };
    joint::publish(Path::new(o), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_insertion_dev: {e}");
        std::process::exit(2);
    }
}
