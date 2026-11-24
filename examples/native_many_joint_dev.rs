//! Bounded mixed-SNP native pipeline, sharing QD state across supported native site shapes.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[path = "../native-gvcf-oracle/many_joint.rs"]
mod many;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [mode, r, a, b, o] = args.as_slice() else {
        return Err(
            "usage: native_many_joint_dev merge|joint REF.fa A.g.vcf B.g.vcf NEW.vcf".into(),
        );
    };
    if mode != "merge" && mode != "joint" {
        return Err("unknown mode".into());
    }
    let merged = native::merge_many(
        &native::read_small(Path::new(r))?,
        &native::read_small(Path::new(a))?,
        &native::read_small(Path::new(b))?,
    )?;
    let output = if mode == "merge" {
        merged
    } else {
        many::joint(&merged)?
    };
    joint::publish(Path::new(o), &output)
}

fn main() {
    if let Err(e) = run() {
        eprintln!("native_many_joint_dev: {e}");
        std::process::exit(2);
    }
}
