//! Explicit bounded three-to-five-sample single-retained-ALT cohort joint workflow; no changes to earlier profiles.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if !(6..=8).contains(&args.len()) || args[0] != "joint" {
        return Err("usage: native_cohort_trim_joint_dev joint REF.fa NEW.vcf SAMPLE1.g.vcf SAMPLE2.g.vcf SAMPLE3.g.vcf [SAMPLE4.g.vcf] [SAMPLE5.g.vcf]".into());
    }
    let reference = native::read_small(Path::new(&args[1]))?;
    let sources = args[3..]
        .iter()
        .map(|p| native::read_small(Path::new(p)))
        .collect::<Result<Vec<_>, _>>()?;
    let borrowed: Vec<_> = sources.iter().map(String::as_str).collect();
    let merged = native::merge_cohort_distinct(&reference, &borrowed)?;
    let output = cohort::joint_trim(&merged)?;
    joint::publish(Path::new(&args[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_cohort_trim_joint_dev: {e}");
        std::process::exit(2);
    }
}

#[allow(dead_code)]
#[path = "../native-gvcf-oracle/cohort_distinct_joint.rs"]
mod cohort;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/distinct_joint.rs"]
mod distinct;
