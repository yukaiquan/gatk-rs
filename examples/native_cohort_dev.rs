//! Explicit bounded four/five-sample SNP workflow; no changes to earlier profiles.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
#[allow(dead_code)]
#[path = "native_combine_gvcfs_dev.rs"]
mod native;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if !(7..=8).contains(&args.len()) || (args[0] != "merge" && args[0] != "joint") {
        return Err("usage: native_cohort_dev merge|joint REF.fa NEW.vcf SAMPLE1.g.vcf SAMPLE2.g.vcf SAMPLE3.g.vcf SAMPLE4.g.vcf [SAMPLE5.g.vcf]".into());
    }
    let reference = native::read_small(Path::new(&args[1]))?;
    let sources = args[3..]
        .iter()
        .map(|p| native::read_small(Path::new(p)))
        .collect::<Result<Vec<_>, _>>()?;
    let borrowed: Vec<_> = sources.iter().map(String::as_str).collect();
    let merged = native::merge_cohort(&reference, &borrowed)?;
    let output = if args[0] == "merge" {
        merged
    } else {
        joint::native_cohort_joint(&merged, sources.len())?
    };
    joint::publish(Path::new(&args[2]), &output)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("native_cohort_dev: {e}");
        std::process::exit(2);
    }
}
