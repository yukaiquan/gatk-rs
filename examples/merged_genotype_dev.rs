#[allow(dead_code)]
#[path = "../native-gvcf-oracle/block.rs"]
mod block;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/schema.rs"]
mod schema;
// Independent bounded merged-gVCF reader; never recreates per-sample inputs.
#[path = "../native-gvcf-oracle/merged_input.rs"]
mod input;
#[allow(dead_code)]
#[path = "combine_gvcfs_dev.rs"]
mod io;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod joint;
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args == ["--help"] {
        println!(
            "merged_genotype_dev original|rust REF.fa MERGED.g.vcf NEW.vcf\nBounded two-sample single-SNP development entry, not general GenotypeGVCFs."
        );
        return Ok(());
    }
    let [mode, reference, merged, output] = args.as_slice() else {
        return Err("original|rust REF.fa MERGED.g.vcf NEW.vcf required".into());
    };
    let mode = match mode.as_str() {
        "original" => input::Producer::Original,
        "rust" => input::Producer::Rust,
        _ => return Err("explicit original or rust header mode required".into()),
    };
    let reference = io::read_small(Path::new(reference))?;
    let merged = io::read_small(Path::new(merged))?;
    let validated = input::validate(&reference, &merged, mode)?;
    let result = if validated.zero_depth {
        joint::native_zero_depth_snp(&merged)?
    } else {
        joint::native_joint(&merged)?
    };
    joint::publish(Path::new(output), &result)
}
fn main() {
    if let Err(e) = run() {
        eprintln!("merged_genotype_dev: {e}");
        std::process::exit(2);
    }
}
