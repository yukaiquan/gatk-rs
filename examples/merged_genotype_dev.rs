#[allow(dead_code)]
#[path = "../native-gvcf-oracle/block.rs"]
mod block;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/allele_remap.rs"]
mod overlap_remap;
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
            "merged_genotype_dev original|rust REF.fa MERGED.g.vcf NEW.vcf\nSNP modes unchanged. dual-insertion-original|dual-insertion-rust is a separate internal two-contributor contract. insertion-original|insertion-rust explicitly reads one isolated single-base insertion with one contributor. deletion-original|deletion-rust reads one deletion and its strictly validated interior star. Development only, not general GenotypeGVCFs."
        );
        return Ok(());
    }
    let [mode, reference, merged, output] = args.as_slice() else {
        return Err("original|rust REF.fa MERGED.g.vcf NEW.vcf required".into());
    };
    let dual_insertion = matches!(
        mode.as_str(),
        "dual-insertion-original" | "dual-insertion-rust"
    );
    let deletion = matches!(mode.as_str(), "deletion-original" | "deletion-rust");
    let insertion = matches!(mode.as_str(), "insertion-original" | "insertion-rust");
    let mode = match mode.as_str() {
        "original" | "insertion-original" | "deletion-original" | "dual-insertion-original" => {
            input::Producer::Original
        }
        "rust" | "insertion-rust" | "deletion-rust" | "dual-insertion-rust" => {
            input::Producer::Rust
        }
        _ => {
            return Err("explicit SNP, insertion or deletion original/rust mode required".into());
        }
    };
    let reference = io::read_small(Path::new(reference))?;
    let merged = io::read_small(Path::new(merged))?;
    let validated = if dual_insertion {
        input::validate_dual_insertion(&reference, &merged, mode)?
    } else if deletion {
        input::validate_deletion(&reference, &merged, mode)?
    } else if insertion {
        input::validate_insertion(&reference, &merged, mode)?
    } else {
        input::validate(&reference, &merged, mode)?
    };
    let result = if deletion {
        joint::native_deletion_joint(&merged)?
    } else if insertion || dual_insertion {
        joint::native_insertion_joint(&merged)?
    } else if validated.zero_depth {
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
