//! Synthetic-only one-SNP joint workflow; Java is never a runtime dependency.
#[allow(dead_code)]
#[path = "combine_gvcfs_dev.rs"]
mod combine;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/joint_workflow.rs"]
mod workflow;
use std::path::Path;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn run() -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, o] = args.as_slice() else {
        return Err("usage: bounded_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf".into());
    };
    let dest = Path::new(o);
    let merged = combine::merge(
        &combine::read_small(Path::new(r))?,
        &combine::read_small(Path::new(a))?,
        &combine::read_small(Path::new(b))?,
    )?;
    let output = workflow::joint(&merged)?;
    workflow::publish(dest, &output)?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("bounded_joint_dev: {e}");
        std::process::exit(2);
    }
}
