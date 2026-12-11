use gatk_rust::rust_caller_replay::{self, Product};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 12 || a[0] != "--rust-distinct-replay-v1" {
        return Err(
            "--rust-distinct-replay-v1 REF CONTIG START END (PLOIDY BAM GVCF)x2 NEW_OUTPUT".into(),
        );
    }
    let target = Path::new(&a[11]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let products = a[5..11]
        .as_chunks::<3>()
        .0
        .iter()
        .map(|p| {
            Ok(Product {
                ploidy: p[0].parse()?,
                bam: p[1].clone().into(),
                gvcf: p[2].clone().into(),
            })
        })
        .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
    let text = rust_caller_replay::merge_distinct(
        Path::new(&a[1]),
        &a[2],
        a[3].parse()?,
        a[4].parse()?,
        &products,
    )?;
    gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    Ok(())
}
