use gatk_rust::deletion_pair_replay::{self, Product};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 11 {
        return Err("REF CONTIG START END (deletion|reference BAM GVCF)x2 NEW_OUTPUT".into());
    }
    let target = std::path::Path::new(&a[10]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let products = a[4..10]
        .chunks(3)
        .map(|p| {
            Ok(Product {
                deletion: match p[0].as_str() {
                    "deletion" => true,
                    "reference" => false,
                    _ => return Err("unknown product type"),
                },
                bam: p[1].clone().into(),
                gvcf: p[2].clone().into(),
            })
        })
        .collect::<Result<Vec<_>, &str>>()?;
    let text = deletion_pair_replay::merge(
        std::path::Path::new(&a[0]),
        &a[1],
        a[2].parse()?,
        a[3].parse()?,
        &products,
    )?;
    gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    Ok(())
}
