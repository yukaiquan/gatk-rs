use gatk_rust::{
    absolute_pair_replay::{self, Product},
    reference_session::thread_audit_runs,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 11 {
        return Err("REF CONTIG START END (snp|reference BAM GVCF)x2 NEW".into());
    }
    let target = std::path::Path::new(&a[10]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let mut products = Vec::new();
    for i in [4, 7] {
        products.push(Product {
            reference: match a[i].as_str() {
                "snp" => false,
                "reference" => true,
                _ => return Err("role".into()),
            },
            bam: a[i + 1].clone().into(),
            gvcf: a[i + 2].clone().into(),
        });
    }
    let before = thread_audit_runs();
    let text = absolute_pair_replay::merge_hexaploid_reference(
        std::path::Path::new(&a[0]),
        &a[1],
        a[2].parse()?,
        a[3].parse()?,
        &products,
    )?;
    if thread_audit_runs() - before != 1 {
        return Err("one full reference audit required".into());
    }
    eprintln!("full reference audits: 1");
    gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    Ok(())
}
