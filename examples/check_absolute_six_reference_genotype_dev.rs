use gatk_rust::{
    absolute_pair_genotype, absolute_pair_replay::Product, reference_session::thread_audit_runs,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    let csi = if a.first().is_some_and(|s| s == "--csi") {
        a.remove(0);
        true
    } else {
        false
    };
    if a.len() != 12 {
        return Err(
            "[--csi] REF CONTIG START END MERGED (snp|reference BAM GVCF)x2 NEW.vcf".into(),
        );
    }
    let target = std::path::Path::new(&a[11]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let products = a[5..11]
        .chunks(3)
        .map(|p| {
            Ok(Product {
                reference: match p[0].as_str() {
                    "snp" => false,
                    "reference" => true,
                    _ => return Err("role"),
                },
                bam: p[1].clone().into(),
                gvcf: p[2].clone().into(),
            })
        })
        .collect::<Result<Vec<_>, &str>>()?;
    let before = thread_audit_runs();
    let text = absolute_pair_genotype::genotype_hexaploid_reference(
        std::path::Path::new(&a[0]),
        &a[1],
        (a[2].parse()?, a[3].parse()?),
        std::path::Path::new(&a[4]),
        csi,
        &products,
    )?;
    if thread_audit_runs() - before != 1 {
        return Err("one full reference audit required".into());
    }
    eprintln!("full reference audits: 1");
    gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    Ok(())
}
