use gatk_rust::absolute_six_deletion_replay::{self, InsertionProduct};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    let bundle = if a.first().is_some_and(|s| s == "--output-csi-bundle") {
        if a.len() < 2 {
            return Err("absolute native gatkrs indexer path required".into());
        }
        a.remove(0);
        Some(std::path::PathBuf::from(a.remove(0)))
    } else {
        None
    };
    if a.len() != 12 {
        return Err(
            "[--output-csi-bundle /absolute/gatkrs] REF CONTIG START END (insertion|reference BAM GVCF)x2 MERGED NEW_OUTPUT".into(),
        );
    }
    let target = std::path::Path::new(&a[11]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let products = a[4..10]
        .chunks(3)
        .map(|p| {
            Ok(InsertionProduct {
                insertion: match p[0].as_str() {
                    "insertion" => true,
                    "reference" => false,
                    _ => return Err("unknown product type"),
                },
                bam: p[1].clone().into(),
                gvcf: p[2].clone().into(),
            })
        })
        .collect::<Result<Vec<_>, &str>>()?;
    let before = gatk_rust::reference_session::thread_audit_runs();
    let text = absolute_six_deletion_replay::genotype_insertion(
        std::path::Path::new(&a[0]),
        &a[1],
        a[2].parse()?,
        a[3].parse()?,
        &products,
        std::path::Path::new(&a[10]),
    )?;
    let audits = gatk_rust::reference_session::thread_audit_runs() - before;
    if audits != 1 {
        return Err("one reference audit required".into());
    }
    eprintln!("full reference audits: {audits}");
    if let Some(indexer) = bundle {
        gatk_rust::development_csi_bundle::publish(target, &text, &indexer)?;
    } else {
        gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    }
    Ok(())
}
