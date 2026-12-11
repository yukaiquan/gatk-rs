use gatk_rust::absolute_empty_trio::{self, Input, Role};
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
    let csi = if a.first().is_some_and(|s| s == "--csi") {
        a.remove(0);
        true
    } else {
        false
    };
    if a.len() != 15 {
        return Err("[--output-csi-bundle /absolute/gatkrs] [--csi] REF CONTIG START END MERGED (snps|covered|dosage BAM GVCF)x3 NEW".into());
    }
    let target = std::path::Path::new(&a[14]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let inputs = a[5..14]
        .chunks(3)
        .map(|p| {
            Ok(Input {
                role: match p[0].as_str() {
                    "snps" => Role::TwoSnps,
                    "covered" => Role::Covered,
                    "dosage" => Role::Dosage,
                    _ => return Err("role"),
                },
                bam: p[1].clone().into(),
                gvcf: p[2].clone().into(),
            })
        })
        .collect::<Result<Vec<_>, &str>>()?;
    let before = gatk_rust::reference_session::thread_audit_runs();
    if !csi {
        return Err("dosage final requires native CSI inputs".into());
    }
    let genotype = absolute_empty_trio::genotype_dosage_csi;
    let text = genotype(
        std::path::Path::new(&a[0]),
        &a[1],
        (a[2].parse()?, a[3].parse()?),
        &inputs,
        std::path::Path::new(&a[4]),
    )?;
    if gatk_rust::reference_session::thread_audit_runs() - before != 1 {
        return Err("one full reference audit required".into());
    }
    eprintln!("full reference audits: 1");
    if let Some(indexer) = bundle {
        gatk_rust::development_csi_bundle::publish(target, &text, &indexer)?;
    } else {
        gatk_rust::output_pair::write_new_file(target, text.as_bytes())?;
    }
    Ok(())
}
