//! Strict reference-only BAM development entry, not HaplotypeCaller.
use gatk_rust::reference_confidence_bam::{OutputMode, call};
use std::path::Path;
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 7 {
        return Err(
            "bp|blocks INPUT.bam REF.fa CONTIG START END NEW.vcf (reference-only full scan)".into(),
        );
    }
    let mode = match a[0].as_str() {
        "bp" => OutputMode::BasePairs,
        "blocks" => OutputMode::Blocks,
        _ => return Err("unsupported mode".into()),
    };
    let dest = Path::new(&a[6]);
    if !a[6].ends_with(".vcf")
        || (matches!(mode, OutputMode::BasePairs) && a[6].ends_with(".g.vcf"))
    {
        return Err("ordinary .vcf required; .g.vcf only for reference blocks".into());
    }
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        if std::fs::symlink_metadata(format!("{}{suffix}", a[6])).is_ok() {
            return Err("output or sidecar exists".into());
        }
    }
    let output = call(
        Path::new(&a[1]),
        Path::new(&a[2]),
        &a[3],
        a[4].parse()?,
        a[5].parse()?,
        mode,
    )?;
    gatk_rust::output_pair::write_new_file(dest, output.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
