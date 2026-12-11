//! Reference-confidence differential only.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 4 {
        return Err("BAM FASTA START END".into());
    }
    print!(
        "{}",
        gatk_rust::paired_evidence::overlap_reference_diagnostic(
            std::path::Path::new(&a[0]),
            std::path::Path::new(&a[1]),
            a[2].parse()?,
            a[3].parse()?
        )?
    );
    Ok(())
}
