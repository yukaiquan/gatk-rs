//! Diagnostic quality vectors only; no caller producer output.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("BAM START END".into());
    }
    let p = gatk_rust::paired_evidence::PairedEvidence::load_overlap_diagnostic(
        std::path::Path::new(&a[0]),
        a[1].parse()?,
        a[2].parse()?,
    )?;
    for r in p.reads() {
        println!(
            "{}\t{}\t{}\t{}",
            String::from_utf8_lossy(&r.identity.qname),
            r.flags,
            r.start,
            r.qualities
                .iter()
                .map(u8::to_string)
                .collect::<Vec<_>>()
                .join(",")
        );
    }
    Ok(())
}
