//! Component inspection only; no paired gVCF or variant calling entry.
fn run() -> Result<String, Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 6 || !matches!(a[5].as_str(), "site" | "reference") {
        return Err("BAM FASTA START END SITE site|reference".into());
    }
    gatk_rust::paired_evidence::inspect(
        std::path::Path::new(&a[0]),
        std::path::Path::new(&a[1]),
        a[2].parse()?,
        a[3].parse()?,
        a[4].parse()?,
        a[5] == "reference",
    )
}
fn main() {
    match run() {
        Ok(out) => print!("{out}"),
        Err(e) => {
            eprintln!("paired_evidence_dev: {e}");
            std::process::exit(2)
        }
    }
}
