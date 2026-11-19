//! TSV mode/reference/candidate; mode is softclip, indel or caller.
use gatk_rust::haplotype_alignment::{Overhang, align, align_haplotype};
use std::io::{self, Read};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args_os().len() != 1 {
        return Err("stdin only".into());
    }
    let mut text = String::new();
    io::stdin()
        .take(8 * 1024 * 1024 + 1)
        .read_to_string(&mut text)?;
    if text.len() > 8 * 1024 * 1024 {
        return Err("input budget".into());
    }
    let mut output = String::new();
    let mut cells = 0usize;
    for (i, line) in text.lines().enumerate() {
        if i >= 10000 {
            return Err("pair budget".into());
        }
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 3 {
            return Err("mode/reference/candidate required".into());
        }
        cells = cells.saturating_add((f[1].len() + 20).saturating_mul(f[2].len() + 20));
        if cells > 20_000_000 {
            return Err("batch cell budget".into());
        }
        let a = match f[0] {
            "caller" => align_haplotype(f[1].as_bytes(), f[2].as_bytes()),
            "softclip" => align(f[1].as_bytes(), f[2].as_bytes(), Overhang::Softclip),
            "indel" => align(f[1].as_bytes(), f[2].as_bytes(), Overhang::Indel),
            _ => return Err("unsupported alignment mode".into()),
        }?;
        output.push_str(&format!("{}\t{}\n", a.offset, a.cigar_string()));
    }
    print!("{output}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
