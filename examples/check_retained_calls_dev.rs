use gatk_rust::{
    combined_block_input::{self, Kind},
    reference_session::Session,
    retained_mixed_calls,
};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() < 5 {
        return Err("REF CONTIG START END MERGED... (no final file input)".into());
    }
    let (start, end) = (a[2].parse()?, a[3].parse()?);
    let mut session = Session::open(Path::new(&a[0]))?;
    let mut report = String::new();
    for path in &a[4..] {
        let text = std::fs::read_to_string(path)?;
        let rows = session.request(|v| {
            let w = v.record_window(&a[1], start, end)?;
            combined_block_input::parse(&text, &w, start, end).map_err(Into::into)
        })?;
        for r in rows.records.iter().filter(|r| r.kind == Kind::Variant) {
            // CONDITIONAL retention: retain every actual ALT except NON_REF. No AF decision.
            let keep: Vec<_> = std::iter::once(0)
                .chain(
                    r.alternates
                        .iter()
                        .enumerate()
                        .filter(|(_, a)| a.as_str() != "<NON_REF>")
                        .map(|(i, _)| i + 1),
                )
                .collect();
            let called = retained_mixed_calls::calculate(r, &keep)?;
            let numbers = |v: &[u32]| v.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
            for (name, c) in rows.names.iter().zip(called.samples) {
                report.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    Path::new(path)
                        .file_name()
                        .ok_or("filename")?
                        .to_string_lossy(),
                    r.pos,
                    name,
                    c.gt.iter()
                        .map(|a| a.map(|i| i.to_string()).unwrap_or(".".into()))
                        .collect::<Vec<_>>()
                        .join("/"),
                    c.gq.map(|v| v.to_string()).unwrap_or(".".into()),
                    c.pl.as_deref().map(numbers).unwrap_or(".".into()),
                    numbers(&called.ac),
                    called.an
                ));
            }
        }
    }
    print!("{report}");
    Ok(())
}
