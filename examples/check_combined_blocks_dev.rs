use gatk_rust::{
    combined_block_input,
    reference_session::{Session, thread_audit_runs},
};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() < 5 {
        return Err("REF CONTIG START END COMBINED...".into());
    }
    let start = a[2].parse()?;
    let end = a[3].parse()?;
    let before = thread_audit_runs();
    let mut session = Session::open(Path::new(&a[0]))?;
    // Collect all reports before printing: a later file failure cannot look like full success.
    let mut output = String::new();
    for path in &a[4..] {
        let text = std::fs::read_to_string(path)?;
        let parsed = session.request(|v| {
            let window = v.record_window(&a[1], start, end)?;
            combined_block_input::parse(&text, &window, start, end).map_err(Into::into)
        })?;
        for record in parsed.records {
            for (name, s) in parsed.names.iter().zip(record.samples) {
                let vector = |v: Option<&Vec<u32>>| {
                    v.map(|v| v.iter().map(u32::to_string).collect::<Vec<_>>().join(","))
                        .unwrap_or(".".into())
                };
                output.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{:?}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    Path::new(path)
                        .file_name()
                        .ok_or("filename")?
                        .to_string_lossy(),
                    record.pos,
                    record.end,
                    name,
                    record.kind,
                    s.evidence,
                    s.format.ploidy,
                    s.dp,
                    s.min_dp.map(|n| n.to_string()).unwrap_or(".".into()),
                    s.gq,
                    vector(s.format.ad.as_ref()),
                    vector(s.format.pl.as_ref())
                ));
            }
        }
    }
    assert_eq!(thread_audit_runs() - before, 1);
    print!("{output}");
    eprintln!(
        "{} files: one reference audit; parsed blocks only, no AF or final calls",
        a.len() - 4
    );
    Ok(())
}
