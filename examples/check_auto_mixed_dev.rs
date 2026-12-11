use gatk_rust::{auto_mixed_calls, combined_block_input, reference_session::Session};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() < 2 {
        return Err("REF MERGED...".into());
    }
    let mut session = Session::open(Path::new(&a[0]))?;
    let mut report = String::new();
    for p in &a[1..] {
        let text = std::fs::read_to_string(p)?;
        let parsed = session.request(|v| {
            let w = v.record_window("artificialHigh", 1145, 1190)?;
            combined_block_input::parse(&text, &w, 1145, 1190).map_err(Into::into)
        })?;
        for d in auto_mixed_calls::calculate(&parsed)? {
            let Some(calls) = d.calls else {
                report.push_str(&format!("SKIP\t{}\n", d.pos));
                continue;
            };
            let nums = |v: &[u32]| v.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
            for (name, c) in parsed.names.iter().zip(calls.samples) {
                report.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{:?}\n",
                    Path::new(p).file_name().ok_or("name")?.to_string_lossy(),
                    d.pos,
                    name,
                    c.gt.iter()
                        .map(|i| i.map(|x| x.to_string()).unwrap_or(".".into()))
                        .collect::<Vec<_>>()
                        .join("/"),
                    c.gq.map(|x| x.to_string()).unwrap_or(".".into()),
                    c.pl.as_deref().map(nums).unwrap_or(".".into()),
                    nums(&calls.ac),
                    calls.an,
                    d.af.qual,
                    nums(&d.mle),
                    d.keep
                ));
            }
        }
    }
    print!("{report}");
    Ok(())
}
