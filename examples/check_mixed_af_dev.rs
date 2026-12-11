use gatk_rust::{
    combined_block_input::{self, Kind},
    mixed_af::{self, Input},
    reference_session::Session,
};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() < 2 {
        return Err("REF MERGED...".into());
    }
    let mut session = Session::open(Path::new(&a[0]))?;
    let mut report = String::new();
    for path in &a[1..] {
        let text = std::fs::read_to_string(path)?;
        let parsed = session.request(|v| {
            let w = v.record_window("artificialHigh", 1145, 1190)?;
            combined_block_input::parse(&text, &w, 1145, 1190).map_err(Into::into)
        })?;
        for r in parsed.records.iter().filter(|r| r.kind == Kind::Variant) {
            let priors: Vec<_> = std::iter::once(10.0)
                .chain(r.alternates.iter().map(|x| {
                    if x.len() == r.reference.len() {
                        0.01
                    } else {
                        0.00125
                    }
                }))
                .collect();
            let star = r.alternates.iter().position(|a| a == "*").map(|i| i + 1);
            for mode in ["all", "omit-dp0", "trim-nonref"] {
                let map: Vec<_> = std::iter::once(0)
                    .chain(
                        r.alternates
                            .iter()
                            .enumerate()
                            .filter(|(_, a)| mode != "trim-nonref" || a.as_str() != "<NON_REF>")
                            .map(|(i, _)| i + 1),
                    )
                    .collect();
                let projected = r
                    .samples
                    .iter()
                    .map(|s| {
                        gatk_rust::poly_number_g::project(
                            s.format.ploidy,
                            s.format.pl.as_deref(),
                            r.alternates.len() + 1,
                            &map,
                        )
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let input: Vec<_> = r
                    .samples
                    .iter()
                    .zip(&projected)
                    .map(|(s, pl)| Input {
                        ploidy: s.format.ploidy,
                        pl: if mode == "omit-dp0" && s.dp == 0 {
                            None
                        } else {
                            pl.as_deref()
                        },
                    })
                    .collect();
                let selected: Vec<_> = map.iter().map(|&i| priors[i]).collect();
                let mapped_star = star.and_then(|i| map.iter().position(|&x| x == i));
                let result = mixed_af::calculate(&input, &selected, mapped_star)?;
                report.push_str(&format!(
                    "{}\t{}\t{}\t{:.12}\t{:?}\t{}\n",
                    Path::new(path).file_name().ok_or("name")?.to_string_lossy(),
                    r.pos,
                    mode,
                    result.qual,
                    result.mle,
                    result.iterations
                ));
            }
        }
    }
    print!("{report}");
    Ok(())
}
