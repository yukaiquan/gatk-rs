//! Offline artificial-input merge; use the hash-locked audit driver.
use gatk_rust::{offline_mixed_merge, output_pair, reference_session::Session};
use std::path::Path;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 8 {
        return Err("REF CONTIG START END SAMPLE1 SAMPLE2 SAMPLE3 NEW_OUTPUT".into());
    }
    let target = Path::new(&a[7]);
    if target.symlink_metadata().is_ok() {
        return Err("output exists".into());
    }
    let start = a[2].parse()?;
    let end = a[3].parse()?;
    let mut texts = Vec::new();
    for p in &a[4..7] {
        if std::fs::metadata(p)?.len() > 1 << 20 {
            return Err("input byte budget".into());
        }
        texts.push(std::fs::read_to_string(p)?);
    }
    let mut session = Session::open(Path::new(&a[0]))?;
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs
            .iter()
            .position(|(n, _)| *n == a[1])
            .ok_or("missing contig")?;
        let length = cs[i].1;
        let w = v.record_window(&a[1], start, end)?;
        let bases = v.fetch_acgt_window(i, start, end)?;
        offline_mixed_merge::merge(&texts, &w, &a[1], length, (start, end), &bases)
            .map_err(Into::into)
    })?;
    session.check_unchanged()?;
    output_pair::write_new_file(target, result.as_bytes())?;
    Ok(())
}
