//! Metadata-only integration gate; never emits a variant file or calls genotypes.
use gatk_rust::reference_session::{Session, thread_audit_runs};
use std::{
    io::{BufRead, BufReader},
    path::Path,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() < 5 {
        return Err("usage: REF CONTIG START END PLAIN_VCF...".into());
    }
    let start = args[2].parse()?;
    let end = args[3].parse()?;
    let before = thread_audit_runs();
    let mut session = Session::open(Path::new(&args[0]))?;
    let mut total = 0;
    for path in &args[4..] {
        session.request(|view| {
            let window = view.record_window(&args[1], start, end)?;
            let mut count = 0;
            for line in BufReader::new(std::fs::File::open(path)?).lines() {
                let line = line?;
                if line.starts_with('#') {
                    continue;
                }
                let fields: Vec<_> = line.split('\t').collect();
                if fields.len() < 8 {
                    return Err("fewer than eight columns".into());
                }
                let pos = fields[1].parse()?;
                let mut record_end = None;
                for info in fields[7].split(';') {
                    if info == "END" {
                        return Err("END lacks value".into());
                    }
                    if let Some(value) = info.strip_prefix("END=") {
                        if record_end.is_some() {
                            return Err("duplicate END".into());
                        }
                        record_end = Some(value.parse()?);
                    }
                }
                window.validate(fields[0], pos, fields[3].as_bytes(), record_end)?;
                // The same actual REF cannot authorize a record extending outside the scope.
                assert!(
                    window
                        .validate(
                            fields[0],
                            pos,
                            fields[3].as_bytes(),
                            Some(end.checked_add(1).ok_or("END overflow")?)
                        )
                        .is_err()
                );
                count += 1;
            }
            if count == 0 {
                return Err("integration evidence requires data records".into());
            }
            total += count;
            Ok(())
        })?;
    }
    assert_eq!(thread_audit_runs() - before, 1);
    println!(
        "{} files, {total} REF/END checks and {total} crossing-END rejections; one full reference audit ({} bytes). Metadata gate only, not genotype acceptance.",
        args.len() - 4,
        session.audited_bytes()
    );
    Ok(())
}
