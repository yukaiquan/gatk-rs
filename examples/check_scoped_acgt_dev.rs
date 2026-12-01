use gatk_rust::reference_session::{Session, thread_audit_runs};
use std::{
    io::{Read, Seek, SeekFrom},
    path::Path,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let p = std::env::args().nth(1).ok_or("reference path")?;
    let audit = thread_audit_runs();
    let mut session = Session::open(Path::new(&p))?;
    let mut raw = std::fs::File::open(&p)?;
    let mut comparisons = 0;
    session.request(|r| {
        assert_eq!(r.contigs(), vec![("artificialHigh", 536_872_000)]);
        assert!(!r.all_acgt());
        for start in [
            536_871_120_u64,
            536_871_159,
            536_871_168,
            536_871_169,
            536_871_199,
            536_871_240,
        ] {
            for n in [1, 2, 12, 80] {
                let expected = (start..start + n)
                    .map(|pos| {
                        let i = pos - 1;
                        raw.seek(SeekFrom::Start(16 + i / 80 * 81 + i % 80))
                            .unwrap();
                        let mut b = [0];
                        raw.read_exact(&mut b).unwrap();
                        b[0]
                    })
                    .collect::<Vec<_>>();
                assert_eq!(r.fetch_acgt_window(0, start, start + n - 1)?, expected);
                comparisons += 1;
            }
        }
        for (s, e) in [
            (536_870_688, 536_870_689),
            (536_871_648, 536_871_649),
            (536_871_000, 536_872_001),
        ] {
            assert!(r.fetch_acgt_window(0, s, e).is_err());
        }
        Ok(())
    })?;
    assert_eq!(thread_audit_runs() - audit, 1);
    println!(
        "{comparisons} raw-FASTA comparisons, three negative boundaries, {} bytes audited once",
        session.audited_bytes()
    );
    Ok(())
}
