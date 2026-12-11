//! Same-process, same-open-FASTA reuse. Not a persistent cache or CLI expansion.
//! Metadata checks detect ordinary writes/replacements, not adversarial mutation.
use super::{Reference, dict_path, fai_path};
use std::{
    fs,
    path::{Path, PathBuf},
};
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
#[derive(Debug, PartialEq, Eq)]
struct Stamp {
    len: u64,
    modified: std::time::SystemTime,
    #[cfg(unix)]
    dev: u64,
    #[cfg(unix)]
    ino: u64,
    #[cfg(unix)]
    ctime: (i64, i64),
}
impl Stamp {
    fn from(meta: fs::Metadata) -> Result<Self> {
        if !meta.is_file() {
            return Err("reference session requires regular files".into());
        }
        #[cfg(unix)]
        use std::os::unix::fs::MetadataExt;
        Ok(Self {
            len: meta.len(),
            modified: meta.modified()?,
            #[cfg(unix)]
            dev: meta.dev(),
            #[cfg(unix)]
            ino: meta.ino(),
            #[cfg(unix)]
            ctime: (meta.ctime(), meta.ctime_nsec()),
        })
    }
}
/// Reference access inside one checked request. No mutable entry/file handle escapes.
pub struct View<'a> {
    reference: &'a mut Reference,
}
impl View<'_> {
    pub fn contigs(&self) -> Vec<(&str, u64)> {
        self.reference
            .entries
            .iter()
            .map(|e| (e.name.as_str(), e.length))
            .collect()
    }
    pub fn all_acgt(&self) -> bool {
        self.reference.all_acgt
    }
    pub fn fetch(&mut self, index: usize, start: u64, end: u64) -> Result<Vec<u8>> {
        self.reference
            .fetch(index, start, end)
            .map_err(|e| e.message.into())
    }
    /// Fetch an inclusive, one-based window at absolute contig coordinates.
    /// Ambiguous bases outside that window are permitted. The reference layout
    /// and dictionary are still audited when opening the session.
    pub fn fetch_acgt_window(&mut self, index: usize, start: u64, end: u64) -> Result<Vec<u8>> {
        const MAX_BASES: u64 = 4096;
        if start == 0 || end < start || end - start >= MAX_BASES {
            return Err("ACGT reference window must contain 1..=4096 bases".into());
        }
        let bases = self.fetch(index, start, end)?;
        if !bases.iter().all(|base| b"ACGT".contains(base)) {
            return Err("non-ACGT queried REF unsupported".into());
        }
        Ok(bases)
    }
}
/// A bounded copy of an audited window, for internal parser integration only.
/// It is not a persistent identity proof or a complete VCF validator. Obtain and
/// consume it inside `Session::request` so the post-request identity check runs.
pub struct RecordWindow {
    contig: String,
    start: u64,
    end: u64,
    bases: Vec<u8>,
}
impl View<'_> {
    pub fn record_window(&mut self, contig: &str, start: u64, end: u64) -> Result<RecordWindow> {
        let index = self
            .reference
            .entries
            .iter()
            .position(|e| e.name == contig)
            .ok_or("record window contig absent from audited dictionary")?;
        let bases = self.fetch_acgt_window(index, start, end)?;
        Ok(RecordWindow {
            contig: contig.to_owned(),
            start,
            end,
            bases,
        })
    }
}
impl RecordWindow {
    /// Validate absolute REF span and optional inclusive END, without clipping.
    /// ALT, FORMAT, provenance, coverage and ordering remain the caller's job.
    pub fn validate(
        &self,
        contig: &str,
        pos: u64,
        reference: &[u8],
        end: Option<u64>,
    ) -> Result<()> {
        if contig != self.contig {
            return Err("record contig differs from requested window".into());
        }
        if reference.is_empty() || !reference.iter().all(|b| b"ACGT".contains(b)) {
            return Err("record REF must be nonempty uppercase ACGT".into());
        }
        let len = u64::try_from(reference.len())?;
        let ref_end = pos.checked_add(len - 1).ok_or("record REF span overflow")?;
        let record_end = end.unwrap_or(ref_end);
        if pos < self.start || ref_end > self.end || record_end < ref_end || record_end > self.end {
            return Err("record REF/END crosses requested window or END precedes REF span".into());
        }
        let offset = usize::try_from(pos - self.start)?;
        if self.bases.get(offset..offset + reference.len()) != Some(reference) {
            return Err("record REF differs from audited reference window".into());
        }
        Ok(())
    }
}
#[cfg(test)]
mod record_window_tests {
    use super::*;
    #[test]
    fn absolute_spans_and_end_are_not_clipped() {
        let p = (1_u64 << 29) + 17;
        let w = RecordWindow {
            contig: "placeholder".into(),
            start: p,
            end: p + 3,
            bases: b"ACGT".to_vec(),
        };
        for (pos, r, end) in [
            (p, &b"AC"[..], None),
            (p, &b"A"[..], Some(p + 3)),
            (p + 3, &b"T"[..], None),
        ] {
            w.validate("placeholder", pos, r, end).unwrap();
        }
        for (pos, r, end) in [
            (p - 1, &b"A"[..], None),
            (p + 3, &b"TA"[..], None),
            (p, &b"A"[..], Some(p + 4)),
            (p, &b"AC"[..], Some(p)),
            (p, &b"T"[..], None),
            (p, &b""[..], None),
            (p, &b"N"[..], None),
            (u64::MAX, &b"AA"[..], None),
        ] {
            assert!(w.validate("placeholder", pos, r, end).is_err());
        }
        assert!(w.validate("other", p, b"A", None).is_err());
    }
}
/// Actual full-layout audit starts on this thread, including failed audits.
/// Diagnostic only: unrelated sessions on the same thread also contribute.
pub fn thread_audit_runs() -> u64 {
    super::AUDIT_RUNS.with(|count| count.get())
}
pub struct Session {
    reference: Reference,
    paths: [PathBuf; 3],
    stamps: Vec<Stamp>,
    poisoned: bool,
    completed: u64,
}
impl Session {
    /// Performs the existing full layout/dictionary/M5 audit exactly once.
    /// FAI/dictionary are parsed once, retained in memory; FASTA stays open.
    pub fn open(path: &Path) -> Result<Self> {
        // Anchor relative names once. Keep symlink components (no canonicalize):
        // replacements at the original pathname must still invalidate the session.
        let path = std::path::absolute(path)?;
        let paths = [
            path.clone(),
            fai_path(&path),
            dict_path(&path).map_err(|e| e.message)?,
        ];
        let stamps = paths
            .iter()
            .map(|p| Stamp::from(fs::metadata(p)?))
            .collect::<Result<Vec<_>>>()?;
        let reference = Reference::open(&path).map_err(|e| e.message)?;
        let mut session = Self {
            reference,
            paths,
            stamps,
            poisoned: false,
            completed: 0,
        };
        session.check_unchanged()?;
        Ok(session)
    }
    /// Bytes consumed by the one full audit, not random-access/request bytes.
    pub fn audited_bytes(&self) -> u64 {
        self.reference.audit_bytes
    }
    pub fn completed_requests(&self) -> u64 {
        self.completed
    }
    pub fn check_unchanged(&mut self) -> Result<()> {
        if self.poisoned {
            return Err("reference session invalidated; reopen and re-audit required".into());
        }
        let result = (|| -> Result<()> {
            for (path, old) in self.paths.iter().zip(&self.stamps) {
                if &Stamp::from(fs::metadata(path)?)? != old {
                    return Err("reference session source changed".into());
                }
            }
            if Stamp::from(self.reference.file.metadata()?)? != self.stamps[0] {
                return Err("reference session open file changed".into());
            }
            Ok(())
        })();
        if result.is_err() {
            self.poisoned = true;
        }
        result
    }
    /// Compute an unpublished result; closure must not publish files or leak data.
    /// Validate again before returning it. Ordinary request errors don't invalidate
    /// an unchanged reference; source-check failures permanently poison the session.
    pub fn request<T>(&mut self, f: impl FnOnce(&mut View<'_>) -> Result<T>) -> Result<T> {
        self.check_unchanged()?;
        let result = f(&mut View {
            reference: &mut self.reference,
        });
        self.check_unchanged()?;
        if result.is_ok() {
            self.completed = self
                .completed
                .checked_add(1)
                .ok_or("request counter overflow")?;
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    struct Fixture {
        dir: PathBuf,
        path: PathBuf,
    }
    impl Fixture {
        fn new() -> Self {
            Self::with_ambiguous_base(false)
        }
        fn with_ambiguous_base(ambiguous: bool) -> Self {
            let dir = std::env::temp_dir().join(format!(
                "gatkrs-session-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            fs::create_dir(&dir).unwrap();
            let path = dir.join("test.fa");
            let mut file = Vec::new();
            let mut fai = String::new();
            let mut dict = String::from("@HD\tVN:1.6\n");
            for (name, n, base) in [("first", 20000, b'A'), ("second", 18000, b'C')] {
                file.extend(format!(">{name}\n").bytes());
                let offset = file.len();
                let mut bases = vec![base; n];
                if ambiguous && name == "first" {
                    bases[60] = b'N';
                }
                for line in bases.chunks(60) {
                    file.extend(line);
                    file.extend(b"\r\n");
                }
                fai.push_str(&format!("{name}\t{n}\t{offset}\t60\t62\n"));
                dict.push_str(&format!(
                    "@SQ\tSN:{name}\tLN:{n}\tM5:{:x}\n",
                    md5::compute(&bases)
                ));
            }
            fs::write(&path, file).unwrap();
            fs::write(fai_path(&path), fai).unwrap();
            fs::write(dict_path(&path).unwrap(), dict).unwrap();
            Self { dir, path }
        }
    }
    impl Drop for Fixture {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.dir);
        }
    }
    #[test]
    fn relative_paths_survive_working_directory_changes() {
        const CHILD: &str = "GATKRS_REFERENCE_SESSION_CWD_TEST";
        if std::env::var_os(CHILD).is_none() {
            // Changing cwd is process-global: isolate it from parallel tests.
            let result = std::process::Command::new(std::env::current_exe().unwrap())
                .arg("reference::session::tests::relative_paths_survive_working_directory_changes")
                .arg("--exact")
                .arg("--nocapture")
                .env(CHILD, "1")
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}\n{}",
                String::from_utf8_lossy(&result.stdout),
                String::from_utf8_lossy(&result.stderr)
            );
            assert!(String::from_utf8_lossy(&result.stdout).contains("1 passed"));
            return;
        }
        let original_cwd = std::env::current_dir().unwrap();
        let f = Fixture::new();
        std::env::set_current_dir(&f.dir).unwrap();
        let before = super::super::AUDIT_RUNS.with(|x| x.get());
        let mut s = Session::open(Path::new("test.fa")).unwrap();
        std::env::set_current_dir(&original_cwd).unwrap();
        for index in [1, 0, 1] {
            let bytes = s.request(|v| v.fetch(index, 59, 63)).unwrap();
            assert_eq!(bytes, vec![if index == 0 { b'A' } else { b'C' }; 5]);
        }
        assert_eq!(s.completed_requests(), 3);
        assert_eq!(super::super::AUDIT_RUNS.with(|x| x.get()) - before, 1);
        assert_eq!(s.audited_bytes(), fs::metadata(&f.path).unwrap().len());
        // A failure at the anchored sidecar is still fatal; no result escapes.
        fs::remove_file(fai_path(&f.path)).unwrap();
        let mut entered = false;
        let result = s.request(|_| {
            entered = true;
            Ok(())
        });
        assert!(result.is_err());
        assert!(!entered);
        assert_eq!(s.completed_requests(), 3);
        assert!(s.poisoned);
        assert_eq!(super::super::AUDIT_RUNS.with(|x| x.get()) - before, 1);
    }
    #[test]
    fn multiple_contigs_and_order_reuse_one_actual_audit() {
        let f = Fixture::new();
        let before = super::super::AUDIT_RUNS.with(|x| x.get());
        let mut s = Session::open(&f.path).unwrap();
        for index in [1, 0, 1, 0] {
            let result = s
                .request(|r| {
                    assert_eq!(r.contigs(), vec![("first", 20000), ("second", 18000)]);
                    r.fetch(index, 59, 63)
                })
                .unwrap();
            assert_eq!(result, vec![if index == 0 { b'A' } else { b'C' }; 5]);
        }
        assert_eq!(s.completed_requests(), 4);
        assert_eq!(s.audited_bytes(), fs::metadata(&f.path).unwrap().len());
        assert_eq!(super::super::AUDIT_RUNS.with(|x| x.get()) - before, 1);
        assert!(s.request(|r| r.fetch(0, 0, 1)).is_err());
        assert!(s.request(|r| r.fetch(0, 20000, 20000)).is_ok());
        assert_eq!(super::super::AUDIT_RUNS.with(|x| x.get()) - before, 1);
    }
    #[test]
    fn scoped_acgt_checks_only_the_requested_absolute_window() {
        let f = Fixture::with_ambiguous_base(true);
        let mut s = Session::open(&f.path).unwrap();
        s.request(|view| {
            assert!(!view.all_acgt());
            assert_eq!(view.fetch_acgt_window(0, 59, 60)?, b"AA");
            assert_eq!(view.fetch_acgt_window(0, 62, 63)?, b"AA");
            assert_eq!(view.fetch_acgt_window(1, 59, 63)?, b"CCCCC");
            assert_eq!(view.fetch_acgt_window(1, 13905, 18000)?.len(), 4096);
            for (index, start, end) in [
                (0, 60, 62),
                (0, 0, 1),
                (0, 90, 89),
                (1, 13904, 18000),
                (1, 18000, 18001),
                (2, 1, 1),
                (0, u64::MAX, u64::MAX),
            ] {
                assert!(view.fetch_acgt_window(index, start, end).is_err());
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(s.completed_requests(), 1);
    }
    #[test]
    fn modifications_replacements_and_missing_sidecars_invalidate() {
        for mode in 0..5 {
            let f = Fixture::new();
            let mut s = Session::open(&f.path).unwrap();
            match mode {
                0 => fs::OpenOptions::new()
                    .write(true)
                    .open(&f.path)
                    .unwrap()
                    .set_len(10)
                    .unwrap(),
                1 => {
                    let p = f.dir.join("replacement");
                    fs::copy(&f.path, &p).unwrap();
                    fs::rename(p, &f.path).unwrap();
                }
                2 => fs::remove_file(fai_path(&f.path)).unwrap(),
                3 => {
                    let p = dict_path(&f.path).unwrap();
                    let text = fs::read(&p).unwrap();
                    fs::write(p, text).unwrap();
                }
                _ => {
                    let p = fai_path(&f.path);
                    let text = fs::read(&p).unwrap();
                    fs::write(p, text).unwrap();
                }
            }
            assert!(s.request(|_| Ok(())).is_err());
            assert!(s.poisoned);
        }
    }
    #[test]
    fn change_during_request_discards_result_and_bad_m5_cannot_open() {
        let f = Fixture::new();
        let mut s = Session::open(&f.path).unwrap();
        let result = s.request(|r| {
            let b = r.fetch(0, 1, 1)?;
            fs::remove_file(fai_path(&f.path))?;
            Ok(b)
        });
        let output = f.dir.join("must-not-publish.txt");
        let publication = result.and_then(|bytes| {
            fs::write(&output, bytes)?;
            Ok(())
        });
        assert!(publication.is_err());
        assert!(!output.exists());
        assert_eq!(s.completed_requests(), 0);
        let f = Fixture::new();
        fs::write(
            dict_path(&f.path).unwrap(),
            "@SQ\tSN:first\tLN:20000\tM5:bad\n@SQ\tSN:second\tLN:18000\n",
        )
        .unwrap();
        assert!(Session::open(&f.path).is_err());
    }
}
