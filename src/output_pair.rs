//! No-clobber two-file publication with ordinary-error rollback on local Unix filesystems.
//!
//! This is NOT a crash-atomic transaction: readers can observe the first link before
//! the second, and process termination can leave staging or one published file.
//! Both outputs must have the same existing canonical parent. The caller must own
//! that directory and exclude concurrent replacement/renaming of its entries.
//! Cleanup failures are reported with paths; no guarantee is made if the filesystem
//! stops permitting cleanup. A future user entry should prefer one VCF or one bundle.
use std::{io, path::Path};

/// Write two already-computed byte strings without replacing any existing entry.
/// On ordinary error, remove only artifacts owned by this attempt. Unsupported
/// platforms/filesystems are rejected rather than falling back to overwriting rename.
pub fn write_new_pair(first: (&Path, &[u8]), second: (&Path, &[u8])) -> io::Result<()> {
    #[cfg(unix)]
    {
        unix::publish(first, second, &mut |_, _| Ok(()))
    }
    #[cfg(not(unix))]
    {
        let _ = (first, second);
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "two-file publication requires Unix filesystem identity checks",
        ))
    }
}

/// Publish one complete file with the same no-clobber and rollback contract.
pub fn write_new_file(path: &Path, data: &[u8]) -> io::Result<()> {
    #[cfg(unix)]
    {
        unix::publish_many(&[(path, data)], &mut |_, _| Ok(()))
    }
    #[cfg(not(unix))]
    {
        let _ = (path, data);
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "publication requires Unix",
        ))
    }
}

#[cfg(unix)]
mod unix {
    use std::os::unix::{
        ffi::OsStrExt,
        fs::{DirBuilderExt, MetadataExt, OpenOptionsExt},
    };
    use std::{
        fs::{self, DirBuilder, File, OpenOptions},
        io::{self, Write},
        path::{Path, PathBuf},
        sync::atomic::{AtomicU64, Ordering},
    };
    static SEQUENCE: AtomicU64 = AtomicU64::new(0);
    type Identity = (u64, u64);
    fn identity(m: &fs::Metadata) -> Identity {
        (m.dev(), m.ino())
    }
    fn created_error(primary: io::Error, cleanup: io::Result<()>, path: &Path) -> io::Error {
        match cleanup {
            Ok(()) => primary,
            Err(e) => io::Error::new(
                primary.kind(),
                format!(
                    "{primary}; rollback/cleanup incomplete: {}: {e}",
                    path.display()
                ),
            ),
        }
    }
    fn absent(p: &Path) -> io::Result<()> {
        match fs::symlink_metadata(p) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
            Err(e) => Err(e),
            Ok(_) => Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("output already exists: {}", p.display()),
            )),
        }
    }
    fn destination(p: &Path) -> io::Result<PathBuf> {
        let bytes = p.as_os_str().as_bytes();
        if bytes.ends_with(b"/") || bytes.ends_with(b"/.") || bytes.ends_with(b"/..") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "output must name a file, not a directory path",
            ));
        }
        let name = p.file_name().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "output has no file name")
        })?;
        let parent = p
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let parent = fs::canonicalize(parent)?;
        if !parent.is_dir() {
            return Err(io::Error::new(
                io::ErrorKind::NotADirectory,
                "output parent is not a directory",
            ));
        }
        Ok(parent.join(name))
    }
    #[derive(Clone, Copy, PartialEq, Eq, Debug)]
    pub(super) enum Step {
        PartialWrite(usize),
        Synced(usize),
        BeforeLink(usize),
        Linked(usize),
        BeforeCleanup,
        BeforeDirectorySync,
    }
    struct Attempt {
        directory: PathBuf,
        directory_id: Identity,
        staged: Vec<(PathBuf, Identity)>,
        published: Vec<(PathBuf, Identity)>,
    }
    fn remove_owned(p: &Path, id: Identity, directory: bool) -> io::Result<()> {
        let m = match fs::symlink_metadata(p) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(()),
            other => other?,
        };
        if identity(&m) != id || m.file_type().is_symlink() || m.is_dir() != directory {
            return Err(io::Error::other(format!(
                "refusing to remove replaced artifact: {}",
                p.display()
            )));
        }
        if directory {
            fs::remove_dir(p)
        } else {
            fs::remove_file(p)
        }
    }
    impl Attempt {
        fn new(parent: &Path) -> io::Result<Self> {
            for _ in 0..1024 {
                let directory = parent.join(format!(
                    ".gatk-rust-output-{}-{}",
                    std::process::id(),
                    SEQUENCE.fetch_add(1, Ordering::Relaxed)
                ));
                match DirBuilder::new().mode(0o700).create(&directory) {
                    Ok(()) => {
                        let directory_id = match fs::symlink_metadata(&directory) {
                            Ok(m) => identity(&m),
                            Err(primary) => {
                                return Err(created_error(
                                    primary,
                                    fs::remove_dir(&directory),
                                    &directory,
                                ));
                            }
                        };
                        return Ok(Self {
                            directory,
                            directory_id,
                            staged: Vec::new(),
                            published: Vec::new(),
                        });
                    }
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e),
                }
            }
            Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                "cannot allocate a fresh staging directory",
            ))
        }
        fn cleanup(&mut self, rollback: bool) -> Vec<String> {
            let mut errors = Vec::new();
            if rollback {
                for (p, id) in self.published.iter().rev() {
                    if let Err(e) = remove_owned(p, *id, false) {
                        errors.push(format!("{}: {e}", p.display()));
                    }
                }
            }
            // Never recursively remove: unexpected entries or replaced directories
            // must be left untouched and reported, not deleted as collateral cleanup.
            match fs::symlink_metadata(&self.directory) {
                Ok(m)
                    if identity(&m) == self.directory_id
                        && m.is_dir()
                        && !m.file_type().is_symlink() =>
                {
                    for (p, id) in &self.staged {
                        if let Err(e) = remove_owned(p, *id, false) {
                            errors.push(format!("{}: {e}", p.display()));
                        }
                    }
                    if let Err(e) = remove_owned(&self.directory, self.directory_id, true) {
                        errors.push(format!("{}: {e}", self.directory.display()));
                    }
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                _ => errors.push(format!(
                    "staging directory unavailable or replaced: {}",
                    self.directory.display()
                )),
            }
            errors
        }
    }
    pub(super) fn publish(
        first: (&Path, &[u8]),
        second: (&Path, &[u8]),
        check: &mut impl FnMut(Step, &Path) -> io::Result<()>,
    ) -> io::Result<()> {
        if destination(first.0)? == destination(second.0)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "outputs resolve to the same path",
            ));
        }
        publish_many(&[first, second], check)
    }
    pub(super) fn publish_many(
        items: &[(&Path, &[u8])],
        check: &mut impl FnMut(Step, &Path) -> io::Result<()>,
    ) -> io::Result<()> {
        let outputs: Vec<_> = items
            .iter()
            .map(|(p, _)| destination(p))
            .collect::<io::Result<_>>()?;
        if outputs.iter().any(|p| p.parent() != outputs[0].parent()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "outputs require the same canonical parent directory",
            ));
        }
        for p in &outputs {
            absent(p)?;
        }
        let parent = outputs[0].parent().unwrap();
        let mut attempt = Attempt::new(parent)?;
        let operation = (|| {
            for (i, (_, data)) in items.iter().enumerate() {
                let p = attempt.directory.join(i.to_string());
                let mut file = OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .mode(0o600)
                    .open(&p)?;
                let id = match file.metadata() {
                    Ok(m) => identity(&m),
                    Err(primary) => {
                        drop(file);
                        return Err(created_error(primary, fs::remove_file(&p), &p));
                    }
                };
                attempt.staged.push((p.clone(), id));
                let midpoint = data.len() / 2;
                file.write_all(&data[..midpoint])?;
                check(Step::PartialWrite(i), &p)?;
                file.write_all(&data[midpoint..])?;
                file.sync_all()?;
                check(Step::Synced(i), &p)?;
            }
            for (i, output) in outputs.iter().enumerate() {
                check(Step::BeforeLink(i), output)?;
                // link() is atomic no-clobber; rename() could overwrite a winner
                // that appeared after the preflight check and must not be used.
                fs::hard_link(&attempt.staged[i].0, output)?;
                attempt
                    .published
                    .push((output.clone(), attempt.staged[i].1));
                check(Step::Linked(i), output)?;
            }
            check(Step::BeforeCleanup, &attempt.directory)?;
            let errors = attempt.cleanup(false);
            if !errors.is_empty() {
                return Err(io::Error::other(errors.join("; ")));
            }
            check(Step::BeforeDirectorySync, parent)?;
            File::open(parent)?.sync_all()?;
            Ok(())
        })();
        match operation {
            Ok(()) => Ok(()),
            Err(primary) => {
                let errors = attempt.cleanup(true);
                if errors.is_empty() {
                    Err(primary)
                } else {
                    Err(io::Error::new(
                        primary.kind(),
                        format!(
                            "{primary}; rollback/cleanup incomplete: {}",
                            errors.join("; ")
                        ),
                    ))
                }
            }
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use std::os::unix::fs::symlink;
        struct Scratch(PathBuf);
        impl Scratch {
            fn new() -> Self {
                let a = Attempt::new(&std::env::temp_dir()).unwrap();
                Self(a.directory)
            }
            fn paths(&self) -> (PathBuf, PathBuf) {
                (self.0.join("calls.vcf"), self.0.join("trace.tsv"))
            }
            fn names(&self) -> Vec<String> {
                let mut n: Vec<_> = fs::read_dir(&self.0)
                    .unwrap()
                    .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
                    .collect();
                n.sort();
                n
            }
        }
        impl Drop for Scratch {
            fn drop(&mut self) {
                fs::remove_dir_all(&self.0).unwrap();
            }
        }
        #[test]
        fn single_file_publication_and_failures() {
            let s = Scratch::new();
            let (a, _) = s.paths();
            for fail in [
                Step::PartialWrite(0),
                Step::Synced(0),
                Step::BeforeLink(0),
                Step::Linked(0),
                Step::BeforeCleanup,
                Step::BeforeDirectorySync,
            ] {
                assert!(
                    publish_many(&[(&a, b"vcf")], &mut |step, _| {
                        if step == fail {
                            Err(io::Error::other("injected"))
                        } else {
                            Ok(())
                        }
                    })
                    .is_err()
                );
                assert!(s.names().is_empty());
            }
            super::super::write_new_file(&a, b"vcf").unwrap();
            assert!(super::super::write_new_file(&a, b"replace").is_err());
            assert_eq!(fs::read(&a).unwrap(), b"vcf");
            assert_eq!(s.names(), ["calls.vcf"]);
        }
        #[test]
        fn success_exact_bytes_without_staging() {
            let s = Scratch::new();
            let (a, b) = s.paths();
            super::super::write_new_pair((&a, b"vcf\n"), (&b, b"trace\n")).unwrap();
            assert_eq!(fs::read(a).unwrap(), b"vcf\n");
            assert_eq!(fs::read(b).unwrap(), b"trace\n");
            assert_eq!(s.names(), ["calls.vcf", "trace.tsv"]);
        }
        #[test]
        fn both_existing_file_positions_are_preserved() {
            for first in [true, false] {
                let s = Scratch::new();
                let (a, b) = s.paths();
                let old = if first { &a } else { &b };
                fs::write(old, b"keep").unwrap();
                assert!(super::super::write_new_pair((&a, b"new"), (&b, b"new")).is_err());
                assert_eq!(fs::read(old).unwrap(), b"keep");
                assert_eq!(s.names().len(), 1);
            }
        }
        #[test]
        fn directories_and_dangling_symlinks_are_not_overwritten() {
            for dangling in [true, false] {
                let s = Scratch::new();
                let (a, b) = s.paths();
                if dangling {
                    symlink("absent", &b).unwrap()
                } else {
                    fs::create_dir(&b).unwrap()
                }
                assert!(super::super::write_new_pair((&a, b"new"), (&b, b"new")).is_err());
                assert!(!a.exists());
                assert_eq!(s.names(), ["trace.tsv"]);
                assert_eq!(
                    fs::symlink_metadata(&b).unwrap().file_type().is_symlink(),
                    dangling
                );
            }
        }
        #[test]
        fn aliases_and_distinct_parents_are_rejected() {
            let s = Scratch::new();
            let (a, b) = s.paths();
            fs::create_dir(s.0.join("sub")).unwrap();
            assert!(
                super::super::write_new_pair((&a, b"a"), (&s.0.join("sub/../calls.vcf"), b"b"))
                    .is_err()
            );
            assert!(
                super::super::write_new_pair((&a, b"a"), (&s.0.join("sub/trace"), b"b")).is_err()
            );
            assert!(
                super::super::write_new_pair((&s.0.join("missing/a"), b"a"), (&b, b"b")).is_err()
            );
            assert_eq!(s.names(), ["sub"]);
        }
        #[test]
        fn every_injected_io_boundary_rolls_back() {
            for fail in [
                Step::PartialWrite(0),
                Step::PartialWrite(1),
                Step::Synced(0),
                Step::Synced(1),
                Step::BeforeLink(0),
                Step::BeforeLink(1),
                Step::Linked(0),
                Step::Linked(1),
                Step::BeforeCleanup,
                Step::BeforeDirectorySync,
            ] {
                let s = Scratch::new();
                let (a, b) = s.paths();
                let e = publish((&a, b"payload1"), (&b, b"payload2"), &mut |step, _| {
                    if step == fail {
                        Err(io::Error::other("injected I/O failure"))
                    } else {
                        Ok(())
                    }
                })
                .unwrap_err();
                assert!(e.to_string().contains("injected I/O failure"));
                assert!(s.names().is_empty(), "{fail:?}: {:?}", s.names());
            }
        }
        #[test]
        fn competing_second_destination_is_preserved_and_first_rolls_back() {
            let s = Scratch::new();
            let (a, b) = s.paths();
            let e = publish((&a, b"a"), (&b, b"b"), &mut |step, p| {
                if step == Step::BeforeLink(1) {
                    fs::write(p, b"other writer")?;
                }
                Ok(())
            })
            .unwrap_err();
            assert_eq!(e.kind(), io::ErrorKind::AlreadyExists);
            assert!(!a.exists());
            assert_eq!(fs::read(&b).unwrap(), b"other writer");
            assert_eq!(s.names(), ["trace.tsv"]);
        }
        #[test]
        fn cleanup_obstruction_is_reported_without_deleting_unknown_entries() {
            let s = Scratch::new();
            let (a, b) = s.paths();
            let e = publish((&a, b"a"), (&b, b"b"), &mut |step, p| {
                if step == Step::BeforeCleanup {
                    fs::write(p.join("foreign"), b"preserve")?;
                    return Err(io::Error::other("injected cleanup obstruction"));
                }
                Ok(())
            })
            .unwrap_err();
            assert!(e.to_string().contains("rollback/cleanup incomplete"));
            assert!(!a.exists() && !b.exists());
            let entries: Vec<_> = fs::read_dir(&s.0)
                .unwrap()
                .map(|e| e.unwrap().path())
                .collect();
            assert_eq!(entries.len(), 1);
            assert!(e.to_string().contains(entries[0].to_str().unwrap()));
            assert_eq!(fs::read(entries[0].join("foreign")).unwrap(), b"preserve");
            assert_eq!(fs::read_dir(&entries[0]).unwrap().count(), 1);
        }
        #[test]
        fn replaced_published_entry_is_not_removed_by_rollback() {
            let s = Scratch::new();
            let (a, b) = s.paths();
            let e = publish((&a, b"a"), (&b, b"b"), &mut |step, p| {
                if step == Step::Linked(0) {
                    fs::remove_file(p)?;
                    fs::write(p, b"replacement")?;
                    return Err(io::Error::other("stop"));
                }
                Ok(())
            })
            .unwrap_err();
            assert!(e.to_string().contains("rollback/cleanup incomplete"));
            assert_eq!(fs::read(a).unwrap(), b"replacement");
            assert!(!b.exists());
            assert_eq!(s.names(), ["calls.vcf"]);
        }
    }
}
