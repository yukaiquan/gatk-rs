//! Results that appear all at once or not at all.
//!
//! A tool works in a private [`StagingDirectory`] and [`publish`] renames the finished file or
//! directory into place, never over an existing one. No claim is made about crashes.
use crate::Failure;
use std::{
    fs,
    path::{Path, PathBuf},
};

/// Rename `from` to `to` on the same file system; fail if `to` exists.
#[cfg(target_os = "linux")]
pub fn publish(from: &Path, to: &Path) -> std::io::Result<()> {
    use std::{ffi::CString, os::unix::ffi::OsStrExt};
    // Called by number: glibc has a wrapper only since 2.28, and release
    // builds must start on older systems. Kernels without the call (before
    // 3.15) answer ENOSYS, which is reported like any other failure.
    #[cfg(target_arch = "x86_64")]
    const RENAMEAT2: std::ffi::c_long = 316;
    #[cfg(not(target_arch = "x86_64"))]
    const RENAMEAT2: std::ffi::c_long = 276; // the generic table: arm64, riscv64
    unsafe extern "C" {
        fn syscall(number: std::ffi::c_long, ...) -> std::ffi::c_long;
    }
    let old = CString::new(from.as_os_str().as_bytes())?;
    let new = CString::new(to.as_os_str().as_bytes())?;
    // Valid NUL-terminated paths remain alive; AT_FDCWD and RENAME_NOREPLACE
    // give same-filesystem atomic publication that never replaces a destination.
    let done = unsafe {
        syscall(
            RENAMEAT2,
            -100i32,
            old.as_ptr(),
            -100i32,
            new.as_ptr(),
            1u32,
        )
    };
    if done == 0 {
        Ok(())
    } else {
        Err(std::io::Error::last_os_error())
    }
}
#[cfg(not(target_os = "linux"))]
pub fn publish(_: &Path, _: &Path) -> std::io::Result<()> {
    Err(std::io::Error::other("Linux required"))
}

/// A new directory beside the destination, removed again unless `published` is set.
pub(crate) struct StagingDirectory {
    pub(crate) path: PathBuf,
    pub(crate) published: bool,
}
impl StagingDirectory {
    pub(crate) fn new(parent: &Path) -> Result<Self, Failure> {
        #[cfg(not(target_os = "linux"))]
        return Err("native workflow publication requires Linux".into());
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::fs::DirBuilderExt;
            let stamp = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_err(|e| Failure::from(e.to_string()))?
                .as_nanos();
            for attempt in 0..100 {
                let path = parent.join(format!(
                    ".gatk-workflow-stage-{}-{stamp}-{attempt}",
                    std::process::id()
                ));
                match fs::DirBuilder::new().mode(0o700).create(&path) {
                    Ok(()) => {
                        return Ok(Self {
                            path,
                            published: false,
                        });
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e.to_string().into()),
                }
            }
            Err("could not reserve private staging directory".into())
        }
    }
}
impl Drop for StagingDirectory {
    fn drop(&mut self) {
        if !self.published
            && let Err(e) = fs::remove_dir_all(&self.path)
        {
            eprintln!(
                "workflow staging cleanup failed at {}: {e}",
                self.path.display()
            );
        }
    }
}

#[cfg(all(test, target_os = "linux"))]
mod tests {
    use super::*;
    #[test]
    fn concurrent_publish_has_one_winner_and_preserves_existing_directory() {
        let root = StagingDirectory::new(&std::env::temp_dir()).unwrap();
        let target = root.path.join("result");
        let a = root.path.join("a");
        let b = root.path.join("b");
        fs::create_dir(&a).unwrap();
        fs::create_dir(&b).unwrap();
        fs::write(a.join("identity"), "a").unwrap();
        fs::write(b.join("identity"), "b").unwrap();
        let barrier = std::sync::Arc::new(std::sync::Barrier::new(2));
        let handles = [a.clone(), b.clone()].map(|from| {
            let target = target.clone();
            let barrier = barrier.clone();
            std::thread::spawn(move || {
                barrier.wait();
                publish(&from, &target).is_ok()
            })
        });
        let outcomes = handles.map(|h| h.join().unwrap());
        assert_eq!(outcomes.iter().filter(|x| **x).count(), 1);
        let winner = fs::read(target.join("identity")).unwrap();
        let loser = if a.exists() { a } else { b };
        assert!(publish(&loser, &target).is_err());
        assert_eq!(fs::read(target.join("identity")).unwrap(), winner);
    }
}
