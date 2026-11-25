//! Same-filesystem, no-replace directory publication. No crash-durability claim.
use std::path::Path;
#[cfg(target_os = "linux")]
pub fn publish(from: &Path, to: &Path) -> std::io::Result<()> {
    use std::{ffi::CString, os::unix::ffi::OsStrExt};
    unsafe extern "C" {
        fn renameat2(
            oldfd: i32,
            old: *const std::ffi::c_char,
            newfd: i32,
            new: *const std::ffi::c_char,
            flags: u32,
        ) -> i32;
    }
    let old = CString::new(from.as_os_str().as_bytes())?;
    let new = CString::new(to.as_os_str().as_bytes())?;
    // Valid NUL-terminated paths remain alive; AT_FDCWD and RENAME_NOREPLACE
    // give same-filesystem atomic publication that never replaces a destination.
    if unsafe { renameat2(-100, old.as_ptr(), -100, new.as_ptr(), 1) } == 0 {
        Ok(())
    } else {
        Err(std::io::Error::last_os_error())
    }
}
#[cfg(not(target_os = "linux"))]
pub fn publish(_: &Path, _: &Path) -> std::io::Result<()> {
    Err(std::io::Error::other("Linux required"))
}
