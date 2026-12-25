//! Same-filesystem, no-replace directory publication. No crash-durability claim.
use std::path::Path;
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
