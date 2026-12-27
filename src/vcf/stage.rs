//! Explicit VCF/BGZF disk staging; no-replace publication after complete validation.
use crate::Failure;
use std::{
    fs,
    io::{self, BufRead, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

/// Sample-column budget shared by explicitly streamed selection and table export.
pub const MAX_SAMPLES: usize = 1024;
static NEXT_STAGE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub struct Stage {
    path: PathBuf,
    writer: BufWriter<fs::File>,
    bgzf: Option<crate::vcf::bgzf::Stream>,
}
impl Stage {
    pub fn new(output: &Path) -> Result<Self, Failure> {
        if !cfg!(target_os = "linux") {
            return Err("stream output currently requires Linux".into());
        }
        if fs::symlink_metadata(output).is_ok() {
            return Err("stream output destination already exists".into());
        }
        let parent = output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let path = parent.join(format!(
            ".gatk-select-stream-{}-{}.tmp",
            std::process::id(),
            NEXT_STAGE.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        let mut options = fs::OpenOptions::new();
        options.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let file = options
            .open(&path)
            .map_err(|e| Failure::from(e.to_string()))?;
        Ok(Self {
            path,
            writer: BufWriter::with_capacity(64 * 1024, file),
            bgzf: output
                .to_str()
                .is_some_and(|s| s.ends_with(".vcf.gz"))
                .then(crate::vcf::bgzf::Stream::default),
        })
    }
    pub fn write(&mut self, bytes: &[u8]) -> Result<(), Failure> {
        if let Some(bgzf) = &mut self.bgzf {
            return bgzf
                .write(&mut self.writer, bytes)
                .map_err(|e| Failure::from(e.to_string()));
        }
        self.writer
            .write_all(bytes)
            .map_err(|e| Failure::from(e.to_string()))
    }
    pub fn finish(self, input: &Path, output: &Path) -> Result<(), Failure> {
        self.finish_impl(Some(input), output)
    }
    pub fn finish_table(self, output: &Path) -> Result<(), Failure> {
        self.finish_impl(None, output)
    }
    fn finish_impl(mut self, input: Option<&Path>, output: &Path) -> Result<(), Failure> {
        if let Some(bgzf) = self.bgzf.take() {
            bgzf.finish(&mut self.writer)
                .map_err(|e| Failure::from(e.to_string()))?;
        }
        self.writer
            .flush()
            .map_err(|e| Failure::from(e.to_string()))?;
        self.writer
            .get_ref()
            .sync_all()
            .map_err(|e| Failure::from(e.to_string()))?;
        if let Some(input) = input {
            crate::vcf::output::validate(input, output)?;
        }
        crate::directory_publish::publish(&self.path, output)
            .map_err(|e| Failure::from(e.to_string()))
    }
}
impl Drop for Stage {
    fn drop(&mut self) {
        if let Err(e) = fs::remove_file(&self.path)
            && e.kind() != io::ErrorKind::NotFound
        {
            eprintln!(
                "stream temporary cleanup failed: {}: {e}",
                self.path.display()
            );
        }
    }
}

/// Enforce a 1 MiB physical-line bound before BufRead::read_line allocates it.
pub struct Lines<R> {
    inner: R,
    used: usize,
}
impl<R: BufRead> Lines<R> {
    pub fn new(inner: R) -> Self {
        Self { inner, used: 0 }
    }
}
impl<R: BufRead> Read for Lines<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let bytes = self.fill_buf()?;
        let n = bytes.len().min(buf.len());
        buf[..n].copy_from_slice(&bytes[..n]);
        self.consume(n);
        Ok(n)
    }
}
impl<R: BufRead> BufRead for Lines<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let bytes = self.inner.fill_buf()?;
        if !bytes.is_empty() && self.used == 1024 * 1024 {
            return Err(io::Error::other("stream input line exceeds 1 MiB"));
        }
        let n = bytes
            .iter()
            .position(|b| *b == b'\n')
            .map_or(bytes.len(), |n| n + 1)
            .min(1024 * 1024 - self.used);
        Ok(&bytes[..n])
    }
    fn consume(&mut self, n: usize) {
        // Callers consume only the slice most recently returned by fill_buf.
        let newline = self
            .inner
            .fill_buf()
            .is_ok_and(|b| n > 0 && b.get(n - 1) == Some(&b'\n'));
        self.used = if newline { 0 } else { self.used + n };
        self.inner.consume(n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn line_bound_is_per_physical_line_including_newline() {
        let line = "a".repeat(1024 * 1024 - 1) + "\n";
        let mut reader = Lines::new(io::Cursor::new(line.clone() + &line));
        let mut out = String::new();
        assert_eq!(reader.read_line(&mut out).unwrap(), 1024 * 1024);
        out.clear();
        assert_eq!(reader.read_line(&mut out).unwrap(), 1024 * 1024);
        let mut reader = Lines::new(io::Cursor::new("a".repeat(1024 * 1024 + 1)));
        out.clear();
        assert!(reader.read_line(&mut out).is_err());
        assert_eq!(out.len(), 1024 * 1024);
    }
}
