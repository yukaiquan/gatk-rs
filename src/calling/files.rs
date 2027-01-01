//! Input files that are whole, and output files that appear under their name only
//! once they are.
use super::io::Error;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// The end-of-file container of CRAM 3, as the specification has it. The high half of
/// byte 8 is not used.
const CRAM_END: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// Say which file an error of the system is about.
pub fn named<T>(path: &Path, result: io::Result<T>) -> Result<T, Error> {
    result.map_err(|e| format!("{}: {e}", path.display()).into())
}

/// Stop at a BGZF file (BAM, .vcf.gz) or CRAM without the block that ends such a file:
/// the run that wrote it was stopped, or a copy of it was. Read as it is, it gives
/// records that look fine as far as they go, and no sign of those that are missing.
/// Pipes and files of another kind are left alone.
pub fn check_whole(path: &Path) -> Result<(), Error> {
    if !named(path, fs::metadata(path))?.is_file() {
        return Ok(());
    }
    let whole = named(path, File::open(path).and_then(|mut f| ends_well(&mut f)))?;
    if whole {
        return Ok(());
    }
    let path = path.display();
    Err(format!(
        "{path}: this file is cut off: the block that ends every BAM, CRAM and .vcf.gz file is not \
         there. The run or the copy that made it was probably stopped early, so records are \
         missing. Make it again. If it is complete all the same, write it anew with samtools view \
         or bcftools view"
    )
    .into())
}

/// Whether a file ends as its kind has to.
fn ends_well(file: &mut (impl Read + Seek)) -> io::Result<bool> {
    let mut head = Vec::new();
    file.by_ref().take(18).read_to_end(&mut head)?;
    let bgzf = head.len() == 18 && head[..4] == [31, 139, 8, 4] && head[12..14] == *b"BC";
    let cram = head.starts_with(b"CRAM\x03");
    if !bgzf && !cram {
        return Ok(true);
    }
    let len = file.seek(SeekFrom::End(0))?;
    file.seek(SeekFrom::Start(len.saturating_sub(64)))?;
    let mut tail = Vec::new();
    file.read_to_end(&mut tail)?;
    if cram {
        let Some(mut end) = tail.last_chunk::<38>().copied() else {
            return Ok(false);
        };
        end[8] &= 0x0f;
        return Ok(end == CRAM_END);
    }
    // A last block without anything in it, however it was compressed.
    let empty = |block: &[u8]| {
        block.len() >= 26
            && block.starts_with(&[31, 139, 8, 4])
            && block[12..16] == [b'B', b'C', 2, 0]
            && usize::from(u16::from_le_bytes([block[16], block[17]])) + 1 == block.len()
            && block.ends_with(&[0; 8])
    };
    Ok((0..tail.len()).any(|i| empty(&tail[i..])))
}

/// Stop when `output` is one of the files that are read.
pub fn check_output<'a>(
    output: &Path,
    inputs: impl IntoIterator<Item = &'a Path>,
) -> Result<(), Error> {
    let Some(own) = identity(output) else {
        return Ok(());
    };
    for input in inputs {
        if identity(input).as_ref() == Some(&own) {
            return Err(format!(
                "-O {} is also read as an input, and writing it would destroy it. Give another name",
                output.display()
            )
            .into());
        }
    }
    Ok(())
}

/// A path that leads to the same file as one before it.
pub fn again(paths: &[PathBuf]) -> Option<&Path> {
    let mut before = Vec::new();
    let mut known = |path: &&PathBuf| {
        let own = identity(path);
        let again = own.is_some() && before.contains(&own);
        before.push(own);
        again
    };
    paths.iter().find(|path| known(path)).map(PathBuf::as_path)
}

/// What tells a regular file from others, whatever path leads to it.
#[cfg(unix)]
fn identity(path: &Path) -> Option<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    let found = fs::metadata(path).ok().filter(|m| m.is_file())?;
    Some((found.dev(), found.ino()))
}
#[cfg(not(unix))]
fn identity(path: &Path) -> Option<PathBuf> {
    path.canonicalize().ok().filter(|p| p.is_file())
}

/// An output file on its way. It is written as `NAME.partial` and gets its name when it is
/// complete, so that a run that is stopped leaves nothing that looks like a result.
pub struct Output {
    /// The name that was asked for, for messages.
    path: PathBuf,
    /// The file it stands for, which is another for a symbolic link.
    target: PathBuf,
    /// `None` for what is written under its name from the start: a pipe or a device.
    partial: Option<PathBuf>,
}

impl Output {
    /// What has the name now is removed at once.
    pub fn create(path: &Path) -> Result<(Self, File), Error> {
        let (output, file) = Self::replacing(path)?;
        if output.partial.is_some() {
            match fs::remove_file(&output.target) {
                Err(e) if e.kind() != io::ErrorKind::NotFound => output.named(Err(e))?,
                _ => {}
            }
        }
        Ok((output, file))
    }

    /// What has the name now stays until the new file is complete.
    pub fn replacing(path: &Path) -> Result<(Self, File), Error> {
        let fail = |e: io::Error| -> Error { unwritable(path, &e).into() };
        let mut output = Self {
            path: path.to_owned(),
            target: path.to_owned(),
            partial: None,
        };
        if takes_it_directly(path) {
            return Ok((output, File::create(path).map_err(fail)?));
        }
        if fs::symlink_metadata(path).is_ok_and(|m| m.is_symlink()) {
            output.target = match path.canonicalize() {
                Ok(target) => target,
                // It leads to a file that is not there yet.
                Err(_) => {
                    let to = fs::read_link(path).map_err(fail)?;
                    path.parent().unwrap_or(Path::new("")).join(to)
                }
            };
        }
        let mut name: OsString = output.target.clone().into();
        name.push(".partial");
        let partial = PathBuf::from(name);
        match File::create(&partial) {
            Ok(file) => {
                output.partial = Some(partial);
                Ok((output, file))
            }
            // A file that may be written in a directory that may not.
            Err(e) if e.kind() == io::ErrorKind::PermissionDenied && path.is_file() => {
                Ok((output, File::create(path).map_err(fail)?))
            }
            Err(e) => Err(fail(e)),
        }
    }

    /// Say which file an error in writing it is about.
    pub fn named<T>(&self, result: io::Result<T>) -> Result<T, Error> {
        result.map_err(|e| format!("cannot write {}: {e}", self.path.display()).into())
    }

    /// Give the complete file its name.
    pub fn publish(mut self) -> Result<(), Error> {
        match &self.partial {
            Some(partial) => {
                self.named(fs::rename(partial, &self.target))?;
                self.partial = None;
                Ok(())
            }
            None => Ok(()),
        }
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        if let Some(partial) = &self.partial {
            let _ = fs::remove_file(partial);
        }
    }
}

/// What to say when `path` cannot be made.
pub fn unwritable(path: &Path, e: &io::Error) -> String {
    let parent = path.parent().filter(|dir| !dir.as_os_str().is_empty());
    let path = path.display();
    match parent.filter(|dir| !dir.is_dir()) {
        Some(dir) => {
            let dir = dir.display();
            format!("cannot write {path}: there is no directory {dir}")
        }
        None => format!("cannot write {path}: {e}"),
    }
}

/// Write a small output at once.
pub fn write(path: &Path, bytes: &[u8]) -> Result<(), Error> {
    let (output, mut file) = Output::replacing(path)?;
    output.named(file.write_all(bytes))?;
    drop(file);
    output.publish()
}

/// Whether an output is a pipe, a terminal or the like, or `/dev/stdout`, which may be
/// sent to a file.
fn takes_it_directly(path: &Path) -> bool {
    path.starts_with("/dev")
        || path.starts_with("/proc")
        || fs::metadata(path).is_ok_and(|m| !m.is_file())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::compress::Bgzf;
    use std::io::Cursor;

    fn directory(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("gatkrs-files-{name}-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn a_file_that_was_cut_is_noticed_wherever_it_was() {
        let mut out = Bgzf::new(Vec::new());
        for i in 0..3_000 {
            out.write_all(format!("line {i}\n").as_bytes()).unwrap();
            if i % 1_000 == 999 {
                out.flush_block().unwrap();
            }
        }
        let bytes = out.finish().unwrap().0;
        let whole = |bytes: &[u8]| ends_well(&mut Cursor::new(bytes)).unwrap();
        assert!(whole(&bytes));
        for n in 18..bytes.len() {
            assert!(!whole(&bytes[..n]), "{n} of {}", bytes.len());
        }
        // The last block may be compressed in another way.
        let end = bytes.len() - 28;
        let mut stored = bytes[..end].to_vec();
        stored.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 30, 0]);
        stored.extend_from_slice(&[1, 0, 0, 255, 255]);
        stored.extend_from_slice(&[0; 8]);
        assert!(whole(&stored));

        let mut cram = b"CRAM\x03\x01".to_vec();
        cram.extend_from_slice(&[7; 100]);
        assert!(!whole(&cram));
        cram.extend_from_slice(&CRAM_END);
        assert!(whole(&cram));
        for n in 6..cram.len() {
            assert!(!whole(&cram[..n]));
        }
        // Text, another gzip file, nothing at all.
        for other in [&b"##fileformat=VCFv4.2\n"[..], &[31, 139, 8, 0], b""] {
            assert!(whole(other));
        }
    }

    #[test]
    fn an_output_has_its_name_only_when_it_is_complete() {
        let dir = directory("output");
        let path = dir.join("x.vcf");
        let partial = dir.join("x.vcf.partial");
        fs::write(&path, "old").unwrap();
        let (output, mut file) = Output::create(&path).unwrap();
        file.write_all(b"new").unwrap();
        assert!(!path.exists() && partial.exists());
        drop((output, file));
        assert!(!path.exists() && !partial.exists());
        // What a run that was killed left behind is in nobody's way.
        fs::write(&partial, "left behind, and longer").unwrap();
        let (output, mut file) = Output::create(&path).unwrap();
        file.write_all(b"new").unwrap();
        output.publish().unwrap();
        assert_eq!(fs::read(&path).unwrap(), b"new");
        assert!(!partial.exists());
        let error = Output::create(&dir.join("none/x.vcf")).err().unwrap();
        assert!(error.to_string().contains("there is no directory"));
        #[cfg(unix)]
        for (to, was) in [("x.vcf", true), ("y.vcf", false)] {
            let link = dir.join(format!("link-{to}"));
            std::os::unix::fs::symlink(to, &link).unwrap();
            assert_eq!(link.exists(), was);
            let (output, mut file) = Output::create(&link).unwrap();
            file.write_all(b"linked").unwrap();
            output.publish().unwrap();
            assert!(fs::symlink_metadata(&link).unwrap().is_symlink());
            assert_eq!(fs::read(dir.join(to)).unwrap(), b"linked");
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn an_output_that_is_an_input_is_refused() {
        let dir = directory("same");
        let (a, b) = (dir.join("a"), dir.join("b"));
        fs::write(&a, "").unwrap();
        fs::write(&b, "").unwrap();
        let check = |output: &Path| check_output(output, [a.as_path(), b.as_path()]);
        assert!(check(&dir.join("c")).is_ok());
        assert!(check(&b).is_err());
        assert!(check(&dir.join("./../").join(dir.file_name().unwrap()).join("a")).is_err());
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink("b", dir.join("l")).unwrap();
            fs::hard_link(&a, dir.join("h")).unwrap();
            assert!(check(&dir.join("l")).is_err() && check(&dir.join("h")).is_err());
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
