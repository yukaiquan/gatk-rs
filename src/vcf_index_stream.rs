//! Bounded BGZF line decoding and disk-backed exact source snapshot for TBI.
use crate::Failure;
use std::{
    cell::Cell,
    fs::{self, File},
    io::{self, BufRead, BufReader, Cursor, Read, Write},
    path::{Path, PathBuf},
    rc::Rc,
};
pub struct Snapshot {
    pub path: PathBuf,
}
impl Snapshot {
    pub fn new(input: &Path, output: &Path) -> Result<Self, Failure> {
        Self::new_limited(input, output, u64::MAX)
    }
    pub fn new_limited(input: &Path, output: &Path, limit: u64) -> Result<Self, Failure> {
        if !cfg!(target_os = "linux") {
            return Err("streaming index publication requires Linux".into());
        }
        let parent = output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let path = parent.join(format!(".gatk-index-source-{}.tmp", std::process::id()));
        let mut options = fs::OpenOptions::new();
        options.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let mut dest = options
            .open(&path)
            .map_err(|e| Failure::from(e.to_string()))?;
        let snapshot = Self { path };
        let mut source = File::open(input).map_err(|e| Failure::from(e.to_string()))?;
        let mut block = [0; 65536];
        let mut copied = 0u64;
        loop {
            let n = source
                .read(&mut block)
                .map_err(|e| Failure::from(e.to_string()))?;
            if n == 0 {
                break;
            }
            copied = copied.checked_add(n as u64).ok_or("source size overflow")?;
            if copied > limit {
                return Err("CSI compressed source exceeds 16 GiB budget".into());
            }
            dest.write_all(&block[..n])
                .map_err(|e| Failure::from(e.to_string()))?;
        }
        Ok(snapshot)
    }
}
impl Drop for Snapshot {
    fn drop(&mut self) {
        if let Err(e) = fs::remove_file(&self.path) {
            eprintln!("index source snapshot cleanup failed: {e}");
        }
    }
}

pub struct Lines<R: Read = File> {
    source: BufReader<R>,
    block: Vec<u8>,
    at: usize,
    start: u64,
    next: u64,
    empty_seen: bool,
    require_eof: bool,
    done: bool,
    line: Vec<u8>,
    consumed: usize,
    decoded_bytes: u64,
    decoded_limit: u64,
    offsets: Rc<Cell<(u64, u64)>>,
}
impl<R: Read> Lines<R> {
    pub fn new(source: R, offsets: Rc<Cell<(u64, u64)>>) -> Self {
        Self {
            source: BufReader::new(source),
            block: Vec::new(),
            at: 0,
            start: 0,
            next: 0,
            empty_seen: false,
            require_eof: false,
            done: false,
            line: Vec::new(),
            consumed: 0,
            decoded_bytes: 0,
            decoded_limit: u64::MAX,
            offsets,
        }
    }
    pub fn with_decoded_limit(mut self, limit: u64) -> Self {
        self.decoded_limit = limit;
        self
    }
    /// Complete streamed VCF inputs must end in a validated empty BGZF member.
    pub fn complete(source: R) -> Self {
        Self::complete_with_offsets(source, Rc::new(Cell::new((0, 0))))
    }
    pub fn complete_with_offsets(source: R, offsets: Rc<Cell<(u64, u64)>>) -> Self {
        let mut reader = Self::new(source, offsets);
        reader.require_eof = true;
        reader
    }
    fn position(&self) -> u64 {
        if self.at == self.block.len() {
            self.next << 16
        } else {
            (self.start << 16) | self.at as u64
        }
    }
    fn load(&mut self) -> io::Result<bool> {
        let mut header = [0; 18];
        if self.source.read(&mut header[..1])? == 0 {
            if self.require_eof && !self.empty_seen {
                return Err(io::Error::other(
                    "streamed BGZF requires a complete EOF member",
                ));
            }
            self.done = true;
            return Ok(false);
        }
        self.source.read_exact(&mut header[1..])?;
        let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        if size < 28 {
            return Err(io::Error::other("invalid BGZF block length"));
        }
        let mut compressed = vec![0; size];
        compressed[..18].copy_from_slice(&header);
        self.source.read_exact(&mut compressed[18..])?;
        self.block.clear();
        crate::bam::Bgzf::new(Cursor::new(compressed)).read_to_end(&mut self.block)?;
        if self.empty_seen && !self.block.is_empty() {
            return Err(io::Error::other(
                "embedded empty BGZF members are unsupported for VCF indexing",
            ));
        }
        self.empty_seen |= self.block.is_empty();
        self.start = self.next;
        self.next += size as u64;
        if self.next >= 1u64 << 48 {
            return Err(io::Error::other("BGZF virtual offset exceeds 48 bits"));
        }
        self.at = 0;
        Ok(true)
    }
    fn line(&mut self) -> io::Result<()> {
        self.line.clear();
        self.consumed = 0;
        let mut begin = None;
        let mut end = 0;
        loop {
            while self.at == self.block.len() && !self.done {
                if !self.load()? {
                    break;
                }
            }
            if self.done {
                break;
            }
            begin.get_or_insert(self.position());
            let remaining = &self.block[self.at..];
            let n = remaining
                .iter()
                .position(|b| *b == b'\n')
                .map_or(remaining.len(), |i| i + 1);
            if self.line.len() + n > 1024 * 1024 {
                return Err(io::Error::other("index input line exceeds 1 MiB"));
            }
            self.decoded_bytes = self
                .decoded_bytes
                .checked_add(n as u64)
                .ok_or_else(|| io::Error::other("decoded size overflow"))?;
            if self.decoded_bytes > self.decoded_limit {
                return Err(io::Error::other("CSI decoded source exceeds 64 GiB budget"));
            }
            self.line.extend_from_slice(&remaining[..n]);
            self.at += n;
            end = self.position();
            if self.line.last() == Some(&b'\n') {
                break;
            }
        }
        if let Some(begin) = begin {
            self.offsets.set((begin, end));
        }
        Ok(())
    }
}
impl<R: Read> Read for Lines<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let data = self.fill_buf()?;
        let n = data.len().min(out.len());
        out[..n].copy_from_slice(&data[..n]);
        self.consume(n);
        Ok(n)
    }
}
impl<R: Read> BufRead for Lines<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.consumed == self.line.len() && !self.done {
            self.line()?;
        }
        Ok(&self.line[self.consumed..])
    }
    fn consume(&mut self, n: usize) {
        self.consumed += n;
    }
}

#[cfg(test)]
mod budget_tests {
    use super::*;
    #[test]
    fn immutable_cursor_preserves_complete_bgzf_checks_and_offsets() {
        let text = b"placeholder\t1\tEND=7\n";
        let mut encoded = Vec::new();
        crate::bgzf_output::write(&mut encoded, text).unwrap();
        let offsets = Rc::new(Cell::new((0, 0)));
        let mut reader =
            Lines::complete_with_offsets(Cursor::new(encoded.clone()), offsets.clone());
        let mut line = String::new();
        reader.read_line(&mut line).unwrap();
        assert_eq!(line.as_bytes(), text);
        let (start, end) = offsets.get();
        assert!(end > start);
        assert_eq!(reader.read_line(&mut String::new()).unwrap(), 0);
        let mut crc = encoded.clone();
        let size = usize::from(u16::from_le_bytes([crc[16], crc[17]])) + 1;
        crc[size - 8] ^= 1;
        let mut tail = encoded.clone();
        tail.push(1);
        for data in [encoded[..encoded.len() - 28].to_vec(), crc, tail] {
            assert!(
                Lines::complete(Cursor::new(data))
                    .read_to_end(&mut Vec::new())
                    .is_err()
            );
        }
        assert!(
            Lines::complete(Cursor::new(encoded))
                .with_decoded_limit(3)
                .read_to_end(&mut Vec::new())
                .is_err()
        );
    }
    #[test]
    fn source_and_decode_budgets_fail_without_leaking_snapshot() {
        let root =
            std::env::temp_dir().join(format!("gatk-csi-byte-budget-{}", std::process::id()));
        fs::create_dir(&root).unwrap();
        let source = root.join("s.vcf.gz");
        let mut f = File::create(&source).unwrap();
        crate::bgzf_output::write(&mut f, b"abcdef\n").unwrap();
        drop(f);
        assert!(Snapshot::new_limited(&source, &root.join("s.csi"), 1).is_err());
        assert_eq!(fs::read_dir(&root).unwrap().count(), 1);
        let offsets = Rc::new(Cell::new((0, 0)));
        let mut reader = Lines::new(File::open(&source).unwrap(), offsets).with_decoded_limit(6);
        assert!(reader.read_to_end(&mut Vec::new()).is_err());
        let mut reader = Lines::new(File::open(&source).unwrap(), Rc::new(Cell::new((0, 0))))
            .with_decoded_limit(7);
        let mut bytes = Vec::new();
        reader.read_to_end(&mut bytes).unwrap();
        assert_eq!(bytes, b"abcdef\n");
        fs::remove_dir_all(root).unwrap();
    }
}
