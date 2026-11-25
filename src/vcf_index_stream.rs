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
        loop {
            let n = source
                .read(&mut block)
                .map_err(|e| Failure::from(e.to_string()))?;
            if n == 0 {
                break;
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

pub struct Lines {
    source: BufReader<File>,
    block: Vec<u8>,
    at: usize,
    start: u64,
    next: u64,
    empty_seen: bool,
    require_eof: bool,
    done: bool,
    line: Vec<u8>,
    consumed: usize,
    offsets: Rc<Cell<(u64, u64)>>,
}
impl Lines {
    pub fn new(source: File, offsets: Rc<Cell<(u64, u64)>>) -> Self {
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
            offsets,
        }
    }
    /// Complete streamed VCF inputs must end in a validated empty BGZF member.
    pub fn complete(source: File) -> Self {
        let mut reader = Self::new(source, Rc::new(Cell::new((0, 0))));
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
impl Read for Lines {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let data = self.fill_buf()?;
        let n = data.len().min(out.len());
        out[..n].copy_from_slice(&data[..n]);
        self.consume(n);
        Ok(n)
    }
}
impl BufRead for Lines {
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
