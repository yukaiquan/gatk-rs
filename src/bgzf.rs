//! BGZF, the block-compressed gzip of BAM files and indexed VCFs: reading and writing.
use flate2::{Compression, Crc, write::DeflateEncoder};
use std::io::{self, Read, Seek, SeekFrom, Write};

// Half-size input chunks leave ample framing/DEFLATE overhead even for incompressible data.
const CHUNK: usize = 32 * 1024;
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
/// Write `input` as one complete BGZF file.
pub fn write(output: impl Write, input: &[u8]) -> io::Result<()> {
    write_level(output, input, 2)
}
/// Write `input` as one complete BGZF file with compression `level`, 0 to 9.
pub fn write_level(mut output: impl Write, input: &[u8], level: u32) -> io::Result<()> {
    write_blocks_level(&mut output, input, level)?;
    output.write_all(&EOF)
}
fn write_blocks(output: impl Write, input: &[u8]) -> io::Result<()> {
    write_blocks_level(output, input, 2)
}
fn write_blocks_level(mut output: impl Write, input: &[u8], level: u32) -> io::Result<()> {
    for chunk in input.chunks(CHUNK) {
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::new(level));
        encoder.write_all(chunk)?;
        let compressed = encoder.finish()?;
        let size = compressed.len() + 26;
        let bsize = u16::try_from(size - 1)
            .map_err(|_| io::Error::other("BGZF compressed block exceeds 64 KiB"))?;
        let mut header = [31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 0, 0];
        header[16..18].copy_from_slice(&bsize.to_le_bytes());
        let mut crc = Crc::new();
        crc.update(chunk);
        output.write_all(&header)?;
        output.write_all(&compressed)?;
        output.write_all(&crc.sum().to_le_bytes())?;
        output.write_all(&(chunk.len() as u32).to_le_bytes())?;
    }
    Ok(())
}

/// Incremental framing with one 32 KiB pending block and a single final EOF.
#[derive(Default)]
pub struct Stream {
    pending: Vec<u8>,
}
impl Stream {
    pub fn write(&mut self, mut output: impl Write, mut input: &[u8]) -> io::Result<()> {
        while !input.is_empty() {
            let n = input.len().min(CHUNK - self.pending.len());
            self.pending.extend_from_slice(&input[..n]);
            input = &input[n..];
            if self.pending.len() == CHUNK {
                write_blocks(&mut output, &self.pending)?;
                self.pending.clear();
            }
        }
        Ok(())
    }
    pub fn finish(self, mut output: impl Write) -> io::Result<()> {
        write_blocks(&mut output, &self.pending)?;
        output.write_all(&EOF)
    }
}
/// Decode each standard BGZF member separately, checking framing, CRC and ISIZE.
/// Empty members are not EOF: appended BGZF members remain visible.
pub struct Bgzf<R> {
    input: R,
    block: Vec<u8>,
    offset: usize,
    block_start: u64,
    next_start: u64,
}
impl<R: Read> Bgzf<R> {
    pub fn new(input: R) -> Self {
        Self {
            input,
            block: Vec::new(),
            offset: 0,
            block_start: 0,
            next_start: 0,
        }
    }
    fn next_block(&mut self) -> io::Result<bool> {
        let mut header = [0u8; 18];
        if self.input.read(&mut header[..1])? == 0 {
            return Ok(false);
        }
        self.input.read_exact(&mut header[1..])?;
        if header[..4] != [31, 139, 8, 4] || header[10..16] != [6, 0, 66, 67, 2, 0] {
            return Err(invalid("requires standard BGZF framing"));
        }
        let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        if size < 28 {
            return Err(invalid("invalid BGZF block length"));
        }
        let mut compressed = vec![0; size];
        compressed[..18].copy_from_slice(&header);
        self.input.read_exact(&mut compressed[18..])?;
        let mut decoder = flate2::bufread::GzDecoder::new(compressed.as_slice());
        self.block.clear();
        (&mut decoder).take(65537).read_to_end(&mut self.block)?;
        if !decoder.get_ref().is_empty() {
            return Err(invalid("BGZF block length disagrees with gzip member"));
        }
        if self.block.len() > 65536 {
            return Err(invalid("BGZF decoded block exceeds 64 KiB"));
        }
        self.block_start = self.next_start;
        self.next_start = self
            .next_start
            .checked_add(size as u64)
            .ok_or_else(|| invalid("BGZF file offset overflow"))?;
        if self.next_start >= (1u64 << 48) {
            return Err(invalid("BGZF position exceeds virtual-offset range"));
        }
        self.offset = 0;
        Ok(true)
    }
}
impl<R: Read> Bgzf<R> {
    pub fn virtual_position(&self) -> u64 {
        if self.offset == self.block.len() {
            self.next_start << 16
        } else {
            (self.block_start << 16) | self.offset as u64
        }
    }
    pub fn prepare_record(&mut self, exclusive_end: u64) -> io::Result<bool> {
        while self.offset == self.block.len() {
            // Empty BGZF members advance the physical pointer too. Recheck
            // the exclusive chunk end before decoding each subsequent member.
            if self.virtual_position() >= exclusive_end || !self.next_block()? {
                return Ok(false);
            }
        }
        Ok(self.virtual_position() < exclusive_end)
    }
}
impl<R: Read + Seek> Bgzf<R> {
    pub fn seek_virtual(&mut self, offset: u64) -> io::Result<u64> {
        let compressed = offset >> 16;
        let within = (offset & 65535) as usize;
        self.input.seek(SeekFrom::Start(compressed))?;
        self.block.clear();
        self.offset = 0;
        self.block_start = compressed;
        self.next_start = compressed;
        if !self.next_block()? {
            if within != 0 {
                return Err(invalid("BGZF virtual offset points beyond EOF"));
            }
        } else if within > self.block.len() {
            return Err(invalid("BGZF virtual offset exceeds decoded block"));
        }
        self.offset = within;
        Ok(self.virtual_position())
    }
}
impl<R: Read> Read for Bgzf<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        while self.offset == self.block.len() {
            if !self.next_block()? {
                return Ok(0);
            }
        }
        let n = out.len().min(self.block.len() - self.offset);
        out[..n].copy_from_slice(&self.block[self.offset..self.offset + n]);
        self.offset += n;
        Ok(n)
    }
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn boundary_sizes_and_incompressible_roundtrips() {
        let mut state = 0x12345678u32;
        let bytes: Vec<u8> = (0..200_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                state as u8
            })
            .collect();
        for n in [0, 1, 32767, 32768, 32769, 65536, 200000] {
            let mut out = Vec::new();
            write(&mut out, &bytes[..n]).unwrap();
            assert!(out.ends_with(&EOF));
            let mut decoded = Vec::new();
            flate2::read::MultiGzDecoder::new(out.as_slice())
                .read_to_end(&mut decoded)
                .unwrap();
            assert_eq!(decoded, &bytes[..n]);
            let mut at = 0;
            while at < out.len() {
                let size = usize::from(u16::from_le_bytes(
                    out[at + 16..at + 18].try_into().unwrap(),
                )) + 1;
                assert!((28..=65536).contains(&size));
                at += size;
            }
            assert_eq!(at, out.len());
            let mut again = Vec::new();
            write(&mut again, &bytes[..n]).unwrap();
            assert_eq!(out, again);
            for step in [1, 997, 32768, 60000] {
                let mut stream = Stream::default();
                let mut incremental = Vec::new();
                for fragment in bytes[..n].chunks(step) {
                    stream.write(&mut incremental, fragment).unwrap();
                    assert!(stream.pending.len() < CHUNK);
                }
                stream.finish(&mut incremental).unwrap();
                assert_eq!(incremental, out);
            }
        }
    }
    #[test]
    fn output_failure_is_propagated() {
        struct Broken;
        impl Write for Broken {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::new(io::ErrorKind::BrokenPipe, "test"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let mut stream = Stream::default();
        assert_eq!(
            stream.write(Broken, &[0; CHUNK]).unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
        assert_eq!(
            Stream::default().finish(Broken).unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
        let mut partial = Stream::default();
        partial.write(io::sink(), b"VCF").unwrap();
        assert_eq!(
            partial.finish(Broken).unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
        assert_eq!(
            write(Broken, b"VCF").unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
        assert_eq!(
            write(Broken, b"").unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
    }
}
