//! Independent BGZF framing over the existing pure-Rust DEFLATE backend.
use flate2::{Compression, Crc, write::DeflateEncoder};
use std::io::{self, Write};
// Half-size input chunks leave ample framing/DEFLATE overhead even for incompressible data.
const CHUNK: usize = 32 * 1024;
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
pub fn write(mut output: impl Write, input: &[u8]) -> io::Result<()> {
    write_blocks(&mut output, input)?;
    output.write_all(&EOF)
}
fn write_blocks(mut output: impl Write, input: &[u8]) -> io::Result<()> {
    for chunk in input.chunks(CHUNK) {
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::new(2));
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
#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;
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
