//! Bounded plain-FASTA byte access, NOT reference identity verification.
//! FAI coordinates and physical offsets are u64; CSI is unrelated to this layer.
//! Callers must separately validate the complete FASTA, dictionary and M5.
use std::io::{self, Read, Seek, SeekFrom};

pub const MAX_WINDOW: u64 = 64 * 1024 * 1024;
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}
fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}
impl Layout {
    /// Checks geometry and representability, not that a file matches the index.
    pub fn new(length: u64, offset: u64, line_bases: u64, line_bytes: u64) -> io::Result<Self> {
        if length == 0
            || line_bases == 0
            || line_bytes < line_bases
            || line_bytes - line_bases > 2
            || (line_bytes == line_bases && length > line_bases)
        {
            return Err(invalid("invalid FAI geometry"));
        }
        let result = Self {
            length,
            offset,
            line_bases,
            line_bytes,
        };
        // Validate the full advertised span before allocating or doing I/O.
        result
            .byte_offset(length)?
            .checked_add(1)
            .ok_or_else(|| invalid("FAI end offset overflow"))?;
        Ok(result)
    }
    /// One-based absolute sequence coordinate -> zero-based physical file offset.
    pub fn byte_offset(&self, position: u64) -> io::Result<u64> {
        if position == 0 || position > self.length {
            return Err(invalid("FAI position out of bounds"));
        }
        let p = position - 1;
        (p / self.line_bases)
            .checked_mul(self.line_bytes)
            .and_then(|x| x.checked_add(self.offset))
            .and_then(|x| x.checked_add(p % self.line_bases))
            .ok_or_else(|| invalid("FAI seek offset overflow"))
    }
    /// Inclusive one-based range. O(window) memory, independent of file/contig size.
    /// Returns raw bytes; alphabet/case policy belongs to the reference layer.
    /// Crossed line separators are checked; bytes outside this range are not audited.
    pub fn read_window<R: Read + Seek>(
        &self,
        reader: &mut R,
        start: u64,
        end: u64,
        budget: u64,
    ) -> io::Result<Vec<u8>> {
        if start == 0 || end < start || end > self.length {
            return Err(invalid("invalid FAI query"));
        }
        let count = end - start + 1;
        if count > budget || count > MAX_WINDOW {
            return Err(invalid("FAI query exceeds window budget"));
        }
        let count = usize::try_from(count)
            .map_err(|_| invalid("FAI query exceeds platform address space"))?;
        let mut out = Vec::new();
        out.try_reserve_exact(count)
            .map_err(|_| invalid("FAI window allocation failed"))?;
        out.resize(count, 0);
        reader.seek(SeekFrom::Start(self.byte_offset(start)?))?;
        let mut position = start;
        let mut written = 0;
        while written < count {
            let n = (self.line_bases - (position - 1) % self.line_bases)
                .min((count - written) as u64) as usize;
            reader.read_exact(&mut out[written..written + n])?;
            written += n;
            if written < count {
                position = position
                    .checked_add(n as u64)
                    .ok_or_else(|| invalid("FAI coordinate overflow"))?;
                let width = (self.line_bytes - self.line_bases) as usize;
                let mut separator = [0; 2];
                reader.read_exact(&mut separator[..width])?;
                let expected: &[u8] = match width {
                    1 => b"\n",
                    2 => b"\r\n",
                    _ => b"",
                };
                if &separator[..width] != expected {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "FAI line separator mismatch",
                    ));
                }
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Cursor, Write};
    #[test]
    fn all_ranges_lf_crlf_and_terminal_short_or_full_line() {
        for separator in [b"\n".as_slice(), b"\r\n".as_slice()] {
            for bases in [b"ACGTNRYTA".as_slice(), b"ACGTNRYT".as_slice()] {
                for trailing in [false, true] {
                    let mut bytes = b">toy\n".to_vec();
                    for (i, chunk) in bases.chunks(4).enumerate() {
                        bytes.extend(chunk);
                        if trailing || (i + 1) * 4 < bases.len() {
                            bytes.extend(separator);
                        }
                    }
                    let layout =
                        Layout::new(bases.len() as u64, 5, 4, 4 + separator.len() as u64).unwrap();
                    for start in 1..=bases.len() {
                        for end in start..=bases.len() {
                            assert_eq!(
                                layout
                                    .read_window(
                                        &mut Cursor::new(&bytes),
                                        start as u64,
                                        end as u64,
                                        100
                                    )
                                    .unwrap(),
                                bases[start - 1..end]
                            );
                        }
                    }
                }
            }
        }
    }
    #[test]
    fn arithmetic_beyond_u32_coordinates_and_four_gib_offsets() {
        let offset = (1_u64 << 32) + 17;
        let layout = Layout::new(1_u64 << 33, offset, 60, 62).unwrap();
        for p in [1, 60, 61, 1 << 29, 1 << 32, (1 << 33) - 1, 1 << 33] {
            let expected = offset as u128 + ((p - 1) / 60) as u128 * 62 + ((p - 1) % 60) as u128;
            assert_eq!(u128::from(layout.byte_offset(p).unwrap()), expected);
        }
    }
    #[test]
    fn invalid_geometry_and_arithmetic_overflow() {
        for args in [
            (0, 0, 1, 2),
            (1, 0, 0, 1),
            (3, 0, 3, 2),
            (3, 0, 1, 4),
            (4, 0, 3, 3),
            (3, u64::MAX - 1, 2, 3),
            (u64::MAX, 0, 1, 2),
            (1, u64::MAX, 1, 1),
        ] {
            assert!(
                Layout::new(args.0, args.1, args.2, args.3).is_err(),
                "{args:?}"
            );
        }
        let l = Layout::new(3, 0, 3, 3).unwrap();
        assert!(l.byte_offset(0).is_err());
        assert!(l.byte_offset(4).is_err());
    }
    #[test]
    fn refuses_ranges_and_budget_before_io() {
        struct NoIo;
        impl Read for NoIo {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                panic!("unexpected read")
            }
        }
        impl Seek for NoIo {
            fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
                panic!("unexpected seek")
            }
        }
        let l = Layout::new(MAX_WINDOW + 2, 0, 60, 61).unwrap();
        for (start, end, budget) in [
            (0, 1, 10),
            (3, 2, 10),
            (1, MAX_WINDOW + 3, u64::MAX),
            (1, 5, 4),
            (1, MAX_WINDOW + 1, u64::MAX),
        ] {
            assert!(l.read_window(&mut NoIo, start, end, budget).is_err());
        }
    }
    #[test]
    fn truncation_and_wrong_separators_return_no_partial_value() {
        let l = Layout::new(6, 0, 3, 4).unwrap();
        for bytes in [
            b"ACG\nTA".as_slice(),
            b"ACG!TAC".as_slice(),
            b"ACG".as_slice(),
        ] {
            assert!(l.read_window(&mut Cursor::new(bytes), 1, 6, 6).is_err());
        }
        assert_eq!(
            l.read_window(&mut Cursor::new(b"ACG\nTAC"), 1, 6, 6)
                .unwrap(),
            b"ACGTAC"
        );
    }
    #[test]
    fn multi_line_window_uses_one_seek_and_propagates_seek_failure() {
        struct Counted {
            inner: Cursor<Vec<u8>>,
            seeks: usize,
            fail: bool,
        }
        impl Read for Counted {
            fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
                self.inner.read(bytes)
            }
        }
        impl Seek for Counted {
            fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
                self.seeks += 1;
                if self.fail {
                    return Err(io::Error::other("injected seek failure"));
                }
                self.inner.seek(position)
            }
        }
        let l = Layout::new(9, 0, 3, 4).unwrap();
        let mut reader = Counted {
            inner: Cursor::new(b"ACG\nTAC\nGTA".to_vec()),
            seeks: 0,
            fail: false,
        };
        assert_eq!(l.read_window(&mut reader, 2, 8, 7).unwrap(), b"CGTACGT");
        assert_eq!(reader.seeks, 1);
        reader.fail = true;
        assert_eq!(
            l.read_window(&mut reader, 2, 8, 7).unwrap_err().kind(),
            io::ErrorKind::Other
        );
    }
    #[test]
    fn sparse_file_reads_above_four_gib_without_large_allocation() {
        let path = std::env::temp_dir().join(format!("gatkrs-fai-sparse-{}", std::process::id()));
        let mut file = std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_file(&self.0);
            }
        }
        let _cleanup = Cleanup(path);
        let offset = (1_u64 << 32) + 37;
        file.seek(SeekFrom::Start(offset)).unwrap();
        file.write_all(b"ACGT\r\nNRYT\r\nA").unwrap();
        let l = Layout::new(9, offset, 4, 6).unwrap();
        assert_eq!(l.read_window(&mut file, 3, 9, 7).unwrap(), b"GTNRYTA");
        assert_eq!(file.metadata().unwrap().len(), offset + 13);
        file.set_len(offset + 12).unwrap();
        assert!(l.read_window(&mut file, 9, 9, 1).is_err());
        // This sparse transport fixture is NOT a valid full reference or M5 proof.
    }
}
