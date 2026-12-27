//! Bounded BAM reader. No CRAM support; the calling pipeline has its own reader in `calling`.
pub(crate) mod filters;
pub(crate) mod header;
pub(crate) mod index;
mod record;

use crate::{Failure, bgzf::Bgzf};
pub use record::Record;
use std::{collections::HashSet, io::Read};

const HEADER_LIMIT: usize = 8 * 1024 * 1024;

fn int(reader: &mut impl Read) -> Result<i32, Failure> {
    let mut b = [0; 4];
    reader
        .read_exact(&mut b)
        .map_err(|e| format!("truncated BAM integer: {e}"))?;
    Ok(i32::from_le_bytes(b))
}
fn bytes(reader: &mut impl Read, n: usize) -> Result<Vec<u8>, Failure> {
    let mut b = vec![0; n];
    reader
        .read_exact(&mut b)
        .map_err(|e| format!("invalid BAM/BGZF data: {e}"))?;
    Ok(b)
}
#[derive(Clone, Debug)]
pub struct Reference {
    pub name: String,
    pub length: i32,
}
pub struct Bam<R> {
    pub reader: Bgzf<R>,
    pub text: String,
    pub references: Vec<Reference>,
}
impl<R: Read> Bam<R> {
    pub fn new(input: R) -> Result<Self, Failure> {
        let mut reader = Bgzf::new(input);
        if bytes(&mut reader, 4)? != b"BAM\x01" {
            return Err("BGZF payload is not BAM".into());
        }
        let length = int(&mut reader)?;
        if !(0..=HEADER_LIMIT as i32).contains(&length) {
            return Err("BAM text header exceeds supported 8 MiB limit".into());
        }
        let raw = bytes(&mut reader, length as usize)?;
        // The fixed HTSJDK BAM reader expands header bytes directly to chars,
        // unlike its UTF-8 SAM text path. Preserve that observed behavior.
        let text: String = raw.iter().map(|&b| char::from(b)).collect();
        let text = text.trim_end_matches('\0').to_owned();
        if text.contains('\0') {
            return Err("embedded NUL in BAM text header".into());
        }
        let references = dictionary(&mut reader)?;
        check_text_dictionary(&text, &references)?;
        Ok(Self {
            reader,
            text,
            references,
        })
    }
}

/// The binary reference dictionary.
fn dictionary(reader: &mut impl Read) -> Result<Vec<Reference>, Failure> {
    let count = int(reader)?;
    if !(0..=100_000).contains(&count) {
        return Err("BAM reference count exceeds supported limit".into());
    }
    let mut references = Vec::new();
    let mut seen = HashSet::new();
    let mut budget = 0usize;
    for _ in 0..count {
        let n = int(reader)?;
        if n < 2 || n as usize > HEADER_LIMIT {
            return Err("invalid BAM reference name length".into());
        }
        budget = budget
            .checked_add(n as usize + 8)
            .ok_or("BAM dictionary size overflow")?;
        if budget > HEADER_LIMIT {
            return Err("BAM dictionary exceeds 8 MiB limit".into());
        }
        let name = bytes(reader, n as usize)?;
        if name.last() != Some(&0) || name[..name.len() - 1].contains(&0) {
            return Err("invalid BAM reference terminator".into());
        }
        let name = String::from_utf8(name[..name.len() - 1].to_vec())
            .map_err(|_| "BAM reference name is not UTF-8")?;
        if !seen.insert(name.clone()) {
            return Err("duplicate BAM reference".into());
        }
        let length = int(reader)?;
        if length <= 0 {
            return Err("BAM reference length must be positive".into());
        }
        references.push(Reference { name, length });
    }
    Ok(references)
}

/// The `@SQ` lines, if there are any, must repeat the binary dictionary.
fn check_text_dictionary(text: &str, references: &[Reference]) -> Result<(), Failure> {
    let mut text_refs = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("@SQ\t")) {
        let name = line
            .split('\t')
            .find_map(|v| v.strip_prefix("SN:"))
            .ok_or("BAM SQ lacks SN")?;
        let length = line
            .split('\t')
            .find_map(|v| v.strip_prefix("LN:"))
            .and_then(|v| v.parse::<i32>().ok())
            .ok_or("invalid BAM SQ length")?;
        text_refs.push((name, length));
    }
    if !text_refs.is_empty()
        && (text_refs.len() != references.len()
            || text_refs
                .iter()
                .zip(references)
                .any(|((n, l), r)| *n != r.name || *l != r.length))
    {
        return Err("BAM textual and binary dictionaries disagree".into());
    }
    Ok(())
}

impl<R: Read> Bam<R> {
    /// The next read, or `None` at the end of the file.
    pub fn next_record(&mut self) -> Result<Option<Record>, Failure> {
        let mut size = [0; 4];
        if self
            .reader
            .read(&mut size[..1])
            .map_err(|e| e.to_string())?
            == 0
        {
            return Ok(None);
        }
        self.reader
            .read_exact(&mut size[1..])
            .map_err(|e| Failure::malformed(format!("truncated BAM record size: {e}")))?;
        let size = i32::from_le_bytes(size);
        if !(32..=16 * 1024 * 1024).contains(&size) {
            return Err("BAM record must be 32 bytes to 16 MiB".into());
        }
        let data =
            bytes(&mut self.reader, size as usize).map_err(|e| Failure::malformed(e.message))?;
        Record::parse(&data, self.references.len()).map(Some)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write as _;
    fn compressed(raw: &[u8]) -> Vec<u8> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(raw).unwrap();
        let gzip = encoder.finish().unwrap();
        let mut bgzf = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0];
        bgzf.extend_from_slice(&((gzip.len() + 7) as u16).to_le_bytes());
        bgzf.extend_from_slice(&gzip[10..]);
        bgzf
    }
    fn raw() -> Vec<u8> {
        let mut raw = b"BAM\x01\0\0\0\0\0\0\0\0".to_vec();
        let mut record = vec![0; 32];
        record[0..4].copy_from_slice(&(-1i32).to_le_bytes());
        record[4..8].copy_from_slice(&(-1i32).to_le_bytes());
        record[8] = 2;
        record[14] = 4;
        record[16] = 4;
        record[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        record[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        record.extend_from_slice(b"r\0\x12\x48\x1e\x1e\x1e\x1eRGZr\0");
        raw.extend_from_slice(&(record.len() as i32).to_le_bytes());
        raw.extend(record);
        raw
    }
    #[test]
    fn virtual_seeks_cross_blocks_and_normalize_block_end_aliases() {
        let data: Vec<u8> = (0..=255).collect();
        let first = compressed(&data[..100]);
        let address = first.len() as u64;
        let mut encoded = first;
        encoded.extend(compressed(&data[100..]));
        let mut reader = Bgzf::new(std::io::Cursor::new(encoded));
        assert_eq!(reader.seek_virtual(100).unwrap(), address << 16);
        let mut bytes = [0; 8];
        reader.read_exact(&mut bytes).unwrap();
        assert_eq!(&bytes, &data[100..108]);
        reader.seek_virtual((address << 16) | 42).unwrap();
        reader.read_exact(&mut bytes).unwrap();
        assert_eq!(&bytes, &data[142..150]);
        assert!(reader.seek_virtual(65535).is_err());
        assert!(reader.seek_virtual(1 << 16).is_err());
    }

    #[test]
    fn empty_members_cannot_cross_exclusive_query_end() {
        let first = compressed(b"a");
        let mut encoded = first.clone();
        for _ in 0..3 {
            encoded.extend(compressed(b""));
        }
        let end = (encoded.len() as u64) << 16;
        let mut corrupt = compressed(b"b");
        corrupt[18] ^= 255;
        encoded.extend(corrupt);
        let mut reader = Bgzf::new(std::io::Cursor::new(encoded));
        reader.seek_virtual(0).unwrap();
        reader.read_exact(&mut [0u8; 1]).unwrap();
        assert_eq!(reader.virtual_position(), (first.len() as u64) << 16);
        assert!(!reader.prepare_record(end).unwrap());
        assert_eq!(reader.virtual_position(), end);
        assert!(reader.prepare_record(u64::MAX).is_err());
    }

    #[test]
    fn paired_adapter_boundaries_use_one_based_reference_coordinates() {
        let encoded = compressed(&raw());
        let mut bam = Bam::new(encoded.as_slice()).unwrap();
        let mut read = bam.next_record().unwrap().unwrap();
        read.reference = 0;
        read.position = 10;
        read.mate_reference = 0;
        read.mate_position = 11;
        read.reference_length = 4;
        read.fragment_length = 2;
        read.flags = 1 | 32;
        assert!(!read.inside_adapter(11));
        assert!(!read.inside_adapter(12));
        assert!(read.inside_adapter(13));
        read.flags = 1 | 16;
        read.mate_position = 12;
        read.fragment_length = -2;
        assert!(read.inside_adapter(12));
        assert!(!read.inside_adapter(13));
        read.flags |= 8;
        assert!(!read.inside_adapter(12));
        read.flags = 1 | 32;
        read.fragment_length = 101;
        assert!(!read.inside_adapter(200));
    }

    #[test]
    fn every_truncated_payload_boundary_is_rejected_except_complete_header() {
        let raw = raw();
        for end in 0..raw.len() {
            let encoded = compressed(&raw[..end]);
            if let Ok(mut bam) = Bam::new(encoded.as_slice()) {
                if end == 12 {
                    assert!(bam.next_record().unwrap().is_none());
                } else {
                    assert!(bam.next_record().is_err(), "accepted truncation at {end}");
                }
            }
        }
        let encoded = compressed(&raw);
        let mut bam = Bam::new(encoded.as_slice()).unwrap();
        assert!(
            bam.next_record()
                .unwrap()
                .unwrap()
                .well_formed(&bam.references)
        );
        assert!(bam.next_record().unwrap().is_none());
    }
    #[test]
    fn one_byte_bgzf_members_and_embedded_empty_blocks_preserve_record() {
        let mut encoded = Vec::new();
        for byte in raw() {
            encoded.extend(compressed(&[]));
            encoded.extend(compressed(&[byte]));
        }
        let mut bam = Bam::new(encoded.as_slice()).unwrap();
        assert!(
            bam.next_record()
                .unwrap()
                .unwrap()
                .well_formed(&bam.references)
        );
        assert!(bam.next_record().unwrap().is_none());
    }
}
