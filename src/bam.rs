//! Bounded BAM reader with BGZF virtual seeking. No CRAM support.
use crate::Failure;
use std::{
    collections::HashSet,
    io::{self, Read, Seek, SeekFrom},
};
const HEADER_LIMIT: usize = 8 * 1024 * 1024;
fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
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
#[derive(Debug)]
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
        let count = int(&mut reader)?;
        if !(0..=100_000).contains(&count) {
            return Err("BAM reference count exceeds supported limit".into());
        }
        let mut references = Vec::new();
        let mut seen = HashSet::new();
        let mut budget = 0usize;
        for _ in 0..count {
            let n = int(&mut reader)?;
            if n < 2 || n as usize > HEADER_LIMIT {
                return Err("invalid BAM reference name length".into());
            }
            budget = budget
                .checked_add(n as usize + 8)
                .ok_or("BAM dictionary size overflow")?;
            if budget > HEADER_LIMIT {
                return Err("BAM dictionary exceeds 8 MiB limit".into());
            }
            let name = bytes(&mut reader, n as usize)?;
            if name.last() != Some(&0) || name[..name.len() - 1].contains(&0) {
                return Err("invalid BAM reference terminator".into());
            }
            let name = String::from_utf8(name[..name.len() - 1].to_vec())
                .map_err(|_| "BAM reference name is not UTF-8")?;
            if !seen.insert(name.clone()) {
                return Err("duplicate BAM reference".into());
            }
            let length = int(&mut reader)?;
            if length <= 0 {
                return Err("BAM reference length must be positive".into());
            }
            references.push(Reference { name, length });
        }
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
                    .zip(&references)
                    .any(|((n, l), r)| *n != r.name || *l != r.length))
        {
            return Err("BAM textual and binary dictionaries disagree".into());
        }
        Ok(Self {
            reader,
            text,
            references,
        })
    }
}

/// Fields needed for the pinned default well-formed-read filter. The full record
/// layout and auxiliary payload are validated even when the record is filtered.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    #[allow(dead_code)]
    pub read_name: Vec<u8>,
    pub reference: i32,
    pub position: i32,
    pub flags: u16,
    pub mapping_quality: u8,
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
    pub cigar: Vec<(u32, u8)>,
    pub read_group: Option<Vec<u8>>,
    /// Used by the experimental caller bridge; counting/pileup need not inspect it.
    #[allow(dead_code)]
    pub has_indel_quality_tags: bool,
    pub mate_reference: i32,
    pub mate_position: i32,
    pub fragment_length: i32,
    reference_length: u64,
    sequence_length: usize,
    cigar_read_length: u64,
    has_skip: bool,
    has_qualities: bool,
    has_read_group: bool,
}
impl Record {
    /// Refresh cached layout after a caller has replaced validated CIGAR/bases.
    #[allow(dead_code)]
    pub fn refresh_clipped_layout(&mut self) {
        self.reference_length = self
            .cigar
            .iter()
            .filter(|(_, op)| matches!(op, 0 | 2 | 3 | 7 | 8))
            .map(|(n, _)| u64::from(*n))
            .sum();
        self.cigar_read_length = self
            .cigar
            .iter()
            .filter(|(_, op)| matches!(op, 0 | 1 | 4 | 7 | 8))
            .map(|(n, _)| u64::from(*n))
            .sum();
        self.sequence_length = self.bases.len();
        self.has_skip = self.cigar.iter().any(|(_, op)| *op == 3);
    }
    pub fn alignment_end(&self) -> i32 {
        // HTSJDK treats zero reference-consuming CIGARs as a one-base span.
        (i64::from(self.position) + self.reference_length.max(1) as i64) as i32
    }

    pub fn inside_adapter(&self, position: i64) -> bool {
        let reverse = self.flags & 16 != 0;
        if self.fragment_length == 0
            || self.fragment_length > 100
            || self.flags & 1 == 0
            || self.flags & 12 != 0
            || self.reference < 0
            || self.position < 0
            || self.mate_reference < 0
            || self.mate_position < 0
            || reverse == (self.flags & 32 != 0)
        {
            return false;
        }
        let start = i64::from(self.position) + 1;
        let mate_start = i64::from(self.mate_position) + 1;
        if reverse {
            let end = start + self.reference_length as i64 - 1;
            end > mate_start && position < mate_start
        } else {
            start <= mate_start + i64::from(self.fragment_length)
                && position >= start + i64::from(self.fragment_length).abs()
        }
    }

    pub fn well_formed(&self, references: &[Reference]) -> bool {
        let unmapped = self.flags & 4 != 0 || self.reference == -1 || self.position == -1;
        (unmapped || self.position < references[self.reference as usize].length)
            && self.has_read_group
            && self.has_qualities
            && self.sequence_length > 0
            && (unmapped || self.cigar_read_length == self.sequence_length as u64)
            && !self.has_skip
    }
}
impl<R: Read> Bam<R> {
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
        let signed =
            |offset| i32::from_le_bytes(data[offset..offset + 4].try_into().expect("bounded core"));
        let reference = signed(0);
        let position = signed(4);
        let mate = signed(20);
        let mate_position = signed(24);
        if [reference, mate]
            .iter()
            .any(|&r| r < -1 || r >= self.references.len() as i32)
            || position < -1
            || mate_position < -1
        {
            return Err(Failure::malformed("invalid BAM reference ID or coordinate"));
        }
        let name_length = usize::from(data[8]);
        let cigar_count = usize::from(u16::from_le_bytes([data[12], data[13]]));
        let flags = u16::from_le_bytes([data[14], data[15]]);
        let sequence_length = signed(16);
        if sequence_length < 0 || name_length < 2 {
            return Err("invalid BAM read name or sequence length".into());
        }
        let sequence_length = sequence_length as usize;
        let cigar_start = 32 + name_length;
        let sequence_start = cigar_start + 4 * cigar_count;
        let quality_start = sequence_start + sequence_length.div_ceil(2);
        let auxiliary_start = quality_start + sequence_length;
        if auxiliary_start > data.len() {
            return Err("BAM variable fields exceed record length".into());
        }
        let name = &data[32..cigar_start];
        if name.last() != Some(&0)
            || name[..name.len() - 1]
                .iter()
                .any(|b| !(33..=126).contains(b))
        {
            return Err("unsupported BAM read name".into());
        }
        let mut cigar_read_length = 0u64;
        let mut reference_length = 0u64;
        let mut has_skip = false;
        let mut cigar = Vec::new();
        for word in data[cigar_start..sequence_start].as_chunks::<4>().0 {
            let word = u32::from_le_bytes(*word);
            let op = word & 15;
            let length = u64::from(word >> 4);
            if op > 8 {
                return Err(Failure::malformed("invalid BAM CIGAR operation"));
            }
            if length == 0 {
                return Err("zero-length BAM CIGAR operation is unsupported".into());
            }
            if matches!(op, 0 | 1 | 4 | 7 | 8) {
                cigar_read_length += length;
            }
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                reference_length += length;
            }
            has_skip |= op == 3;
            cigar.push((length as u32, op as u8));
        }
        if reference_length > i32::MAX as u64
            || i64::from(position) + reference_length as i64 > i64::from(i32::MAX)
        {
            return Err("BAM alignment end exceeds signed coordinate range".into());
        }
        let quality = &data[quality_start..auxiliary_start];
        let missing = quality.first() == Some(&255);
        if quality
            .iter()
            .any(|&q| if missing { q != 255 } else { q > 93 })
        {
            return Err("unsupported BAM quality values".into());
        }
        let mut at = auxiliary_start;
        let mut tags = HashSet::new();
        let mut has_read_group = false;
        let mut read_group = None;
        while at < data.len() {
            if data.len() - at < 3 {
                return Err("truncated BAM auxiliary tag".into());
            }
            let tag = [data[at], data[at + 1]];
            let kind = data[at + 2];
            at += 3;
            if !tag[0].is_ascii_alphabetic() || !tag[1].is_ascii_alphanumeric() || !tags.insert(tag)
            {
                return Err("invalid or duplicate BAM auxiliary tag".into());
            }
            if tag == *b"CG" {
                return Err("BAM long-CIGAR CG tag is not supported".into());
            }
            if tag == *b"RG" && kind != b'Z' {
                return Err("BAM RG must be a string".into());
            }
            let length = match kind {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                b'Z' | b'H' => {
                    let n = data[at..]
                        .iter()
                        .position(|&b| b == 0)
                        .ok_or("unterminated BAM auxiliary string")?;
                    if kind == b'H'
                        && (n % 2 != 0 || !data[at..at + n].iter().all(u8::is_ascii_hexdigit))
                    {
                        return Err("invalid BAM hex tag".into());
                    }
                    if tag == *b"RG" {
                        has_read_group = true;
                        read_group = Some(data[at..at + n].to_vec());
                    }
                    n + 1
                }
                b'B' => {
                    if data.len() - at < 5 {
                        return Err("truncated BAM auxiliary array".into());
                    }
                    let width = match data[at] {
                        b'c' | b'C' => 1,
                        b's' | b'S' => 2,
                        b'i' | b'I' | b'f' => 4,
                        _ => return Err("unsupported BAM array type".into()),
                    };
                    let count =
                        i32::from_le_bytes(data[at + 1..at + 5].try_into().expect("bounded count"));
                    if count < 0 {
                        return Err("negative BAM array count".into());
                    }
                    (count as usize)
                        .checked_mul(width)
                        .and_then(|n| n.checked_add(5))
                        .ok_or("BAM array size overflow")?
                }
                _ => return Err("unsupported BAM auxiliary type".into()),
            };
            at = at
                .checked_add(length)
                .filter(|&n| n <= data.len())
                .ok_or("truncated BAM auxiliary value")?;
        }
        let bases = (0..sequence_length)
            .map(|i| {
                let packed = data[sequence_start + i / 2];
                let code = if i % 2 == 0 { packed >> 4 } else { packed & 15 };
                b"=ACMGRSVTWYHKDBN"[code as usize]
            })
            .collect();
        Ok(Some(Record {
            read_name: name[..name.len() - 1].to_vec(),
            bases,
            qualities: quality.to_vec(),
            cigar,
            read_group,
            has_indel_quality_tags: tags.contains(b"BI") || tags.contains(b"BD"),
            mate_reference: mate,
            mate_position,
            fragment_length: signed(28),
            reference_length,

            reference,
            position,
            flags,
            mapping_quality: data[9],
            sequence_length,
            cigar_read_length,
            has_skip,
            has_qualities: !missing,
            has_read_group,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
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
    fn clipped_layout_refreshes_cached_end_and_read_length() {
        let encoded = compressed(&raw());
        let mut bam = Bam::new(encoded.as_slice()).unwrap();
        let mut r = bam.next_record().unwrap().unwrap();
        r.reference = 0;
        r.flags = 0;
        r.position = 11;
        r.reference_length = 4;
        r.cigar = vec![(1, 5), (3, 0)];
        r.bases.truncate(3);
        r.qualities.truncate(3);
        r.refresh_clipped_layout();
        assert_eq!(r.alignment_end(), 14);
        assert!(r.well_formed(&[Reference {
            name: "syn".to_owned(),
            length: 100
        }]));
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
