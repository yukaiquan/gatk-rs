//! One read of a BAM file.
use super::Reference;
use crate::Failure;
use std::collections::HashSet;

/// Fields needed for the pinned default well-formed-read filter. The full record
/// layout and auxiliary payload are validated even when the record is filtered.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    pub reference: i32,
    pub position: i32,
    pub flags: u16,
    pub mapping_quality: u8,
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
    pub cigar: Vec<(u32, u8)>,
    pub read_group: Option<Vec<u8>>,
    pub mate_reference: i32,
    pub mate_position: i32,
    pub fragment_length: i32,
    pub(super) reference_length: u64,
    sequence_length: usize,
    cigar_read_length: u64,
    has_skip: bool,
    has_qualities: bool,
}
impl Record {
    /// Decode the bytes of a record after its size.
    pub(super) fn parse(data: &[u8], references: usize) -> Result<Self, Failure> {
        let signed =
            |offset| i32::from_le_bytes(data[offset..offset + 4].try_into().expect("bounded core"));
        let (reference, position) = (signed(0), signed(4));
        let (mate_reference, mate_position) = (signed(20), signed(24));
        if [reference, mate_reference]
            .iter()
            .any(|&r| r < -1 || r >= references as i32)
            || position < -1
            || mate_position < -1
        {
            return Err(Failure::malformed("invalid BAM reference ID or coordinate"));
        }
        let name_length = usize::from(data[8]);
        let cigar_count = usize::from(u16::from_le_bytes([data[12], data[13]]));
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
        check_name(&data[32..cigar_start])?;
        let cigar = Cigar::parse(&data[cigar_start..sequence_start])?;
        if cigar.reference_length > i32::MAX as u64
            || i64::from(position) + cigar.reference_length as i64 > i64::from(i32::MAX)
        {
            return Err("BAM alignment end exceeds signed coordinate range".into());
        }
        let qualities = &data[quality_start..auxiliary_start];
        let missing = qualities.first() == Some(&255);
        if qualities
            .iter()
            .any(|&q| if missing { q != 255 } else { q > 93 })
        {
            return Err("unsupported BAM quality values".into());
        }
        let read_group = read_group(&data[auxiliary_start..])?;
        let bases = (0..sequence_length)
            .map(|i| {
                let packed = data[sequence_start + i / 2];
                let code = if i % 2 == 0 { packed >> 4 } else { packed & 15 };
                b"=ACMGRSVTWYHKDBN"[code as usize]
            })
            .collect();
        Ok(Self {
            reference,
            position,
            flags: u16::from_le_bytes([data[14], data[15]]),
            mapping_quality: data[9],
            bases,
            qualities: qualities.to_vec(),
            cigar: cigar.operations,
            read_group,
            mate_reference,
            mate_position,
            fragment_length: signed(28),
            reference_length: cigar.reference_length,
            sequence_length,
            cigar_read_length: cigar.read_length,
            has_skip: cigar.has_skip,
            has_qualities: !missing,
        })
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
            && self.read_group.is_some()
            && self.has_qualities
            && self.sequence_length > 0
            && (unmapped || self.cigar_read_length == self.sequence_length as u64)
            && !self.has_skip
    }
}

/// A NUL-terminated name of printable characters.
fn check_name(name: &[u8]) -> Result<(), Failure> {
    match name.split_last() {
        Some((0, name)) if name.iter().all(|b| (33..=126).contains(b)) => Ok(()),
        _ => Err("unsupported BAM read name".into()),
    }
}

#[derive(Default)]
struct Cigar {
    /// Length and operation code of each element.
    operations: Vec<(u32, u8)>,
    read_length: u64,
    reference_length: u64,
    has_skip: bool,
}

impl Cigar {
    fn parse(data: &[u8]) -> Result<Self, Failure> {
        let mut cigar = Self::default();
        for word in data.as_chunks::<4>().0 {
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
                cigar.read_length += length;
            }
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                cigar.reference_length += length;
            }
            cigar.has_skip |= op == 3;
            cigar.operations.push((length as u32, op as u8));
        }
        Ok(cigar)
    }
}

/// Check every auxiliary tag and return the read group, if there is one.
fn read_group(data: &[u8]) -> Result<Option<Vec<u8>>, Failure> {
    let mut at = 0;
    let mut tags = HashSet::new();
    let mut read_group = None;
    while at < data.len() {
        if data.len() - at < 3 {
            return Err("truncated BAM auxiliary tag".into());
        }
        let tag = [data[at], data[at + 1]];
        let kind = data[at + 2];
        at += 3;
        if !tag[0].is_ascii_alphabetic() || !tag[1].is_ascii_alphanumeric() || !tags.insert(tag) {
            return Err("invalid or duplicate BAM auxiliary tag".into());
        }
        if tag == *b"CG" {
            return Err("BAM long-CIGAR CG tag is not supported".into());
        }
        if tag == *b"RG" && kind != b'Z' {
            return Err("BAM RG must be a string".into());
        }
        let length = value_length(kind, &data[at..])?;
        let end = at
            .checked_add(length)
            .filter(|&n| n <= data.len())
            .ok_or("truncated BAM auxiliary value")?;
        if tag == *b"RG" {
            read_group = Some(data[at..end - 1].to_vec());
        }
        at = end;
    }
    Ok(read_group)
}

/// The size in bytes of the auxiliary value that `data` starts with.
fn value_length(kind: u8, data: &[u8]) -> Result<usize, Failure> {
    let number = |kind| match kind {
        b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        _ => None,
    };
    match kind {
        b'A' => Ok(1),
        b'Z' | b'H' => {
            let n = data
                .iter()
                .position(|&b| b == 0)
                .ok_or("unterminated BAM auxiliary string")?;
            if kind == b'H' && (n % 2 != 0 || !data[..n].iter().all(u8::is_ascii_hexdigit)) {
                return Err("invalid BAM hex tag".into());
            }
            Ok(n + 1)
        }
        b'B' => {
            if data.len() < 5 {
                return Err("truncated BAM auxiliary array".into());
            }
            let width = number(data[0]).ok_or("unsupported BAM array type")?;
            let count = i32::from_le_bytes(data[1..5].try_into().expect("bounded count"));
            let count = usize::try_from(count).map_err(|_| "negative BAM array count")?;
            let length = count.checked_mul(width).and_then(|n| n.checked_add(5));
            Ok(length.ok_or("BAM array size overflow")?)
        }
        _ => Ok(number(kind).ok_or("unsupported BAM auxiliary type")?),
    }
}
