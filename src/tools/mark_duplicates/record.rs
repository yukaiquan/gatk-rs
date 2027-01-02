//! One BAM record: the fields MarkDuplicates reads, and the record HTSJDK
//! writes back.
//!
//! HTSJDK decodes the optional fields into a list sorted by tag, keeping the
//! last of any repeated tag, and writes integers in the smallest type that
//! holds them. Because MarkDuplicates removes the `DT` tag from every read,
//! every record it writes is encoded again this way.
use crate::Failure;

const MATCH: u8 = 0;
const SOFT_CLIP: u8 = 4;
const HARD_CLIP: u8 = 5;
const SKIP: u8 = 3;
/// The largest number of CIGAR operations a BAM record holds; longer ones go
/// in the `CG` tag.
const MAX_CIGAR_OPERATORS: usize = 0xffff;
/// References longer than this have bin 0 in HTSJDK's records.
pub(super) const BIN_SPAN: i64 = 1 << 29;

pub(super) const FLAG_PAIRED: u16 = 0x1;
pub(super) const FLAG_UNMAPPED: u16 = 0x4;
pub(super) const FLAG_MATE_UNMAPPED: u16 = 0x8;
pub(super) const FLAG_REVERSE: u16 = 0x10;
pub(super) const FLAG_FIRST: u16 = 0x40;
pub(super) const FLAG_SECONDARY: u16 = 0x100;
pub(super) const FLAG_QC_FAIL: u16 = 0x200;
pub(super) const FLAG_DUPLICATE: u16 = 0x400;
pub(super) const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// The tag `XY` as HTSJDK's short: second character in the high byte.
pub(super) const fn tag(name: &[u8; 2]) -> i16 {
    ((name[1] as u16) << 8 | name[0] as u16) as i16
}

pub(super) const TAG_RG: i16 = tag(b"RG");
pub(super) const TAG_PG: i16 = tag(b"PG");
pub(super) const TAG_DT: i16 = tag(b"DT");
pub(super) const TAG_DI: i16 = tag(b"DI");
pub(super) const TAG_DS: i16 = tag(b"DS");
const TAG_CG: i16 = tag(b"CG");

fn int(data: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(data[at..at + 4].try_into().expect("checked length"))
}

fn malformed(why: &str) -> Failure {
    Failure::malformed(format!("invalid BAM record: {why}"))
}

/// A decoded record, borrowing the bytes after its length.
pub(super) struct Record<'a> {
    pub data: &'a [u8],
    name_end: usize,
    cigar_end: usize,
    sequence_end: usize,
    quality_end: usize,
    /// The CIGAR from the `CG` tag, when the record holds the placeholder.
    long_cigar: Option<Vec<u32>>,
}

/// The read group and program of a record, as [`Record::group_and_program`]
/// gives them.
type GroupAndProgram<'a> = (Option<&'a [u8]>, Option<&'a [u8]>);

impl<'a> Record<'a> {
    pub(super) fn parse(data: &'a [u8]) -> Result<Self, Failure> {
        if data.len() < 32 {
            return Err(malformed("shorter than 32 bytes"));
        }
        let name_length = usize::from(data[8]);
        let operations = usize::from(u16::from_le_bytes([data[12], data[13]]));
        let length = int(data, 16);
        if length < 0 {
            return Err(malformed("negative sequence length"));
        }
        let length = length as usize;
        let name_end = 32 + name_length;
        let cigar_end = name_end + 4 * operations;
        let sequence_end = cigar_end + length.div_ceil(2);
        let quality_end = sequence_end + length;
        if name_length == 0 || quality_end > data.len() || data[name_end - 1] != 0 {
            return Err(malformed("fields do not fit the record"));
        }
        if data[name_end..cigar_end]
            .as_chunks::<4>()
            .0
            .iter()
            .any(|c| c[0] & 15 > 8)
        {
            return Err(malformed("unknown CIGAR operation"));
        }
        let mut record = Self {
            data,
            name_end,
            cigar_end,
            sequence_end,
            quality_end,
            long_cigar: None,
        };
        if operations == 2 {
            let ops = [record.op(0), record.op(1)];
            if ops[1] & 15 == SKIP as u32
                && ops[0] & 15 == SOFT_CLIP as u32
                && ((ops[0] >> 4) as usize == length || length == 0)
            {
                record.long_cigar = record.cg_tag()?;
            }
        }
        Ok(record)
    }

    fn op(&self, i: usize) -> u32 {
        let at = self.name_end + 4 * i;
        u32::from_le_bytes(self.data[at..at + 4].try_into().expect("checked"))
    }

    pub(super) fn reference(&self) -> i32 {
        int(self.data, 0)
    }
    /// 0-based start, -1 for none.
    pub(super) fn position(&self) -> i32 {
        int(self.data, 4)
    }
    pub(super) fn flags(&self) -> u16 {
        u16::from_le_bytes([self.data[14], self.data[15]])
    }
    pub(super) fn mate_reference(&self) -> i32 {
        int(self.data, 20)
    }
    /// 0-based start of the mate, -1 for none.
    pub(super) fn mate_position(&self) -> i32 {
        int(self.data, 24)
    }
    pub(super) fn template_length(&self) -> i32 {
        int(self.data, 28)
    }
    pub(super) fn mapping_quality(&self) -> u8 {
        self.data[9]
    }
    pub(super) fn name(&self) -> &'a [u8] {
        &self.data[32..self.name_end - 1]
    }
    pub(super) fn sequence_length(&self) -> usize {
        self.quality_end - self.sequence_end
    }
    /// The bases, decoded.
    pub(super) fn bases(&self) -> Vec<u8> {
        let packed = &self.data[self.cigar_end..self.sequence_end];
        (0..self.sequence_length())
            .map(|i| {
                let code = if i % 2 == 0 {
                    packed[i / 2] >> 4
                } else {
                    packed[i / 2] & 15
                };
                b"=ACMGRSVTWYHKDBN"[usize::from(code)]
            })
            .collect()
    }
    fn qualities(&self) -> &'a [u8] {
        &self.data[self.sequence_end..self.quality_end]
    }
    pub(super) fn aux(&self) -> &'a [u8] {
        &self.data[self.quality_end..]
    }

    /// The CIGAR as HTSJDK sees it: from `CG` for a long one.
    pub(super) fn cigar(&self) -> Vec<u32> {
        match &self.long_cigar {
            Some(cigar) => cigar.clone(),
            None => (0..(self.cigar_end - self.name_end) / 4)
                .map(|i| self.op(i))
                .collect(),
        }
    }

    fn for_cigar(&self, mut visit: impl FnMut(u32)) {
        match &self.long_cigar {
            Some(cigar) => cigar.iter().for_each(|&c| visit(c)),
            None => (0..(self.cigar_end - self.name_end) / 4).for_each(|i| visit(self.op(i))),
        }
    }

    /// Bases of the reference the alignment covers.
    pub(super) fn reference_length(&self) -> i64 {
        let mut total = 0i64;
        self.for_cigar(|c| {
            if matches!(c & 15, 0 | 2 | 3 | 7 | 8) {
                total += i64::from(c >> 4);
            }
        });
        total
    }

    /// `getUnclippedStart` (1-based).
    pub(super) fn unclipped_start(&self) -> i32 {
        let mut start = self.position().wrapping_add(1);
        for i in 0..self.operations() {
            let c = self.operation(i);
            if matches!((c & 15) as u8, SOFT_CLIP | HARD_CLIP) {
                start = start.wrapping_sub((c >> 4) as i32);
            } else {
                break;
            }
        }
        start
    }

    pub(super) fn operations(&self) -> usize {
        match &self.long_cigar {
            Some(cigar) => cigar.len(),
            None => (self.cigar_end - self.name_end) / 4,
        }
    }

    pub(super) fn operation(&self, i: usize) -> u32 {
        match &self.long_cigar {
            Some(cigar) => cigar[i],
            None => self.op(i),
        }
    }

    /// `getUnclippedEnd` (1-based).
    pub(super) fn unclipped_end(&self) -> i32 {
        let mut end = (i64::from(self.position()) + self.reference_length()) as i32;
        for i in (0..self.operations()).rev() {
            let c = self.operation(i);
            if matches!((c & 15) as u8, SOFT_CLIP | HARD_CLIP) {
                end = end.wrapping_add((c >> 4) as i32);
            } else {
                break;
            }
        }
        end
    }

    /// `DuplicateScoringStrategy.computeDuplicateScore` for the sum of base
    /// qualities of at least 15.
    pub(super) fn quality_score(&self) -> i16 {
        let qualities = self.qualities();
        let sum: i32 = if qualities.first() == Some(&0xff) {
            0
        } else {
            qualities
                .iter()
                .map(|&q| q as i8 as i32)
                .filter(|&q| q >= 15)
                .fold(0i32, i32::wrapping_add)
        };
        let score = sum.min(i32::from(i16::MAX / 2)) as i16;
        self.discount(score)
    }

    /// The same for the reference length of the alignment.
    pub(super) fn length_score(&self) -> i16 {
        let mut score = 0i16;
        if self.flags() & FLAG_UNMAPPED == 0 {
            score = self.reference_length().min(i64::from(i16::MAX / 2)) as i16;
        }
        self.discount(score)
    }

    /// The same for `RANDOM`: from a hash of the read name.
    pub(super) fn random_score(&self) -> i16 {
        let hash = murmur3_chars(self.name(), 1);
        let score = ((hash & 0x3fff) as i16).wrapping_sub(i16::MIN / 4);
        self.discount(score)
    }

    fn discount(&self, score: i16) -> i16 {
        if self.flags() & FLAG_QC_FAIL != 0 {
            score.wrapping_add(i16::MIN / 2)
        } else {
            score
        }
    }

    /// The `Z` values of the last `RG` and the last `PG` tag.
    pub(super) fn group_and_program(&self) -> Result<GroupAndProgram<'a>, Failure> {
        let (mut group, mut program) = (None, None);
        for field in Fields::new(self.aux()) {
            let field = field?;
            if field.tag == TAG_RG {
                group = Some(field);
            } else if field.tag == TAG_PG {
                program = Some(field);
            }
        }
        let text = |f: Option<Field<'a>>| -> Result<Option<&'a [u8]>, Failure> {
            match f {
                None => Ok(None),
                Some(f) if f.kind == b'Z' => Ok(Some(&f.value[..f.value.len() - 1])),
                Some(f) => Err(Failure::from(format!(
                    "read {}: tag {} is not a string",
                    String::from_utf8_lossy(self.name()),
                    tag_name(f.tag)
                ))),
            }
        };
        Ok((text(group)?, text(program)?))
    }

    fn cg_tag(&self) -> Result<Option<Vec<u32>>, Failure> {
        let mut found = None;
        for field in Fields::new(self.aux()) {
            let field = field?;
            if field.tag == TAG_CG {
                found = Some(field);
            }
        }
        let Some(f) = found else { return Ok(None) };
        if f.kind != b'B' || !matches!(f.value[0], b'I' | b'i') {
            return Err(malformed("CG tag is not an integer array"));
        }
        let cigar: Vec<u32> = f.value[5..]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect();
        if cigar.len() <= MAX_CIGAR_OPERATORS || cigar.iter().any(|c| c & 15 > 8) {
            return Err(malformed(
                "CG tag of a record holds a short or invalid CIGAR",
            ));
        }
        Ok(Some(cigar))
    }
}

pub(super) fn tag_name(tag: i16) -> String {
    let t = tag as u16;
    String::from_utf8_lossy(&[(t & 0xff) as u8, (t >> 8) as u8]).into_owned()
}

/// One optional field: tag, type and the encoded value.
#[derive(Clone)]
pub(super) struct Field<'a> {
    pub tag: i16,
    pub kind: u8,
    pub value: &'a [u8],
}

impl Field<'_> {
    /// The value, if it is a whole number.
    pub(super) fn integer(&self) -> Option<i64> {
        let v = self.value;
        Some(match self.kind {
            b'c' => i64::from(v[0] as i8),
            b'C' => i64::from(v[0]),
            b's' => i64::from(i16::from_le_bytes([v[0], v[1]])),
            b'S' => i64::from(u16::from_le_bytes([v[0], v[1]])),
            b'i' => i64::from(i32::from_le_bytes(v.try_into().ok()?)),
            b'I' => i64::from(u32::from_le_bytes(v.try_into().ok()?)),
            _ => return None,
        })
    }
}

/// The optional fields in file order.
pub(super) struct Fields<'a> {
    rest: &'a [u8],
}

impl<'a> Fields<'a> {
    pub(super) fn new(aux: &'a [u8]) -> Self {
        Self { rest: aux }
    }
}

impl<'a> Iterator for Fields<'a> {
    type Item = Result<Field<'a>, Failure>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.rest.is_empty() {
            return None;
        }
        let rest = self.rest;
        let fail = |why: &str| {
            Some(Err(Failure::malformed(format!(
                "invalid optional field in a BAM record: {why}"
            ))))
        };
        if rest.len() < 3 {
            self.rest = &[];
            return fail("truncated");
        }
        let tag = i16::from_le_bytes([rest[0], rest[1]]);
        let kind = rest[2];
        let body = &rest[3..];
        let size = match kind {
            b'A' | b'c' | b'C' => Some(1),
            b's' | b'S' => Some(2),
            b'i' | b'I' | b'f' => Some(4),
            b'Z' | b'H' => body.iter().position(|&b| b == 0).map(|n| n + 1),
            b'B' => {
                if body.len() < 5 {
                    None
                } else {
                    let count = u32::from_le_bytes(body[1..5].try_into().expect("4")) as usize;
                    let width = match body[0] {
                        b'c' | b'C' => Some(1),
                        b's' | b'S' => Some(2),
                        b'i' | b'I' | b'f' | b'F' => Some(4),
                        _ => None,
                    };
                    width.and_then(|w| count.checked_mul(w)).map(|n| n + 5)
                }
            }
            _ => None,
        };
        match size {
            Some(n) if n <= body.len() => {
                self.rest = &body[n..];
                Some(Ok(Field {
                    tag,
                    kind,
                    value: &body[..n],
                }))
            }
            _ => {
                self.rest = &[];
                fail("unknown type or truncated value")
            }
        }
    }
}

/// A value MarkDuplicates sets on a record.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Value {
    Integer(i64),
    /// A `Z` string, with its NUL.
    Text(Vec<u8>),
    /// `B` array: element type and the elements' bytes.
    Array(u8, Vec<u8>),
}

impl Value {
    pub(super) fn text(text: &[u8]) -> Self {
        let mut v = text.to_vec();
        v.push(0);
        Value::Text(v)
    }
}

/// `BinaryTagCodec.getIntegerType` and the value in that type.
fn write_integer(n: i64, out: &mut Vec<u8>) {
    if n > i64::from(i32::MAX) {
        out.push(b'I');
        out.extend_from_slice(&(n as u32).to_le_bytes());
    } else if n > 0xffff {
        out.push(b'i');
        out.extend_from_slice(&(n as i32).to_le_bytes());
    } else if n > 0x7fff {
        out.push(b'S');
        out.extend_from_slice(&(n as u16).to_le_bytes());
    } else if n > 0xff {
        out.push(b's');
        out.extend_from_slice(&(n as i16).to_le_bytes());
    } else if n > 0x7f {
        out.push(b'C');
        out.push(n as u8);
    } else if n >= -128 {
        out.push(b'c');
        out.push(n as i8 as u8);
    } else if n >= -32768 {
        out.push(b's');
        out.extend_from_slice(&(n as i16).to_le_bytes());
    } else {
        out.push(b'i');
        out.extend_from_slice(&(n as i32).to_le_bytes());
    }
}

fn write_array(kind: u8, bytes: &[u8], out: &mut Vec<u8>) {
    out.push(b'B');
    out.push(kind);
    let width = match kind {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        _ => 4,
    };
    out.extend_from_slice(&((bytes.len() / width) as u32).to_le_bytes());
    out.extend_from_slice(bytes);
}

impl Value {
    fn write(&self, out: &mut Vec<u8>) {
        match self {
            Value::Integer(n) => write_integer(*n, out),
            Value::Text(bytes) => {
                out.push(b'Z');
                out.extend_from_slice(bytes);
            }
            Value::Array(kind, bytes) => write_array(*kind, bytes, out),
        }
    }
}

impl Field<'_> {
    /// The field as HTSJDK writes it back after reading it.
    fn write(&self, out: &mut Vec<u8>) -> Result<(), Failure> {
        let v = self.value;
        match self.kind {
            b'c' => write_integer(i64::from(v[0] as i8), out),
            b'C' => write_integer(i64::from(v[0]), out),
            b's' => write_integer(i64::from(i16::from_le_bytes([v[0], v[1]])), out),
            b'S' => write_integer(i64::from(u16::from_le_bytes([v[0], v[1]])), out),
            b'i' => write_integer(i64::from(int(v, 0)), out),
            b'I' => write_integer(
                i64::from(u32::from_le_bytes(v[..4].try_into().expect("4"))),
                out,
            ),
            b'H' => {
                // Read as bytes and written as a signed byte array.
                let hex = &v[..v.len() - 1];
                if !hex.len().is_multiple_of(2) {
                    return Err(malformed("H tag with an odd number of digits"));
                }
                let digit = |c: u8| (c as char).to_digit(16).map(|d| d as u8);
                let mut bytes = Vec::with_capacity(hex.len() / 2);
                for pair in hex.as_chunks::<2>().0 {
                    match (digit(pair[0]), digit(pair[1])) {
                        (Some(a), Some(b)) => bytes.push(a << 4 | b),
                        _ => return Err(malformed("H tag with a character that is not hex")),
                    }
                }
                write_array(b'c', &bytes, out);
            }
            b'B' => {
                out.push(b'B');
                out.push(if v[0] == b'F' { b'f' } else { v[0] });
                out.extend_from_slice(&v[1..]);
            }
            kind => {
                out.push(kind);
                out.extend_from_slice(v);
            }
        }
        Ok(())
    }
}

/// An optional field as read, or a value set on the record.
#[derive(Clone)]
pub(super) enum Entry<'a> {
    Read(Field<'a>),
    Set(Value),
}

/// The optional fields as HTSJDK keeps them: sorted by tag, one per tag.
pub(super) struct Tags<'a>(pub Vec<(i16, Entry<'a>)>);

impl<'a> Tags<'a> {
    pub(super) fn read(aux: &'a [u8]) -> Result<Self, Failure> {
        Self::read_into(aux, Vec::new())
    }

    /// `read` into the allocation of `list`, which [`Tags::recycle`] gives.
    pub(super) fn read_into(
        aux: &'a [u8],
        mut list: Vec<(i16, Entry<'a>)>,
    ) -> Result<Self, Failure> {
        list.clear();
        // `BinaryTagCodec.readTags`: a tag goes behind the last one or to its place in
        // the list, where the last of a repeated tag stays. If that takes the place of the
        // tail, what follows hangs on the one that is gone, and is lost.
        let (mut tail, mut lost) = (i16::MIN, false);
        for field in Fields::new(aux) {
            let field = field?;
            let (tag, entry) = (field.tag, Entry::Read(field));
            if list.is_empty() || tag > tail {
                tail = tag;
                if !lost {
                    list.push((tag, entry));
                }
                continue;
            }
            match list.binary_search_by_key(&tag, |(t, _)| *t) {
                Ok(at) => {
                    list[at].1 = entry;
                    lost |= tag == tail;
                }
                Err(at) => list.insert(at, (tag, entry)),
            }
        }
        Ok(Tags(list))
    }

    /// The emptied allocation of these tags, for the next record.
    pub(super) fn recycle<'b>(self) -> Vec<(i16, Entry<'b>)> {
        let mut list = self.0;
        list.clear();
        // Collecting an emptied `Vec` into one of the same layout reuses its
        // allocation.
        list.into_iter().map(|_| unreachable!()).collect()
    }

    pub(super) fn set(&mut self, tag: i16, value: Option<Value>) {
        let at = self.0.binary_search_by_key(&tag, |(t, _)| *t);
        match (value, at) {
            (Some(v), Ok(at)) => self.0[at].1 = Entry::Set(v),
            (Some(v), Err(at)) => self.0.insert(at, (tag, Entry::Set(v))),
            (None, Ok(at)) => {
                self.0.remove(at);
            }
            (None, Err(_)) => {}
        }
    }

    /// The `Z` value of `tag`, without its NUL; an error if it is another type.
    pub(super) fn text(&self, tag: i16) -> Result<Option<&[u8]>, Failure> {
        let Ok(at) = self.0.binary_search_by_key(&tag, |(t, _)| *t) else {
            return Ok(None);
        };
        match &self.0[at].1 {
            Entry::Read(f) if f.kind == b'Z' => Ok(Some(&f.value[..f.value.len() - 1])),
            Entry::Set(Value::Text(v)) => Ok(Some(&v[..v.len() - 1])),
            _ => Err(Failure::from(format!(
                "tag {} is not a string",
                tag_name(tag)
            ))),
        }
    }

    fn write(&self, out: &mut Vec<u8>) -> Result<(), Failure> {
        for (tag, entry) in &self.0 {
            out.extend_from_slice(&tag.to_le_bytes());
            match entry {
                Entry::Read(field) => field.write(out)?,
                Entry::Set(value) => value.write(out),
            }
        }
        Ok(())
    }
}

/// HTSJDK's `Murmur3.hashUnencodedChars` of Latin-1 text, rewritten from
/// Guava's Murmur3 (Copyright (C) 2011 The Guava Authors, Apache License 2.0;
/// see docs/third-party-notices/HTSJDK-5.0.0-Murmur3-NOTICE.txt).
fn murmur3_chars(text: &[u8], seed: i32) -> i32 {
    fn mix_k1(k: i32) -> i32 {
        k.wrapping_mul(0xcc9e2d51u32 as i32)
            .rotate_left(15)
            .wrapping_mul(0x1b873593)
    }
    fn mix_h1(h: i32, k: i32) -> i32 {
        (h ^ k)
            .rotate_left(13)
            .wrapping_mul(5)
            .wrapping_add(0xe6546b64u32 as i32)
    }
    let mut h = seed;
    let (pairs, rest) = text.as_chunks::<2>();
    for [low, high] in pairs {
        h = mix_h1(h, mix_k1(i32::from(*low) | i32::from(*high) << 16));
    }
    if let [last] = rest {
        h ^= mix_k1(i32::from(*last));
    }
    h ^= 2 * text.len() as i32;
    h ^= ((h as u32) >> 16) as i32;
    h = h.wrapping_mul(0x85ebca6bu32 as i32);
    h ^= ((h as u32) >> 13) as i32;
    h = h.wrapping_mul(0xc2b2ae35u32 as i32);
    h ^ ((h as u32) >> 16) as i32
}

/// `GenomicIndexUtil.regionToBin`.
fn region_to_bin(begin: i32, end: i32) -> i32 {
    let end = end.wrapping_sub(1);
    for (shift, offset) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if begin >> shift == end >> shift {
            return offset + (begin >> shift);
        }
    }
    0
}

/// What HTSJDK's BAM writer makes of `record` with `flags` and, when the
/// record is written again from its fields, `tags`.
pub(super) fn encode<'a>(
    record: &Record<'a>,
    flags: u16,
    tags: Option<&mut Tags<'a>>,
    reference_lengths: &[i32],
    out: &mut Vec<u8>,
) -> Result<(), Failure> {
    let data = record.data;
    let start = out.len();
    out.extend_from_slice(&[0; 4]);
    let position = record.position();
    let reference = record.reference();
    let mut bin = 0i32;
    if position != -1 {
        let too_large = usize::try_from(reference)
            .ok()
            .and_then(|r| reference_lengths.get(r))
            .is_some_and(|&l| i64::from(l) > BIN_SPAN);
        if !too_large {
            let begin = position;
            let mut end = if record.flags() & FLAG_UNMAPPED != 0 {
                0
            } else {
                (i64::from(position) + record.reference_length()) as i32
            };
            if end <= 0 {
                end = begin.wrapping_add(1);
            }
            if i64::from(begin) > BIN_SPAN || i64::from(end) > BIN_SPAN {
                return Err(Failure::from(format!(
                    "read {} lies beyond the end of the BAM bin range",
                    String::from_utf8_lossy(record.name())
                )));
            }
            bin = region_to_bin(begin, end) & 0xffff;
        }
    }
    let mut own;
    let tags = match tags {
        Some(t) => Some(t),
        // Taking the CIGAR out of `CG` changes the record too.
        None if record.long_cigar.is_some() => {
            own = Tags::read(record.aux())?;
            Some(&mut own)
        }
        None => None,
    };
    let Some(tags) = tags else {
        // HTSJDK copies the unchanged variable part as it was read.
        out.extend_from_slice(&data[..10]);
        out.extend_from_slice(&(bin as u16).to_le_bytes());
        out.extend_from_slice(&data[12..14]);
        out.extend_from_slice(&flags.to_le_bytes());
        out.extend_from_slice(&data[16..]);
        let size = (out.len() - start - 4) as u32;
        out[start..start + 4].copy_from_slice(&size.to_le_bytes());
        return Ok(());
    };
    let mut cigar = record.cigar();
    if record.long_cigar.is_some() {
        tags.set(TAG_CG, None);
    }
    if cigar.len() > MAX_CIGAR_OPERATORS {
        let mut cg = Vec::with_capacity(cigar.len() * 4);
        for c in &cigar {
            cg.extend_from_slice(&c.to_le_bytes());
        }
        tags.set(TAG_CG, Some(Value::Array(b'i', cg)));
        let read_length: u64 = cigar
            .iter()
            .filter(|&&c| matches!(c & 15, 0 | 1 | 4 | 7 | 8))
            .map(|c| u64::from(c >> 4))
            .sum();
        let reference_length = record.reference_length() as u64;
        if read_length >= 1 << 28 || reference_length >= 1 << 28 {
            return Err(Failure::from("a CIGAR too long for BAM"));
        }
        cigar = vec![
            (read_length as u32) << 4 | SOFT_CLIP as u32,
            (reference_length as u32) << 4 | SKIP as u32,
        ];
    }
    let _ = MATCH;
    out.extend_from_slice(&data[..10]);
    out.extend_from_slice(&(bin as u16).to_le_bytes());
    out.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    out.extend_from_slice(&flags.to_le_bytes());
    out.extend_from_slice(&data[16..32]);
    out.extend_from_slice(&data[32..record.name_end]);
    for c in &cigar {
        out.extend_from_slice(&c.to_le_bytes());
    }
    out.extend_from_slice(&data[record.cigar_end..record.sequence_end]);
    let qualities = record.qualities();
    if qualities.first() == Some(&0xff) {
        out.resize(out.len() + qualities.len(), 0xff);
    } else {
        out.extend_from_slice(qualities);
    }
    tags.write(out)?;
    let size = (out.len() - start - 4) as u32;
    out[start..start + 4].copy_from_slice(&size.to_le_bytes());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn murmur3_matches_htsjdk() {
        // From htsjdk.samtools.util.Murmur3(1).hashUnencodedChars.
        assert_eq!(murmur3_chars(b"", 1), 1364076727);
        assert_eq!(murmur3_chars(b"a", 1), -810024386);
        assert_eq!(murmur3_chars(b"read1", 1), -1253081825);
        assert_eq!(murmur3_chars(b"M01:1:FC:1:1101:15589:1331", 1), 1108640772);
    }

    fn record(cigar: &[u32], aux: &[u8]) -> Vec<u8> {
        let mut data = vec![0u8; 32];
        data[4..8].copy_from_slice(&99i32.to_le_bytes());
        data[8] = 2;
        data[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        data[16..20].copy_from_slice(&4i32.to_le_bytes());
        data.extend_from_slice(b"r\0");
        for c in cigar {
            data.extend_from_slice(&c.to_le_bytes());
        }
        data.extend_from_slice(&[0x12, 0x48, 20, 30, 10, 40]);
        data.extend_from_slice(aux);
        data
    }

    #[test]
    fn clipped_ends_and_scores() {
        // 2S2M (1-based start 100) and 1M3H.
        let data = record(&[2 << 4 | 4, 2 << 4], &[]);
        let r = Record::parse(&data).unwrap();
        assert_eq!(r.unclipped_start(), 98);
        assert_eq!(r.unclipped_end(), 101);
        assert_eq!(r.quality_score(), 90);
        let data = record(&[4 << 4, 3 << 4 | 5], &[]);
        let r = Record::parse(&data).unwrap();
        assert_eq!(r.unclipped_end(), 106);
    }

    #[test]
    fn tags_are_sorted_deduplicated_and_shrunk() {
        let mut aux = Vec::new();
        aux.extend_from_slice(b"XAZhi\0");
        aux.extend_from_slice(b"NMi");
        aux.extend_from_slice(&5i32.to_le_bytes());
        aux.extend_from_slice(b"RGZa\0");
        aux.extend_from_slice(b"XAZbye\0");
        aux.extend_from_slice(b"ZHH1A\0");
        let data = record(&[4 << 4], &aux);
        let r = Record::parse(&data).unwrap();
        let mut tags = Tags::read(r.aux()).unwrap();
        tags.set(TAG_PG, Some(Value::text(b"MarkDuplicates")));
        let mut out = Vec::new();
        tags.write(&mut out).unwrap();
        let mut expected = Vec::new();
        expected.extend_from_slice(b"XAZbye\0");
        expected.extend_from_slice(b"PGZMarkDuplicates\0");
        expected.extend_from_slice(b"RGZa\0");
        expected.extend_from_slice(b"ZHBc\x01\0\0\0\x1a");
        expected.extend_from_slice(b"NMc\x05");
        assert_eq!(out, expected);
    }

    #[test]
    fn what_follows_a_repeated_last_tag_is_lost() {
        // What GATK 4.7.0.0 keeps of such records.
        for (given, kept) in [
            ("XA1 PG2 RG3 NM4 NM5 DS6", "XA1 PG2 RG3 NM5"),
            ("XA1 NM2 PG3 NM4 DS5 RG6", "XA1 PG3 RG6 NM4"),
            ("NM1 NM2 DS3 DS4 XA5", "XA5 NM2 DS4"),
            ("XA1 NM2 XA3 DS4", "XA3 NM2 DS4"),
        ] {
            let aux = |text: &str| -> Vec<u8> {
                let one = |x: &str| [&x.as_bytes()[..2], b"Z", &x.as_bytes()[2..], b"\0"].concat();
                text.split(' ').flat_map(one).collect()
            };
            let (given, mut out) = (aux(given), Vec::new());
            Tags::read(&given).unwrap().write(&mut out).unwrap();
            assert_eq!(out, aux(kept));
        }
    }

    #[test]
    fn integers_take_htsjdk_types() {
        let cases = [
            (0, b'c'),
            (127, b'c'),
            (128, b'C'),
            (255, b'C'),
            (256, b's'),
            (40000, b'S'),
        ];
        for (n, kind) in cases {
            let mut out = Vec::new();
            write_integer(n, &mut out);
            assert_eq!(out[0], kind, "{n}");
        }
        let mut out = Vec::new();
        write_integer(-129, &mut out);
        assert_eq!(out[0], b's');
        assert_eq!(region_to_bin(0, 1), 4681);
        assert_eq!(region_to_bin(16383, 16385), 585);
    }
}
