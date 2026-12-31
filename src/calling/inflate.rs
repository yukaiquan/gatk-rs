//! Reading BGZF: the DEFLATE blocks of a GVCF, decompressed quickly.
//!
//! [`inflate`] is a decoder for whole BGZF blocks, which are small and say
//! how long they are. Buffers with some room behind the data save it nearly
//! every check inside the loop. It gives up on anything unusual, and
//! [`Blocks`] then decodes the block again with flate2, which also finds the
//! errors. The length and the CRC of every block are checked in any case.
//!
//! The way the tables are laid out and the bits are refilled is that of Eric
//! Biggers' libdeflate, described in the comments of its
//! `deflate_decompress.c`; the code here is written anew.
use noodles::bgzf::VirtualPosition;
use std::io::{self, BufRead, Read, Seek, SeekFrom};

/// The most bytes a BGZF block holds, compressed or not.
const MAX_BLOCK: usize = 1 << 16;
/// Room behind the output: a step of the decoder passes its end by at most
/// two literals, a match of 258 bytes and what the last copy writes too much.
const OUT_ROOM: usize = 320;
/// Room behind the compressed data and its 8-byte trailer: the decoder looks
/// where it is before every step, which reads at most 18 bytes from there on.
const IN_ROOM: usize = 32;

/// Index bits of the tables for literals and lengths, and for distances.
/// Longer codes continue in a second table behind the first.
const LITERAL_BITS: u32 = 11;
const DISTANCE_BITS: u32 = 8;
/// The most entries that the codes of 288 symbols and of 32 can need.
const LITERAL_TABLE: usize = 2342;
const DISTANCE_TABLE: usize = 402;

// An entry holds, from the lowest bit: how many bits to take, extra bits
// included (8 bits); the length of the code without them, or the index bits of
// a second table (4 bits); flags; and from bit 16 on a literal, the base of a
// length or distance, or where a second table starts.
const LITERAL: u32 = 1 << 31;
/// Neither a literal nor a length or distance.
const SPECIAL: u32 = 1 << 15;
const SECOND_TABLE: u32 = 1 << 14;
const END: u32 = 1 << 13;

const fn entry(base: u32, extra: u32) -> u32 {
    base << 16 | extra
}

/// The entries of the symbols from 257 on, without the length of their codes.
const LENGTHS: [u32; 29] = {
    let mut t = [0; 29];
    let (mut i, mut base) = (0, 3);
    while i < 28 {
        let extra = if i < 8 { 0 } else { (i as u32 - 4) / 4 };
        t[i] = entry(base, extra);
        base += 1 << extra;
        i += 1;
    }
    t[28] = entry(258, 0);
    t
};

const DISTANCES: [u32; 30] = {
    let mut t = [0; 30];
    let (mut i, mut base) = (0, 1);
    while i < 30 {
        let extra = if i < 4 { 0 } else { (i as u32 - 2) / 2 };
        t[i] = entry(base, extra);
        base += 1 << extra;
        i += 1;
    }
    t
};

fn literal_entry(symbol: usize) -> u32 {
    match symbol {
        0..=255 => LITERAL | entry(symbol as u32, 0),
        256 => SPECIAL | END,
        // Symbols 286 and 287 take part in the fixed code but mean nothing.
        _ => LENGTHS.get(symbol - 257).copied().unwrap_or(SPECIAL),
    }
}

fn distance_entry(symbol: usize) -> u32 {
    DISTANCES.get(symbol).copied().unwrap_or(SPECIAL)
}

/// Fill `table` for the canonical code with these lengths. An entry of 0 or
/// [`SPECIAL`] alone is no code. `None` when the lengths make no code.
fn build(
    table: &mut [u32],
    bits: u32,
    lengths: &[u8],
    symbol_entry: impl Fn(usize) -> u32,
) -> Option<()> {
    let mut count = [0usize; 16];
    for &l in lengths {
        count[l as usize] += 1;
    }
    let used = lengths.len() - count[0];
    count[0] = 0;
    let mut place = [0usize; 17];
    let mut free = 1i32;
    for l in 1..16 {
        place[l + 1] = place[l] + count[l];
        free = 2 * free - count[l] as i32;
        if free < 0 {
            return None;
        }
    }
    let mut sorted = [0u16; 288];
    for (s, &l) in lengths.iter().enumerate() {
        if l > 0 {
            sorted[place[l as usize]] = s as u16;
            place[l as usize] += 1;
        }
    }
    let size = 1usize << bits;
    if free > 0 {
        // Only a distance code may be incomplete, with one symbol or none.
        if used > 1 || (used == 1 && count[1] != 1) {
            return None;
        }
        table[..size].fill(SPECIAL);
        if used == 1 {
            let e = symbol_entry(sorted[0] as usize);
            for x in table[..size].iter_mut().step_by(2) {
                *x = (e + 1) | 1 << 8;
            }
        }
        return Some(());
    }
    // The codes in order, with their first bit lowest, as they are read.
    let mut symbols = sorted[..used].iter();
    let mut code = 0usize;
    let next = |code: usize, len: u32| {
        // The next code of this length: add 1 from the highest bit down.
        let zeros = code ^ ((1 << len) - 1);
        if zeros == 0 {
            return 0;
        }
        let bit = 1 << zeros.ilog2();
        (code & (bit - 1)) | bit
    };
    // The table for the codes so far, `1 << len` long, repeats itself.
    for len in 1..=bits {
        table.copy_within(0..1 << (len - 1), 1 << (len - 1));
        for _ in 0..count[len as usize] {
            let e = symbol_entry(*symbols.next()? as usize);
            table[code] = (e + len) | len << 8;
            code = next(code, len);
        }
    }
    let mut end = size;
    let (mut first, mut start) = (usize::MAX, 0);
    for len in bits + 1..16 {
        for done in 0..count[len as usize] {
            if code & (size - 1) != first {
                // A second table for the codes that start like this one, large
                // enough for the longest of them.
                first = code & (size - 1);
                let mut second_bits = len - bits;
                let mut room = (1i32 << second_bits) - (count[len as usize] - done) as i32;
                while room > 0 {
                    second_bits += 1;
                    room = 2 * room - count[(bits + second_bits) as usize] as i32;
                }
                start = end;
                end += 1 << second_bits;
                table[first] =
                    (entry(start as u32, bits) | second_bits << 8) + SPECIAL + SECOND_TABLE;
            }
            let own = len - bits;
            let e = symbol_entry(*symbols.next()? as usize);
            let from = start + (code >> bits);
            for x in table[from..end].iter_mut().step_by(1 << own) {
                *x = (e + own) | own << 8;
            }
            code = next(code, len);
        }
    }
    Some(())
}

/// The next bits of the compressed data, lowest first.
struct Bits<'a> {
    input: &'a [u8],
    at: usize,
    bits: u64,
    count: u32,
}

impl Bits<'_> {
    /// Have at least 56 bits at hand.
    #[inline(always)]
    fn refill(&mut self) {
        debug_assert!(self.at + 8 <= self.input.len());
        // SAFETY: `at` is at most at the end of the trailer when a step
        // starts, and `IN_ROOM` covers the rest of the step.
        let word = unsafe {
            self.input
                .as_ptr()
                .add(self.at)
                .cast::<u64>()
                .read_unaligned()
        };
        self.bits |= u64::from_le(word) << self.count;
        self.at += ((63 - self.count) >> 3) as usize;
        self.count |= 56;
    }
    #[inline(always)]
    fn skip(&mut self, n: u32) {
        self.bits >>= n;
        self.count -= n;
    }
    fn take(&mut self, n: u32) -> usize {
        let v = self.bits & ((1 << n) - 1);
        self.skip(n);
        v as usize
    }
}

/// The decoding tables, kept from block to block.
struct Tables {
    literals: [u32; LITERAL_TABLE],
    distances: [u32; DISTANCE_TABLE],
}

impl Tables {
    fn fixed(&mut self) -> Option<()> {
        let mut lengths = [8u8; 288];
        lengths[144..256].fill(9);
        lengths[256..280].fill(7);
        build(&mut self.literals, LITERAL_BITS, &lengths, literal_entry)?;
        build(&mut self.distances, DISTANCE_BITS, &[5; 32], distance_entry)
    }

    /// Read the codes at the start of a block that brings its own.
    fn dynamic(&mut self, b: &mut Bits, limit: usize) -> Option<()> {
        const ORDER: [usize; 19] = [
            16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
        ];
        let (literals, distances, n) = (b.take(5) + 257, b.take(5) + 1, b.take(4) + 4);
        if literals > 286 || distances > 30 {
            return None;
        }
        let mut lengths = [0u8; 19];
        for (i, &place) in ORDER[..n].iter().enumerate() {
            if i % 16 == 0 {
                b.refill();
            }
            lengths[place] = b.take(3) as u8;
        }
        let mut table = [0u32; 128];
        build(&mut table, 7, &lengths, |s| entry(s as u32, 0))?;
        let mut lengths = [0u8; 286 + 30 + 138];
        let mut i = 0;
        while i < literals + distances {
            if b.at > limit {
                return None;
            }
            b.refill();
            let e = table[(b.bits & 127) as usize];
            if e & SPECIAL != 0 {
                return None;
            }
            b.skip(e & 0xff);
            let (value, times) = match e >> 16 {
                16 => (lengths[i.checked_sub(1)?], 3 + b.take(2)),
                17 => (0, 3 + b.take(3)),
                18 => (0, 11 + b.take(7)),
                l => (l as u8, 1),
            };
            lengths[i..i + times].fill(value);
            i += times;
        }
        if i != literals + distances {
            return None;
        }
        let (literals, distances) = lengths[..i].split_at(literals);
        build(&mut self.literals, LITERAL_BITS, literals, literal_entry)?;
        build(
            &mut self.distances,
            DISTANCE_BITS,
            distances,
            distance_entry,
        )
    }
}

/// Copy `len` bytes to `to` from `distance` bytes before it, as if one by one.
///
/// # Safety
/// `distance` bytes before `to` and `len + 32` from it on must be valid.
#[inline(always)]
unsafe fn copy_match(mut to: *mut u8, distance: usize, len: usize) {
    unsafe {
        let end = to.add(len);
        let mut from = to.sub(distance).cast_const();
        if distance >= 32 {
            while to < end {
                to.cast::<[u8; 32]>()
                    .write_unaligned(from.cast::<[u8; 32]>().read_unaligned());
                (to, from) = (to.add(32), from.add(32));
            }
            return;
        }
        if distance < 8 {
            // After 8 bytes the pattern also repeats at a multiple of the
            // distance that is 8 or more.
            for _ in 0..8 {
                *to = *from;
                (to, from) = (to.add(1), from.add(1));
            }
            from = to.sub(8usize.div_ceil(distance) * distance);
        }
        while to < end {
            to.cast::<[u8; 8]>()
                .write_unaligned(from.cast::<[u8; 8]>().read_unaligned());
            (to, from) = (to.add(8), from.add(8));
        }
    }
}

/// Decompress `data`, whose first `len` bytes are DEFLATE data, into the first
/// `size` bytes of `out`. `None` when that fails or the data is stored
/// uncompressed; `out` then holds anything.
fn inflate(
    data: &[u8],
    len: usize,
    out: &mut [u8],
    size: usize,
    tables: &mut Tables,
) -> Option<()> {
    #[cfg(target_arch = "x86_64")]
    {
        /// The same code with instructions that shift by a variable number of
        /// bits and copy 32 bytes in one step.
        #[target_feature(enable = "avx2,bmi1,bmi2")]
        fn with_avx2(
            data: &[u8],
            len: usize,
            out: &mut [u8],
            size: usize,
            tables: &mut Tables,
        ) -> Option<()> {
            inflate_steps(data, len, out, size, tables)
        }
        if is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("bmi2")
        {
            // SAFETY: the processor has these instructions.
            return unsafe { with_avx2(data, len, out, size, tables) };
        }
    }
    inflate_steps(data, len, out, size, tables)
}

#[inline(always)]
fn inflate_steps(
    data: &[u8],
    len: usize,
    out: &mut [u8],
    size: usize,
    tables: &mut Tables,
) -> Option<()> {
    assert!(data.len() >= len + 8 + IN_ROOM && out.len() >= size + OUT_ROOM);
    let limit = len + 8;
    let mut b = Bits {
        input: data,
        at: 0,
        bits: 0,
        count: 0,
    };
    let start = out.as_mut_ptr();
    let mut at = 0;
    loop {
        if b.at > limit {
            return None;
        }
        b.refill();
        let last = b.take(1) == 1;
        match b.take(2) {
            1 => tables.fixed()?,
            2 => tables.dynamic(&mut b, limit)?,
            _ => return None,
        }
        let Tables {
            literals,
            distances,
        } = &*tables;
        let look = |b: &Bits| literals[b.bits as usize & ((1 << LITERAL_BITS) - 1)];
        // What the next bits stand for. It is looked up before the refill,
        // which leaves those bits alone, so that neither waits for the other.
        b.refill();
        let mut e = look(&b);
        // SAFETY (of all writes): `at` is at most `size` at the start of a
        // step, and what the step writes stays within `OUT_ROOM`.
        let put = |e: u32, at: &mut usize| {
            unsafe { *start.add(*at) = (e >> 16) as u8 };
            *at += 1;
        };
        loop {
            if b.at > limit || at > size {
                return None;
            }
            // Up to three literals of at most 11 bits each.
            if e & LITERAL != 0 {
                b.skip(e & 0xff);
                put(e, &mut at);
                e = look(&b);
                if e & LITERAL != 0 {
                    b.skip(e & 0xff);
                    put(e, &mut at);
                    e = look(&b);
                    if e & LITERAL != 0 {
                        b.skip(e & 0xff);
                        put(e, &mut at);
                        e = look(&b);
                        b.refill();
                        continue;
                    }
                }
            }
            if e & SPECIAL != 0 {
                if e & SECOND_TABLE != 0 {
                    b.skip(LITERAL_BITS);
                    let index = b.bits as usize & ((1 << (e >> 8 & 15)) - 1);
                    e = literals[(e >> 16) as usize + index];
                    if e & LITERAL != 0 {
                        b.skip(e & 0xff);
                        put(e, &mut at);
                        e = look(&b);
                        b.refill();
                        continue;
                    }
                }
                if e & END != 0 {
                    b.skip(e & 0xff);
                    break;
                }
                if e & SPECIAL != 0 {
                    return None;
                }
            }
            // At least 34 bits are left, and a length takes at most 20.
            let value = |b: &Bits, e: u32| {
                let extra = (b.bits & ((1 << (e & 0xff)) - 1)) >> (e >> 8 & 15);
                (e >> 16) as usize + extra as usize
            };
            let len = value(&b, e);
            b.skip(e & 0xff);
            // A distance takes at most 28 bits, and the next look-up 11.
            if b.count < 28 + LITERAL_BITS {
                b.refill();
            }
            let mut d = distances[b.bits as usize & ((1 << DISTANCE_BITS) - 1)];
            if d & SPECIAL != 0 {
                if d & SECOND_TABLE == 0 {
                    return None;
                }
                b.skip(DISTANCE_BITS);
                let index = b.bits as usize & ((1 << (d >> 8 & 15)) - 1);
                d = distances[(d >> 16) as usize + index];
                if d & SPECIAL != 0 {
                    return None;
                }
            }
            let distance = value(&b, d);
            b.skip(d & 0xff);
            e = look(&b);
            b.refill();
            if distance > at {
                return None;
            }
            // SAFETY: as above, and `distance` bytes are there.
            unsafe { copy_match(start.add(at), distance, len) };
            at += len;
        }
        if last {
            let read = b.at - (b.count / 8) as usize;
            return (at == size && read == len).then_some(());
        }
    }
}

/// A BGZF file, block by block.
pub struct Blocks<R> {
    file: R,
    data: Vec<u8>,
    /// The current block, `len` bytes, of which `at` have been read.
    block: Vec<u8>,
    len: usize,
    at: usize,
    /// Where the current block and the one after it start in the file.
    start: u64,
    next: u64,
    tables: Box<Tables>,
}

fn invalid(what: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, what)
}

impl<R: Read> Blocks<R> {
    pub fn new(file: R) -> Self {
        Self {
            file,
            data: vec![0; MAX_BLOCK + IN_ROOM],
            block: vec![0; MAX_BLOCK + OUT_ROOM],
            len: 0,
            at: 0,
            start: 0,
            next: 0,
            tables: Box::new(Tables {
                literals: [0; LITERAL_TABLE],
                distances: [0; DISTANCE_TABLE],
            }),
        }
    }

    /// Read the next block; false at the end of the file.
    fn load(&mut self) -> io::Result<bool> {
        let mut head = [0u8; 18];
        let mut n = 0;
        while n < head.len() {
            match self.file.read(&mut head[n..]) {
                Ok(0) if n == 0 => return Ok(false),
                Ok(0) => return Err(io::ErrorKind::UnexpectedEof.into()),
                Ok(m) => n += m,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        if head[..4] != [31, 139, 8, 4] || head[10..16] != [6, 0, b'B', b'C', 2, 0] {
            return Err(invalid("invalid BGZF header"));
        }
        let size = usize::from(u16::from_le_bytes([head[16], head[17]])) + 1;
        let rest = size.checked_sub(18).filter(|&n| n >= 8);
        let rest = rest.ok_or_else(|| invalid("invalid BGZF block size"))?;
        self.file.read_exact(&mut self.data[..rest])?;
        let word = |at: usize| {
            let bytes = self.data[at..at + 4].try_into();
            u32::from_le_bytes(bytes.expect("four bytes"))
        };
        let (crc, len) = (word(rest - 8), word(rest - 4) as usize);
        if len > MAX_BLOCK {
            return Err(invalid("invalid BGZF block size"));
        }
        self.start = self.next;
        self.next += size as u64;
        (self.at, self.len) = (0, 0);
        let checked = |block: &[u8]| crc32fast::hash(block) == crc;
        let quick = inflate(&self.data, rest - 8, &mut self.block, len, &mut self.tables);
        if quick.is_none() || !checked(&self.block[..len]) {
            let mut slow = flate2::Decompress::new(false);
            let (data, out) = (&self.data[..rest - 8], &mut self.block[..len]);
            let status = slow.decompress(data, out, flate2::FlushDecompress::Finish);
            let whole = slow.total_out() == len as u64;
            if !matches!(status, Ok(flate2::Status::StreamEnd)) || !whole {
                return Err(invalid("invalid compressed data in a BGZF block"));
            }
            if !checked(&self.block[..len]) {
                return Err(invalid("a BGZF block does not match its checksum"));
            }
        }
        self.len = len;
        Ok(true)
    }

    pub fn position(&self) -> VirtualPosition {
        let within = self.at < self.len;
        VirtualPosition::from(match within {
            true => self.start << 16 | self.at as u64,
            false => self.next << 16,
        })
    }
}

impl<R: Read + Seek> Blocks<R> {
    pub fn seek(&mut self, to: VirtualPosition) -> io::Result<()> {
        let within = usize::from(to.uncompressed());
        self.file.seek(SeekFrom::Start(to.compressed()))?;
        self.next = to.compressed();
        (self.at, self.len) = (0, 0);
        if within > 0 {
            self.load()?;
            if within > self.len {
                return Err(invalid("a place outside of its BGZF block"));
            }
            self.at = within;
        }
        Ok(())
    }
}

impl<R: Read> Read for Blocks<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.fill_buf()?.read(buf)?;
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for Blocks<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.at == self.len && self.load()? {}
        Ok(&self.block[self.at..self.len])
    }
    fn consume(&mut self, n: usize) {
        self.at += n;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{Compression, write::DeflateEncoder};
    use std::io::Write;

    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 20) as usize % n
        }
    }

    /// Bytes with repeats at all distances, of `kinds` different values.
    fn text(r: &mut Random, len: usize, kinds: usize) -> Vec<u8> {
        let mut v: Vec<u8> = Vec::new();
        while v.len() < len {
            if v.is_empty() || r.below(3) == 0 {
                for _ in 0..=r.below(40) {
                    // Some values are far more common than others.
                    let k = r.below(kinds) * r.below(kinds) / kinds;
                    v.push(b' '.wrapping_add(k as u8));
                }
            } else {
                let near = 1usize << r.below(16);
                let distance = 1 + r.below(near.min(v.len()));
                for _ in 0..3 + r.below(300) {
                    v.push(v[v.len() - distance]);
                }
            }
        }
        v.truncate(len);
        v
    }

    fn deflate(text: &[u8], level: u32) -> Vec<u8> {
        let mut e = DeflateEncoder::new(Vec::new(), Compression::new(level));
        e.write_all(text).unwrap();
        e.finish().unwrap()
    }

    fn tables() -> Tables {
        Tables {
            literals: [0; LITERAL_TABLE],
            distances: [0; DISTANCE_TABLE],
        }
    }

    fn block(data: &[u8], text: &[u8]) -> Vec<u8> {
        let mut out = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0];
        out.extend(((data.len() + 25) as u16).to_le_bytes());
        out.extend(data);
        out.extend(crc32fast::hash(text).to_le_bytes());
        out.extend((text.len() as u32).to_le_bytes());
        out
    }

    #[test]
    fn it_decodes_what_was_compressed() {
        let mut r = Random(7);
        let (mut t, mut quick, mut all) = (tables(), 0, 0);
        for n in 0..600 {
            let len = [r.below(20), r.below(3000), r.below(MAX_BLOCK)][n % 3];
            let kinds = 1 + r.below(220);
            let text = text(&mut r, len, kinds);
            let data = deflate(&text, 1 + n as u32 % 9);
            let mut padded = data.clone();
            padded.resize(data.len() + 8 + IN_ROOM, 0xff);
            let mut out = vec![0; len + OUT_ROOM];
            all += 1;
            if inflate(&padded, data.len(), &mut out, len, &mut t).is_some() {
                assert!(out[..len] == text, "case {n}");
                quick += 1;
            }
            // Without the instructions of a newer processor.
            out.fill(0);
            if inflate_steps(&padded, data.len(), &mut out, len, &mut t).is_some() {
                assert!(out[..len] == text, "case {n}");
            }
        }
        // Only data that is stored as it is may be left to flate2.
        assert!(quick * 10 > all * 9, "{quick} of {all}");
    }

    #[test]
    fn damaged_data_is_never_taken() {
        let mut r = Random(11);
        for n in 0..3000 {
            let len = 1 + r.below(2000);
            let text = text(&mut r, len, 60);
            let mut data = deflate(&text, 1 + n % 9);
            match r.below(3) {
                0 => data.truncate(r.below(data.len())),
                1 => (0..200).for_each(|_| data.push(r.below(256) as u8)),
                _ => {
                    for _ in 0..=r.below(4) {
                        let at = r.below(data.len());
                        data[at] ^= 1 << r.below(8);
                    }
                }
            }
            let mut found = Vec::new();
            let read = Blocks::new(block(&data, &text).as_slice()).read_to_end(&mut found);
            assert!(read.is_err() || found == text);
        }
    }

    #[test]
    fn blocks_are_read_from_any_place() {
        let mut r = Random(3);
        let (mut file, mut whole, mut places) = (Vec::new(), Vec::new(), Vec::new());
        for n in 0..60 {
            // Empty blocks and stored ones too.
            let len = [0, 1, 500, 40_000][r.below(4)];
            let text = text(&mut r, len, 90);
            for within in [0, len / 2] {
                let place = (file.len() as u64) << 16 | within as u64;
                places.push((VirtualPosition::from(place), whole.len() + within));
            }
            file.extend(block(&deflate(&text, n % 10), &text));
            whole.extend(text);
        }
        let mut blocks = Blocks::new(io::Cursor::new(&file));
        let mut read = Vec::new();
        blocks.read_to_end(&mut read).unwrap();
        assert!(read == whole);
        for _ in 0..200 {
            let (place, at) = places[r.below(places.len())];
            blocks.seek(place).unwrap();
            let mut some = vec![0; r.below(3000).min(whole.len() - at)];
            blocks.read_exact(&mut some).unwrap();
            assert!(some == whole[at..at + some.len()]);
        }
        blocks.seek(VirtualPosition::from(0)).unwrap();
        assert_eq!(u64::from(blocks.position()), 0);
        // A file that is cut off is an error, wherever it is.
        let cut = file.len() - 1 - r.below(20);
        assert!(Blocks::new(&file[..cut]).read_to_end(&mut read).is_err());
        assert!(
            Blocks::new(&b"\x1f\x8b\x08\0 not BGZF"[..])
                .read_to_end(&mut read)
                .is_err()
        );
    }
}
