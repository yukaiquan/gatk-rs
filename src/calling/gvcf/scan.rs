//! Finding where the records of a GVCF start without reading them.
//!
//! Of the many reference blocks of a cohort, few lie where a variant starts.
//! A [`Batch`] keeps the text of a stretch of the file with the place of each
//! record, and [`Batch::record`] reads the ones that are wanted.
use super::{GvcfReader, NON_REF, Parser, digits, parse_int, plain_block};
use crate::calling::combine::record::{Names, Record};
use crate::calling::io::Error;
use std::sync::{Arc, Mutex};

/// A stretch of a file with one sample.
pub struct Batch {
    parser: Arc<Parser>,
    text: Vec<u8>,
    /// Where the line of each record starts.
    starts: Vec<u32>,
    /// The place of each record, as [`place`] gives it, and in the lowest bit
    /// whether it has ALT alleles.
    pub keys: Vec<u64>,
    /// The file has ended, or the intervals.
    pub ended: bool,
}

/// A place as one number. No contig is as long as 2^40 bases.
pub fn place((tid, pos): (usize, i64)) -> u64 {
    (tid as u64) << 40 | pos as u64
}

/// The FORMAT column of the last reference block, and its number.
pub type LastFormat = (Vec<u8>, u32);

impl Batch {
    /// Read record `i`.
    pub fn record(
        &self,
        i: usize,
        names: &Mutex<Names>,
        format: &mut LastFormat,
    ) -> Result<Record, Error> {
        let line = &self.text[self.starts[i] as usize..];
        let key = self.keys[i];
        let tid = (key >> 41) as usize;
        if key & 1 == 0
            && let Some((block, _)) = plain_block(line, &self.parser.contigs, (tid, -1), format)
        {
            return Ok(block);
        }
        let end = memchr::memchr(b'\n', line).unwrap_or(line.len());
        let line = line[..end].trim_ascii_end();
        let at = self.parser.locus(line, tid)?;
        let rec = self.parser.parse(line, at, Vec::new())?;
        let number = names.lock().unwrap().number(rec.format());
        if rec.is_block() && format.0 != rec.format() {
            *format = (rec.format().to_vec(), number);
        }
        Ok(Record::Full(Arc::new(rec), number))
    }
}

impl GvcfReader {
    /// The next records, at least one unless the file has ended.
    pub fn next_batch(&mut self) -> Result<Batch, Error> {
        let mut batch = Batch {
            parser: self.parser.clone(),
            // A block of the file and what was left of the last one.
            text: Vec::with_capacity((1 << 16) + 1024),
            starts: Vec::with_capacity(1024),
            keys: Vec::with_capacity(1024),
            ended: false,
        };
        while batch.keys.is_empty() && !batch.ended {
            batch.text.clear();
            // `buf` has the start of a line that goes on.
            batch.text.append(&mut self.buf);
            let mut from = 0;
            let whole = loop {
                let more = self.lines.fill_buf()?;
                let n = more.len();
                if n == 0 {
                    batch.ended = true;
                    if batch.text.last().is_some_and(|&b| b != b'\n') {
                        batch.text.push(b'\n');
                    }
                    break batch.text.len();
                }
                batch.text.extend_from_slice(more);
                self.lines.consume(n);
                if let Some(i) = memchr::memrchr(b'\n', &batch.text[from..]) {
                    break from + i + 1;
                }
                from = batch.text.len();
            };
            self.buf.extend_from_slice(&batch.text[whole..]);
            batch.text.truncate(whole);
            self.find_starts(&mut batch)?;
        }
        Ok(batch)
    }

    /// Find the records in the text of a batch.
    fn find_starts(&mut self, batch: &mut Batch) -> Result<(), Error> {
        let parser = self.parser.clone();
        let mut from = 0;
        let (mut tid, mut last) = self.last;
        // The contig column of the last line, with its tab.
        let mut contig: Vec<u8> = Vec::new();
        let name = |tid: usize, contig: &mut Vec<u8>| {
            contig.clear();
            if let Some(n) = parser.contigs.names.get(tid) {
                contig.extend_from_slice(n.as_bytes());
                contig.push(b'\t');
            }
        };
        name(tid, &mut contig);
        // Up to where nothing is to be left out: the current interval.
        let (mut lo, mut hi) = self.stretch(tid);
        for next in memchr::memchr_iter(b'\n', &batch.text) {
            let start = std::mem::replace(&mut from, next + 1);
            let line = &batch.text[start..next];
            let own = line.strip_prefix(contig.as_slice()).and_then(digits);
            let (at, rest) = match own {
                Some((pos, rest)) if !contig.is_empty() => ((tid, pos - 1), rest),
                _ if line.trim_ascii_end().is_empty() => continue,
                _ => {
                    let (t, pos, end) = parser.locus(line, tid)?;
                    ((t, pos), &line[end..])
                }
            };
            if at.1 < 0 {
                return Err(parser.bad(line, "bad POS"));
            }
            if at < (tid, last) {
                return Err(self.unsorted(at));
            }
            if at.0 != tid {
                tid = at.0;
                name(tid, &mut contig);
                (lo, hi) = (i64::MAX, i64::MAX);
            }
            last = at.1;
            if !(lo..hi).contains(&last) {
                self.last = at;
                match self.enter(at)? {
                    Entered::Ended => {
                        batch.ended = true;
                        return Ok(());
                    }
                    Entered::Ahead => {
                        // What is left lies before the next interval.
                        self.buf.clear();
                        return Ok(());
                    }
                    Entered::Here => {}
                }
                (lo, hi) = self.stretch(tid);
                if last < lo && record_end(rest, last).is_some_and(|end| end < lo) {
                    continue;
                }
            }
            let block = is_block(rest);
            batch.starts.push(start as u32);
            batch.keys.push(place(at) << 1 | u64::from(!block));
        }
        self.last = (tid, last);
        Ok(())
    }

    /// The part of contig `tid` in the current interval.
    fn stretch(&self, tid: usize) -> (i64, i64) {
        match &self.intervals {
            None => (0, i64::MAX),
            Some(v) => match v.get(self.current) {
                Some(x) if x.0 == tid => (x.1, x.2),
                _ => (i64::MAX, i64::MAX),
            },
        }
    }

    /// Leave the intervals that end before a record that starts at `at`.
    fn enter(&mut self, at: (usize, i64)) -> Result<Entered, Error> {
        let Some(iv) = &self.intervals else {
            return Ok(Entered::Here);
        };
        let passed = iv[self.current.min(iv.len())..].iter();
        let k = self.current + passed.take_while(|x| (x.0, x.2) <= at).count();
        if k == self.current && k < iv.len() {
            return Ok(Entered::Here);
        }
        if k == iv.len() {
            self.current = k;
            return Ok(Entered::Ended);
        }
        self.current = k;
        let ahead = self.enter_interval()?;
        let left = self
            .intervals
            .as_ref()
            .is_some_and(|v| self.current < v.len());
        Ok(match (left, ahead) {
            (false, _) => Entered::Ended,
            (true, true) => Entered::Ahead,
            (true, false) => Entered::Here,
        })
    }
}

/// Where reading stands after a record outside the last interval.
enum Entered {
    /// All intervals are through.
    Ended,
    /// Further on in the file.
    Ahead,
    Here,
}

/// Whether a line, from the end of its POS column on, has only `<NON_REF>` as ALT.
fn is_block(line: &[u8]) -> bool {
    // Nearly always `\t.\tA\t<NON_REF>\t`.
    if line.len() > 15 && &line[..3] == b"\t.\t" && &line[4..15] == b"\t<NON_REF>\t" {
        return true;
    }
    line.split(|&b| b == b'\t').nth(3) == Some(NON_REF)
}

/// The last base of a record. `line` follows its POS column.
fn record_end(line: &[u8], pos: i64) -> Option<i64> {
    let mut columns = line.split(|&b| b == b'\t').skip(2);
    let bases = columns.next()?.len() as i64;
    let mut info = columns.nth(3)?.split(|&b| b == b';');
    match info.find_map(|x| x.strip_prefix(b"END=")) {
        Some(end) => Some(parse_int(end)? - 1),
        None => Some(pos + bases.max(1) - 1),
    }
}
