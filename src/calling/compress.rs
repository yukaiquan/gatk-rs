//! Writing BGZF blocks, which helper threads can compress.
use flate2::{Compression, Crc, write::DeflateEncoder};
use std::collections::VecDeque;
use std::io::Write;
use std::sync::{Arc, Mutex, mpsc};

const BLOCK: usize = 0xff00;
/// Compression level: a GVCF is a few thousandths larger than at level 6 and
/// takes a quarter less time to compress.
const LEVEL: u32 = 3;
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

fn compress_block(data: &[u8], level: u32) -> std::io::Result<Vec<u8>> {
    let mut enc = DeflateEncoder::new(
        Vec::with_capacity(data.len() / 2 + 64),
        Compression::new(level),
    );
    enc.write_all(data)?;
    let mut c = enc.finish()?;
    if c.len() + 26 > 65536 {
        // Store uncompressed (deflate stored block) when compression fails.
        let mut enc = DeflateEncoder::new(Vec::new(), Compression::new(0));
        enc.write_all(data)?;
        c = enc.finish()?;
    }
    let mut crc = Crc::new();
    crc.update(data);
    let bsize = (c.len() + 25) as u16;
    let mut out = Vec::with_capacity(c.len() + 26);
    out.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&c);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    Ok(out)
}

/// BGZF output. Offsets into it count blocks, `block << 16 | byte`, until
/// [`Bgzf::finish`] tells where in the file each block starts.
pub struct Bgzf<W: Write> {
    inner: W,
    buf: Vec<u8>,
    level: u32,
    /// Where each block that was written starts, and the end of the last.
    starts: Vec<u64>,
    helpers: Option<Helpers>,
}
impl<W: Write> Bgzf<W> {
    pub fn new(inner: W) -> Self {
        Self::with_level(inner, LEVEL)
    }
    pub fn with_level(inner: W, level: u32) -> Self {
        Self {
            inner,
            buf: Vec::with_capacity(BLOCK),
            level,
            starts: vec![0],
            helpers: None,
        }
    }
    /// The blocks so far without the one being filled.
    fn blocks(&self) -> usize {
        let waiting = self.helpers.as_ref().map_or(0, |h| h.waiting.len());
        self.starts.len() - 1 + waiting
    }
    pub fn offset(&self) -> u64 {
        (self.blocks() as u64) << 16 | self.buf.len() as u64
    }
    /// Compress with other threads too when `threads` are at work.
    pub fn helped(mut self, threads: usize) -> Self {
        if threads > 1 {
            self.helpers = Some(Helpers::start(threads.div_ceil(4)));
        }
        self
    }
    /// End the block being filled.
    pub fn flush_block(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let Some(helpers) = &mut self.helpers else {
            let b = compress_block(&self.buf, self.level)?;
            self.buf.clear();
            return self.put(&b);
        };
        let block = std::mem::replace(&mut self.buf, Vec::with_capacity(BLOCK));
        helpers.give(block, self.level);
        self.take(false)
    }
    /// Write compressed blocks that are ready, or wait for `all`.
    fn take(&mut self, all: bool) -> std::io::Result<()> {
        while let Some(block) = self.helpers.as_mut().and_then(|h| h.next(all)) {
            self.put(&block?)?;
        }
        Ok(())
    }
    fn put(&mut self, block: &[u8]) -> std::io::Result<()> {
        self.inner.write_all(block)?;
        self.starts
            .push(self.starts[self.starts.len() - 1] + block.len() as u64);
        Ok(())
    }
    pub fn write_all(&mut self, mut data: &[u8]) -> std::io::Result<()> {
        while !data.is_empty() {
            let room = BLOCK - self.buf.len();
            let n = room.min(data.len());
            self.buf.extend_from_slice(&data[..n]);
            data = &data[n..];
            if self.buf.len() == BLOCK {
                self.flush_block()?;
            }
        }
        Ok(())
    }
    /// Write the whole blocks of `other`. Returns what their offsets in `other` have
    /// to be raised by.
    pub fn append(&mut self, other: &Bgzf<Vec<u8>>) -> std::io::Result<u64> {
        self.flush_block()?;
        self.take(true)?;
        let first = self.offset();
        self.inner.write_all(&other.inner)?;
        let base = self.starts[self.starts.len() - 1];
        self.starts
            .extend(other.starts[1..].iter().map(|x| base + x));
        Ok(first)
    }
    /// Also returns where each block starts.
    pub fn finish(mut self) -> std::io::Result<(W, Vec<u64>)> {
        self.flush_block()?;
        self.take(true)?;
        self.inner.write_all(&EOF)?;
        self.inner.flush()?;
        Ok((self.inner, self.starts))
    }
}

type Compressed = std::io::Result<Vec<u8>>;
type Order = (Vec<u8>, u32, mpsc::Sender<Compressed>);

/// Threads that compress blocks, so that the thread that writes does not hold
/// the others up. They have nothing to do most of the time.
struct Helpers {
    orders: mpsc::SyncSender<Order>,
    /// Blocks that are not written yet, in order.
    waiting: VecDeque<mpsc::Receiver<Compressed>>,
    /// How many blocks may wait.
    most: usize,
}

impl Helpers {
    fn start(threads: usize) -> Self {
        let (orders, taken) = mpsc::sync_channel::<Order>(32 * threads);
        let taken = Arc::new(Mutex::new(taken));
        for _ in 0..threads {
            let taken = Arc::clone(&taken);
            std::thread::spawn(move || {
                loop {
                    let order = taken.lock().unwrap().recv();
                    let Ok((block, level, done)) = order else {
                        return;
                    };
                    let _ = done.send(compress_block(&block, level));
                }
            });
        }
        Self {
            orders,
            waiting: VecDeque::new(),
            most: 64 * threads,
        }
    }
    /// Have `block` compressed: here, when the helpers have enough to do.
    fn give(&mut self, block: Vec<u8>, level: u32) {
        let (done, compressed) = mpsc::channel();
        if let Err(
            mpsc::TrySendError::Full((block, level, done))
            | mpsc::TrySendError::Disconnected((block, level, done)),
        ) = self.orders.try_send((block, level, done))
        {
            let _ = done.send(compress_block(&block, level));
        }
        self.waiting.push_back(compressed);
    }
    /// The next block, if it is ready. With `all`, or when too many wait, waits for it.
    fn next(&mut self, all: bool) -> Option<Compressed> {
        let first = self.waiting.front()?;
        let lost = || Err(std::io::Error::other("a compression thread stopped"));
        let block = if all || self.waiting.len() > self.most {
            first.recv().unwrap_or_else(|_| lost())
        } else {
            match first.try_recv() {
                Ok(block) => block,
                Err(mpsc::TryRecvError::Empty) => return None,
                Err(mpsc::TryRecvError::Disconnected) => lost(),
            }
        };
        self.waiting.pop_front();
        Some(block)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn helpers_change_neither_the_bytes_nor_the_offsets() {
        let line = |i: u32| format!("c1\t{i}\t{}\n", i.wrapping_mul(2_654_435_761));
        let write = |threads: usize| {
            let mut file = Bgzf::new(Vec::new()).helped(threads);
            let mut offsets = Vec::new();
            for i in 0..400_000 {
                offsets.push(file.offset());
                file.write_all(line(i).as_bytes()).unwrap();
                if i == 1_000 {
                    file.flush_block().unwrap();
                }
            }
            let (bytes, starts) = file.finish().unwrap();
            (bytes, starts, offsets)
        };
        let alone = write(1);
        assert!(alone.1.len() > 100);
        assert_eq!(alone.1.last().unwrap() + 28, alone.0.len() as u64);
        for threads in [2, 9] {
            assert!(write(threads) == alone, "{threads} threads");
        }
    }
}
