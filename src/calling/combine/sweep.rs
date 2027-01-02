//! The fast way to the merged records that can be genotyped.
//!
//! With many samples a merge has a line for nearly every position, but only
//! the few where a variant starts are genotyped. This goes over the inputs in
//! merge order and puts together those alone: at such a place each sample has
//! the last record it started, if that reaches so far. [`super::walk`] says
//! the same for ordinary input, step by step. Where the two could differ, as
//! with a record that `-L` keeps past its end, this stops with
//! [`Unusual`], and the caller does it all again that way.
use super::Place;
use super::merger::Merger;
use super::queue::Heap;
use super::record::Names;
use crate::calling::gvcf::scan::Batch;
use crate::calling::gvcf::{GvcfReader, Rec};
use crate::calling::io::{Error, Interval};
use std::collections::{BTreeMap, VecDeque};
use std::panic::AssertUnwindSafe;
use std::sync::{Arc, Condvar, Mutex, mpsc};

/// The input has something that only the walk deals with.
#[derive(Debug)]
pub(super) struct Unusual;

impl std::fmt::Display for Unusual {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("the input needs the general merge")
    }
}

impl std::error::Error for Unusual {}

/// The most sites in a piece of work, and about how many sample columns.
const SITES: usize = 64;
const COLUMNS: usize = 16_000;

/// A record of an input: its batch, its place there and its number over all inputs.
#[derive(Clone)]
pub(super) struct Slot {
    pub batch: Arc<Batch>,
    pub at: u32,
    pub seq: u64,
}

/// An input on the way through its records.
struct Track {
    /// What is being read, and the record that comes next there.
    batch: Option<Arc<Batch>>,
    next: usize,
    /// The number of the last record that started, over all inputs.
    seq: u64,
    /// That record, once `batch` does not have it any more.
    before: Option<Slot>,
    /// Not here while another thread reads.
    reader: Option<Box<GvcfReader>>,
    ahead: Option<Batch>,
}

impl Track {
    /// The last record that started.
    fn current(&self) -> Option<Slot> {
        match (self.next.checked_sub(1), &self.batch) {
            (Some(i), Some(batch)) => Some(Slot {
                batch: batch.clone(),
                at: i as u32,
                seq: self.seq,
            }),
            _ => self.before.clone(),
        }
    }

    fn key(&self) -> Option<u64> {
        self.batch.as_ref()?.keys.get(self.next).copied()
    }
}

/// A place where a variant starts, with the last record of each group of samples there.
struct Site {
    at: Place,
    records: Vec<Option<Slot>>,
}

enum Job {
    Read(usize, Box<GvcfReader>),
    Sites(usize, Vec<Site>),
}

enum Out<R> {
    Read(usize, Box<GvcfReader>, Batch),
    Sites(usize, Vec<R>),
}

/// Do `work` on every merged record that has an ALT to genotype, one thread per
/// worker, and hand what comes of them to `write` in order.
pub(super) fn sweep<W: Send, R: Send>(
    readers: Vec<GvcfReader>,
    groups: Vec<usize>,
    intervals: Option<&[Interval]>,
    workers: &mut [(Merger, W)],
    work: impl Fn(&mut W, &Rec) -> Result<Option<R>, Error> + Sync,
    write: impl FnMut(R) -> Result<(), Error>,
) -> Result<(), Error> {
    let several = |r: &GvcfReader| r.samples.len() != 1;
    let contigs = |v: &[Interval]| v.windows(2).any(|w| w[0].0 != w[1].0);
    if readers.iter().any(several) || intervals.is_some_and(contigs) {
        return Err(Unusual.into());
    }
    let n = readers.len();
    let names = Mutex::<Names>::default();
    let jobs = Jobs::default();
    let run = |(merger, w): &mut (Merger, W), job: Job| -> Result<Out<R>, Error> {
        Ok(match job {
            Job::Read(i, mut reader) => {
                let batch = reader.next_batch()?;
                Out::Read(i, reader, batch)
            }
            Job::Sites(number, sites) => {
                let mut made = Vec::with_capacity(sites.len());
                for x in sites {
                    // A record leaves where it ends, if a line does.
                    let leaves = |end| inside(intervals, end);
                    let rec = merger.site(x.at, x.records, &names, leaves)?;
                    made.extend(work(w, &rec)?);
                    merger.line = rec.into_line();
                }
                Out::Sites(number, made)
            }
        })
    };
    let (own, others) = workers.split_first_mut().unwrap();
    let helpers = others.len();
    std::thread::scope(|s| {
        let (send, done) = mpsc::channel();
        for w in others {
            let (send, jobs, run) = (send.clone(), &jobs, &run);
            s.spawn(move || {
                while let Some(job) = jobs.wait() {
                    // A panic must not leave the others waiting.
                    let out = std::panic::catch_unwind(AssertUnwindSafe(|| run(w, job)))
                        .unwrap_or_else(|_| Err("a merging thread panicked".into()));
                    if send.send(out).is_err() {
                        return;
                    }
                }
            });
        }
        drop(send);
        let mut sweeper = Sweeper {
            tracks: Vec::with_capacity(n),
            groups,
            intervals,
            helpers,
            jobs: &jobs,
            done,
            run: |job| run(own, job),
            write,
            ready: BTreeMap::new(),
            sent: 0,
            written: 0,
        };
        let result = sweeper.all(readers);
        jobs.close();
        result
    })
}

/// The thread that goes over the records. Their order decides that of the ALT
/// alleles and depends on all records before, so there is only one.
struct Sweeper<'a, R, Run, Write> {
    tracks: Vec<Track>,
    /// The group of each input's samples.
    groups: Vec<usize>,
    intervals: Option<&'a [Interval]>,
    /// How many other threads there are.
    helpers: usize,
    jobs: &'a Jobs,
    done: mpsc::Receiver<Result<Out<R>, Error>>,
    /// Does a job on this thread.
    run: Run,
    write: Write,
    /// Pieces that are done before an earlier one.
    ready: BTreeMap<usize, Vec<R>>,
    sent: usize,
    written: usize,
}

impl<R, Run, Write> Sweeper<'_, R, Run, Write>
where
    Run: FnMut(Job) -> Result<Out<R>, Error>,
    Write: FnMut(R) -> Result<(), Error>,
{
    fn all(&mut self, readers: Vec<GvcfReader>) -> Result<(), Error> {
        let n = readers.len();
        for reader in readers {
            self.tracks.push(Track {
                batch: None,
                next: 0,
                seq: 0,
                before: None,
                reader: Some(Box::new(reader)),
                ahead: None,
            });
        }
        if self.helpers > 0 {
            (0..n).for_each(|i| self.read_ahead(i));
        }
        let mut heap = Heap::default();
        for i in 0..n {
            self.advance(i)?;
            if let Some(key) = self.tracks[i].key() {
                heap.offer(key >> 1, i);
            }
        }
        let in_piece = (COLUMNS / n).clamp(1, SITES);
        let mut sites = Vec::new();
        let mut seq = 0;
        // For each group the input that started its last record, and where.
        let count = self.groups.iter().max().map_or(0, |n| n + 1);
        let mut last: Vec<(usize, u64)> = vec![(0, u64::MAX); count];
        for (i, &group) in self.groups.iter().enumerate().rev() {
            last[group].0 = i;
        }
        while let Some(place) = heap.head() {
            let mut variant = false;
            while heap.head() == Some(place) {
                let i = heap.poll().expect("an input is queued");
                let before = std::mem::replace(&mut last[self.groups[i]], (i, place));
                if before.1 == place {
                    return Err(Unusual.into());
                }
                let t = &mut self.tracks[i];
                let batch = t.batch.as_ref().expect("a record is queued");
                variant |= batch.keys[t.next] & 1 == 1;
                t.seq = seq;
                seq += 1;
                t.next += 1;
                let mut next = batch.keys.get(t.next).copied();
                if next.is_none() {
                    self.advance(i)?;
                    next = self.tracks[i].key();
                }
                if let Some(key) = next {
                    heap.offer(key >> 1, i);
                }
            }
            if !variant {
                continue;
            }
            let at = ((place >> 40) as usize, (place & ((1 << 40) - 1)) as i64);
            // Outside the intervals a line ends only where a record follows.
            if inside(self.intervals, at) || heap.head() == Some(place + 1) {
                let records = last.iter().map(|x| self.tracks[x.0].current()).collect();
                sites.push(Site { at, records });
                if sites.len() == in_piece {
                    self.send(std::mem::take(&mut sites))?;
                }
            }
        }
        if !sites.is_empty() {
            self.send(sites)?;
        }
        while self.written < self.sent {
            self.step()?;
        }
        Ok(())
    }

    /// Go on to the next records of an input whose batch is through.
    fn advance(&mut self, i: usize) -> Result<(), Error> {
        let t = &mut self.tracks[i];
        t.before = t.current();
        t.next = 0;
        if t.batch.take().is_some_and(|b| b.ended) {
            return Ok(());
        }
        if self.helpers == 0 {
            let reader = t.reader.take().expect("the reader is here");
            let out = (self.run)(Job::Read(i, reader))?;
            self.take(out)?;
        }
        while self.tracks[i].ahead.is_none() {
            self.step()?;
        }
        self.tracks[i].batch = self.tracks[i].ahead.take().map(Arc::new);
        if self.helpers > 0 {
            self.read_ahead(i);
        }
        Ok(())
    }

    fn read_ahead(&mut self, i: usize) {
        let t = &mut self.tracks[i];
        if t.batch.as_ref().is_none_or(|b| !b.ended)
            && let Some(reader) = t.reader.take()
        {
            self.jobs.push(Job::Read(i, reader));
        }
    }

    fn send(&mut self, sites: Vec<Site>) -> Result<(), Error> {
        let job = Job::Sites(self.sent, sites);
        self.sent += 1;
        if self.helpers == 0 {
            let out = (self.run)(job)?;
            return self.take(out);
        }
        self.jobs.push(job);
        while let Ok(out) = self.done.try_recv() {
            self.take(out?)?;
        }
        while self.sent - self.written > 4 * (self.helpers + 1) {
            self.step()?;
        }
        Ok(())
    }

    /// Do a job, or wait for one to be done.
    fn step(&mut self) -> Result<(), Error> {
        let out = match self.done.try_recv() {
            Ok(out) => out,
            Err(_) => match self.jobs.take() {
                Some(job) => (self.run)(job),
                None => self.done.recv().map_err(|_| "a merging thread stopped")?,
            },
        };
        self.take(out?)
    }

    fn take(&mut self, out: Out<R>) -> Result<(), Error> {
        match out {
            Out::Read(i, reader, batch) => {
                self.tracks[i].reader = Some(reader);
                self.tracks[i].ahead = Some(batch);
            }
            Out::Sites(n, made) => {
                self.ready.insert(n, made);
                while let Some(made) = self.ready.remove(&self.written) {
                    made.into_iter().try_for_each(&mut self.write)?;
                    self.written += 1;
                }
            }
        }
        Ok(())
    }
}

/// Whether a place is in the intervals, if there are any.
fn inside(intervals: Option<&[Interval]>, (tid, pos): Place) -> bool {
    intervals.is_none_or(|v| {
        let i = v.partition_point(|x| (x.0, x.2) <= (tid, pos));
        v.get(i).is_some_and(|x| x.0 == tid && x.1 <= pos)
    })
}

/// Jobs waiting for a thread.
#[derive(Default)]
struct Jobs {
    state: Mutex<(VecDeque<Job>, bool)>,
    more: Condvar,
}

impl Jobs {
    fn push(&self, job: Job) {
        self.state.lock().unwrap().0.push_back(job);
        self.more.notify_one();
    }

    fn take(&self) -> Option<Job> {
        self.state.lock().unwrap().0.pop_front()
    }

    /// The next job, or `None` once closed.
    fn wait(&self) -> Option<Job> {
        let mut state = self.state.lock().unwrap();
        loop {
            if state.1 {
                return None;
            }
            if let Some(job) = state.0.pop_front() {
                return Some(job);
            }
            state = self.more.wait(state).unwrap();
        }
    }

    /// Drop what is waiting and let the threads end.
    fn close(&self) {
        let mut state = self.state.lock().unwrap_or_else(|e| e.into_inner());
        state.0.clear();
        state.1 = true;
        self.more.notify_all();
    }
}
