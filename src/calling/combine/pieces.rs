//! Cuts the merge into pieces, so that several threads can work on it.
use super::queue::MergeQueue;
use super::record::{Names, Record};
use super::walk::{Held, Step, Walk};
use crate::calling::gvcf::GvcfReader;
use crate::calling::io::Error;
use std::collections::{BTreeMap, VecDeque};
use std::panic::AssertUnwindSafe;
use std::sync::{Arc, Condvar, Mutex, mpsc};

/// A stretch of the merge that can be written on its own.
pub(super) struct Piece {
    /// Its place among the pieces.
    pub number: usize,
    /// Records from before that still take part, in merge order.
    pub live: Vec<(usize, Record)>,
    /// The records that start in it, in merge order.
    pub records: VecDeque<(usize, Record)>,
    /// The FORMAT columns up to here.
    pub names: Arc<Names>,
    pub steps: Vec<Step>,
}

/// Reads the inputs in merge order and cuts the merge into pieces. The order
/// of records that start together depends on all records before them, so this
/// part runs on one thread.
pub(super) struct Cutter {
    readers: Vec<GvcfReader>,
    queue: MergeQueue,
    /// Line buffers of finished records, for new ones.
    spare: Vec<Vec<u8>>,
    /// Records in a piece.
    records: usize,
    walk: Walk,
    /// The records `walk` holds.
    live: Vec<(usize, Record)>,
    names: Mutex<Names>,
    /// `names` as the last piece got it.
    shared: Arc<Names>,
    /// How many pieces there have been.
    cut: usize,
    done: bool,
}

impl Cutter {
    pub fn new(
        mut readers: Vec<GvcfReader>,
        intervals: Option<Vec<(usize, i64, i64)>>,
        records: usize,
    ) -> Result<Self, Error> {
        let names = Mutex::default();
        Ok(Self {
            queue: MergeQueue::new(&mut readers, &names)?,
            walk: Walk::new(readers.len(), intervals),
            readers,
            spare: Vec::new(),
            records,
            live: Vec::new(),
            names,
            shared: Arc::default(),
            cut: 0,
            done: false,
        })
    }

    /// Whether records of one contig were held on the next.
    pub fn crossed(&self) -> bool {
        self.walk.crossed
    }

    /// Take back buffers, but no more than a piece needs.
    fn reuse(&mut self, mut spent: Vec<Vec<u8>>) {
        spent.truncate((2 * self.records).saturating_sub(self.spare.len()));
        self.spare.append(&mut spent);
    }

    fn next(&mut self) -> Result<Option<Piece>, Error> {
        if self.done {
            return Ok(None);
        }
        let live = std::mem::take(&mut self.live);
        let mut records = VecDeque::with_capacity(self.records + self.readers.len());
        let mut steps = Vec::with_capacity(4 * self.records);
        let mut new: Vec<Held> = Vec::new();
        // Cut only where a record starts and all that start with it follow.
        while records.len() < self.records {
            let Some(place) = self.queue.head() else {
                self.walk.finish(&mut steps);
                self.done = true;
                break;
            };
            new.clear();
            while self.queue.head() == Some(place) {
                let next = self
                    .queue
                    .pop(&mut self.readers, &self.names, &mut self.spare)?;
                let (input, x) = next.expect("a record is queued");
                new.push(Held {
                    input,
                    seq: x.seq(),
                    tid: x.tid(),
                    pos: x.pos(),
                    end: x.end(),
                    block: x.is_block(),
                });
                records.push_back((input, x));
            }
            self.walk.join(place, &new, &mut steps);
        }
        if self.walk.unsorted {
            return Err(
                "-L cuts through records on one contig and goes on to the next, which \
                        would give an unsorted file. GATK stops here too. Combine one contig \
                        at a time."
                    .into(),
            );
        }
        if !self.done {
            // What the walk still holds goes on into the next piece.
            let mut old = live.iter();
            let start = records.front().map_or(0, |x| x.1.seq());
            for x in &self.walk.held {
                let from = match x.seq.checked_sub(start) {
                    Some(i) => &records[i as usize],
                    None => old.find(|o| o.1.seq() == x.seq).expect("a held record"),
                };
                self.live.push(from.clone());
            }
        }
        let names = self.names.lock().unwrap();
        if self.shared.list.len() != names.list.len() {
            self.shared = Arc::new(names.clone());
        }
        self.cut += 1;
        Ok(Some(Piece {
            number: self.cut,
            live,
            records,
            names: self.shared.clone(),
            steps,
        }))
    }
}

/// What a piece became, and the line buffers of its records.
pub(super) struct Done<R> {
    pub made: R,
    pub spent: Vec<Vec<u8>>,
}

/// Do `work` on every piece, one thread per worker, and hand what they become
/// to `write` in order.
pub(super) fn run_pieces<W: Send, R: Send>(
    cutter: &mut Cutter,
    workers: &mut [W],
    work: impl Fn(&mut W, Piece) -> Result<Done<R>, Error> + Sync,
    mut write: impl FnMut(R) -> Result<(), Error>,
) -> Result<(), Error> {
    let (own, others) = workers.split_first_mut().unwrap();
    if others.is_empty() {
        while let Some(piece) = cutter.next()? {
            let x = work(own, piece)?;
            write(x.made)?;
            cutter.reuse(x.spent);
        }
        return Ok(());
    }
    // Pieces read ahead of the ones being merged.
    let ahead = 2 * (others.len() + 1);
    let jobs = Jobs::default();
    std::thread::scope(|s| {
        let (send, done) = mpsc::channel();
        for w in others {
            let (send, jobs, work) = (send.clone(), &jobs, &work);
            s.spawn(move || {
                while let Some((n, piece)) = jobs.wait() {
                    // A panic must not leave the others waiting.
                    let done = std::panic::catch_unwind(AssertUnwindSafe(|| work(w, piece)))
                        .unwrap_or_else(|_| Err("a merging thread panicked".into()));
                    if send.send((n, done)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(send);
        let own = |piece| work(own, piece);
        let result = hand_out(cutter, own, &mut write, &jobs, &done, ahead);
        jobs.close();
        result
    })
}

/// Cut pieces for the other threads, do some on this one and write what is
/// done in order.
fn hand_out<R>(
    cutter: &mut Cutter,
    mut own: impl FnMut(Piece) -> Result<Done<R>, Error>,
    write: &mut impl FnMut(R) -> Result<(), Error>,
    jobs: &Jobs,
    done: &mpsc::Receiver<(usize, Result<Done<R>, Error>)>,
    ahead: usize,
) -> Result<(), Error> {
    let mut ready: BTreeMap<usize, Done<R>> = BTreeMap::new();
    let (mut cut, mut written, mut all_cut) = (0, 0, false);
    loop {
        while let Some(x) = ready.remove(&written) {
            write(x.made)?;
            cutter.reuse(x.spent);
            written += 1;
        }
        if all_cut && written == cut {
            return Ok(());
        }
        if !all_cut && cut - written < ahead {
            match cutter.next()? {
                Some(piece) => {
                    jobs.push(cut, piece);
                    cut += 1;
                }
                None => all_cut = true,
            }
        } else {
            // Enough is waiting: help merge, or wait for the others.
            let (n, x) = match jobs.take() {
                Some((n, piece)) => (n, own(piece)),
                None => done.recv().map_err(|_| "a merging thread stopped")?,
            };
            ready.insert(n, x?);
        }
        for (n, x) in done.try_iter() {
            ready.insert(n, x?);
        }
    }
}

/// Pieces waiting for a thread, each with its place in the output.
#[derive(Default)]
struct Jobs {
    state: Mutex<JobState>,
    more: Condvar,
}

#[derive(Default)]
struct JobState {
    waiting: VecDeque<(usize, Piece)>,
    closed: bool,
}

impl Jobs {
    fn push(&self, n: usize, piece: Piece) {
        self.state.lock().unwrap().waiting.push_back((n, piece));
        self.more.notify_one();
    }

    fn take(&self) -> Option<(usize, Piece)> {
        self.state.lock().unwrap().waiting.pop_front()
    }

    /// The next piece, or `None` once closed.
    fn wait(&self) -> Option<(usize, Piece)> {
        let mut state = self.state.lock().unwrap();
        loop {
            if let Some(x) = state.waiting.pop_front() {
                return Some(x);
            }
            if state.closed {
                return None;
            }
            state = self.more.wait(state).unwrap();
        }
    }

    /// Drop what is waiting and let the threads end.
    fn close(&self) {
        let mut state = self.state.lock().unwrap_or_else(|e| e.into_inner());
        state.waiting.clear();
        state.closed = true;
        self.more.notify_all();
    }
}
