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
    /// Records from before that still take part, in merge order, with their group.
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
    /// What stands for an input here: the group of its samples.
    groups: Vec<usize>,
    queue: MergeQueue,
    /// Records in a piece.
    records: usize,
    walk: Walk,
    /// The records `walk` holds.
    live: Vec<(usize, Record)>,
    names: Arc<Mutex<Names>>,
    /// `names` as the last piece got it.
    shared: Arc<Names>,
    /// How many pieces there have been.
    cut: usize,
    done: bool,
}

impl Cutter {
    pub fn new(
        mut readers: Vec<GvcfReader>,
        groups: Vec<usize>,
        intervals: Option<Vec<(usize, i64, i64)>>,
        break_at: i64,
        records: usize,
    ) -> Result<Self, Error> {
        let names = Arc::<Mutex<Names>>::default();
        Ok(Self {
            queue: MergeQueue::new(&mut readers, &names)?,
            walk: Walk::new(
                groups.iter().max().map_or(0, |n| n + 1),
                intervals,
                break_at,
            ),
            readers,
            groups,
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

    fn next(&mut self, source: &mut impl Source) -> Result<Option<Piece>, Error> {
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
                let next = self.queue.pop(source)?;
                let (input, x) = next.expect("a record is queued");
                let input = self.groups[input];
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

/// Where the merge gets the records of its inputs from.
pub(super) trait Source {
    /// The next record of an input.
    fn next(&mut self, input: usize) -> Result<Option<Record>, Error>;
}

/// Reads them when they are needed.
struct Here {
    readers: Vec<GvcfReader>,
    names: Arc<Mutex<Names>>,
    /// Line buffers of finished records, for new ones.
    spare: Vec<Vec<u8>>,
}

impl Source for Here {
    fn next(&mut self, input: usize) -> Result<Option<Record>, Error> {
        let reader = &mut self.readers[input];
        reader.recycle(&mut self.spare);
        reader.next_in_merge(&self.names)
    }
}

/// How many records of an input are read at a time.
const READ: usize = 128;

/// What threads share to read the inputs.
struct Shared {
    readers: Vec<Mutex<GvcfReader>>,
    names: Arc<Mutex<Names>>,
    spare: Mutex<Vec<Vec<u8>>>,
    jobs: Jobs,
}

/// Records of an input, read ahead.
struct Batch {
    records: Vec<Record>,
    /// Whether more may follow, and if not, why reading stopped.
    more: bool,
    failed: Option<Error>,
}

impl Shared {
    fn read(&self, input: usize) -> Batch {
        let mut batch = Batch {
            records: Vec::with_capacity(READ),
            more: true,
            failed: None,
        };
        let mut reader = self.readers[input].lock().unwrap();
        let mut spare = {
            let mut all = self.spare.lock().unwrap();
            let from = all.len().saturating_sub(READ / 8);
            all.split_off(from)
        };
        while batch.more && batch.records.len() < READ {
            reader.recycle(&mut spare);
            match reader.next_in_merge(&self.names) {
                Ok(Some(x)) => batch.records.push(x),
                Ok(None) => batch.more = false,
                Err(e) => (batch.more, batch.failed) = (false, Some(e)),
            }
        }
        self.spare.lock().unwrap().append(&mut spare);
        batch
    }
}

/// An input whose records other threads read ahead.
#[derive(Default)]
struct Input {
    now: std::vec::IntoIter<Record>,
    then: Option<Batch>,
    /// After `now`.
    ended: bool,
    failed: Option<Error>,
}

/// Has the other threads read ahead.
struct Ahead<'a> {
    shared: &'a Shared,
    inputs: Vec<Input>,
    read: mpsc::Receiver<(usize, Batch)>,
}

impl Ahead<'_> {
    fn put(&mut self, (input, batch): (usize, Batch)) {
        self.inputs[input].then = Some(batch);
    }
}

impl Source for Ahead<'_> {
    fn next(&mut self, input: usize) -> Result<Option<Record>, Error> {
        loop {
            let x = &mut self.inputs[input];
            if let Some(record) = x.now.next() {
                return Ok(Some(record));
            }
            if let Some(e) = x.failed.take() {
                return Err(e);
            }
            if x.ended {
                return Ok(None);
            }
            let Some(batch) = x.then.take() else {
                // It may be there, wait for a thread, or be with one.
                let read = match self.read.try_recv() {
                    Ok(read) => read,
                    Err(_) if self.shared.jobs.claim(input) => (input, self.shared.read(input)),
                    Err(_) => self.read.recv().map_err(|_| "a reading thread stopped")?,
                };
                self.put(read);
                continue;
            };
            x.now = batch.records.into_iter();
            (x.ended, x.failed) = (!batch.more, batch.failed);
            if batch.more {
                self.shared.jobs.push(Job::Read(input));
            }
        }
    }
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
    let readers = std::mem::take(&mut cutter.readers);
    let names = Arc::clone(&cutter.names);
    // Buffers to keep: no more than a piece needs.
    let most = 2 * cutter.records;
    if others.is_empty() {
        let mut source = Here {
            readers,
            names,
            spare: Vec::new(),
        };
        while let Some(piece) = cutter.next(&mut source)? {
            let x = work(own, piece)?;
            write(x.made)?;
            reuse(&mut source.spare, x.spent, most);
        }
        return Ok(());
    }
    // Pieces read ahead of the ones being merged.
    let ahead = 2 * (others.len() + 1);
    let inputs = readers.len();
    let shared = Shared {
        readers: readers.into_iter().map(Mutex::new).collect(),
        names,
        spare: Mutex::default(),
        jobs: Jobs::default(),
    };
    for input in 0..inputs {
        shared.jobs.push(Job::Read(input));
    }
    std::thread::scope(|s| {
        let (send, done) = mpsc::channel();
        let (send_read, read) = mpsc::channel();
        for w in others {
            let (send, send_read) = (send.clone(), send_read.clone());
            let (shared, work) = (&shared, &work);
            s.spawn(move || {
                while let Some(job) = shared.jobs.wait() {
                    // A panic must not leave the others waiting.
                    let sent = match job {
                        Job::Read(input) => {
                            let batch = AssertUnwindSafe(|| shared.read(input));
                            let batch = std::panic::catch_unwind(batch).unwrap_or_else(|_| Batch {
                                records: Vec::new(),
                                more: false,
                                failed: Some("a reading thread panicked".into()),
                            });
                            send_read.send((input, batch)).is_ok()
                        }
                        Job::Merge(n, piece) => {
                            let done =
                                std::panic::catch_unwind(AssertUnwindSafe(|| work(w, piece)))
                                    .unwrap_or_else(|_| Err("a merging thread panicked".into()));
                            send.send((n, done)).is_ok()
                        }
                    };
                    if !sent {
                        return;
                    }
                }
            });
        }
        drop((send, send_read));
        let source = Ahead {
            shared: &shared,
            inputs: (0..inputs).map(|_| Input::default()).collect(),
            read,
        };
        let own = |piece| work(own, piece);
        let result = hand_out(cutter, source, own, &mut write, &done, ahead);
        shared.jobs.close();
        result
    })
}

/// Take back buffers, but have no more than `most`.
fn reuse(spare: &mut Vec<Vec<u8>>, mut spent: Vec<Vec<u8>>, most: usize) {
    spent.truncate(most.saturating_sub(spare.len()));
    spare.append(&mut spent);
}

/// Cut pieces for the other threads, do some on this one and write what is
/// done in order.
fn hand_out<R>(
    cutter: &mut Cutter,
    mut source: Ahead,
    mut own: impl FnMut(Piece) -> Result<Done<R>, Error>,
    write: &mut impl FnMut(R) -> Result<(), Error>,
    done: &mpsc::Receiver<(usize, Result<Done<R>, Error>)>,
    ahead: usize,
) -> Result<(), Error> {
    let shared = source.shared;
    let most = 2 * cutter.records;
    let mut ready: BTreeMap<usize, Done<R>> = BTreeMap::new();
    let (mut cut, mut written, mut all_cut) = (0, 0, false);
    loop {
        while let Some(x) = ready.remove(&written) {
            write(x.made)?;
            reuse(&mut shared.spare.lock().unwrap(), x.spent, most);
            written += 1;
        }
        if all_cut && written == cut {
            return Ok(());
        }
        if !all_cut && cut - written < ahead {
            match cutter.next(&mut source)? {
                Some(piece) => {
                    shared.jobs.push(Job::Merge(cut, piece));
                    cut += 1;
                }
                None => all_cut = true,
            }
        } else {
            // Enough is waiting: help, or wait for the others.
            let (n, x) = match shared.jobs.take() {
                Some(Job::Merge(n, piece)) => (n, own(piece)),
                Some(Job::Read(input)) => {
                    source.put((input, shared.read(input)));
                    continue;
                }
                None => done.recv().map_err(|_| "a merging thread stopped")?,
            };
            ready.insert(n, x?);
        }
        for (n, x) in done.try_iter() {
            ready.insert(n, x?);
        }
    }
}

enum Job {
    /// Read on in an input.
    Read(usize),
    /// Merge a piece, which has this place in the output.
    Merge(usize, Piece),
}

/// Jobs waiting for a thread.
#[derive(Default)]
struct Jobs {
    state: Mutex<JobState>,
    more: Condvar,
}

/// Reading goes first, since all else waits for it.
#[derive(Default)]
struct JobState {
    read: VecDeque<usize>,
    merge: VecDeque<(usize, Piece)>,
    closed: bool,
}

impl JobState {
    fn take(&mut self) -> Option<Job> {
        let read = self.read.pop_front().map(Job::Read);
        read.or_else(|| self.merge.pop_front().map(|(n, x)| Job::Merge(n, x)))
    }
}

impl Jobs {
    fn push(&self, job: Job) {
        let mut state = self.state.lock().unwrap();
        match job {
            Job::Read(input) => state.read.push_back(input),
            Job::Merge(n, piece) => state.merge.push_back((n, piece)),
        }
        drop(state);
        self.more.notify_one();
    }

    fn take(&self) -> Option<Job> {
        self.state.lock().unwrap().take()
    }

    /// Take the job to read `input`, if no thread has it yet.
    fn claim(&self, input: usize) -> bool {
        let read = &mut self.state.lock().unwrap().read;
        let found = read.iter().position(|&x| x == input);
        found.is_some_and(|i| read.remove(i).is_some())
    }

    /// The next job, or `None` once closed.
    fn wait(&self) -> Option<Job> {
        let mut state = self.state.lock().unwrap();
        loop {
            if state.closed {
                return None;
            }
            if let Some(x) = state.take() {
                return Some(x);
            }
            state = self.more.wait(state).unwrap();
        }
    }

    /// Drop what is waiting and let the threads end.
    fn close(&self) {
        let mut state = self.state.lock().unwrap_or_else(|e| e.into_inner());
        state.read.clear();
        state.merge.clear();
        state.closed = true;
        self.more.notify_all();
    }
}
