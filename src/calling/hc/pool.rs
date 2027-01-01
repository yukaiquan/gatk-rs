//! Worker threads, each with its own open files.
use super::HcConfig;
use super::activity::{Activity, activity_job};
use super::chunk::{Before, Called, call_chunk};
use super::input::{Ctx, Shared};
use crate::calling::crew::Crew;
use crate::calling::io::Error;
use crate::calling::pileup::Region;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::{Arc, mpsc};
use std::thread::JoinHandle;

/// A piece of work for one thread: small windows and chunks go together.
pub(super) enum Job {
    Activity(Vec<Window>),
    Call(Vec<Chunk>),
}

/// A window of the first pass.
#[derive(Clone)]
pub(super) struct Window {
    pub tid: usize,
    pub lo: i64,
    pub hi: i64,
    /// Look for crowded starts up to here (`hi`, or the end of the
    /// padded interval for its last window).
    pub last: i64,
}

/// Regions for the second pass: `regions[warm..]` are called. The `warm` regions
/// before them (the end of the previous chunk) are called only to rebuild the
/// upstream deletions.
#[derive(Clone)]
pub(super) struct Chunk {
    pub tid: usize,
    pub regions: Vec<Region>,
    pub warm: usize,
}

/// What came of each part of a job.
pub(super) enum Out {
    Activity(Vec<Activity>),
    Call(Vec<Called>),
}

type Answer = (usize, Result<Out, Error>);

pub(super) struct Pool {
    crew: Arc<Crew<(usize, Job)>>,
    done: mpsc::Receiver<Answer>,
    workers: Vec<JoinHandle<Result<(), Error>>>,
    /// Jobs sent so far, which numbers them, and those not received yet.
    sent: usize,
    running: usize,
}

impl Pool {
    pub fn start(
        reference: &Path,
        input: &[PathBuf],
        cfg: &HcConfig,
        shared: &Shared,
        threads: usize,
    ) -> Self {
        let crew: Arc<Crew<(usize, Job)>> = Arc::default();
        let (send, done) = mpsc::channel::<Answer>();
        // With one thread there is nobody who could help.
        if threads > 1 {
            crew.join();
        }
        let worker = |_| {
            let (crew, send) = (Arc::clone(&crew), send.clone());
            let (cfg, shared) = (cfg.clone(), shared.clone());
            let (reference, input) = (reference.to_path_buf(), input.to_vec());
            std::thread::spawn(move || {
                let mut ctx = Ctx::open(&reference, &input, shared)?;
                if threads > 1 {
                    crew.join();
                }
                while let Some((i, job)) = crew.next() {
                    // A panic must not leave the run waiting for this job.
                    let done = catch_unwind(AssertUnwindSafe(|| job.run(&mut ctx, &cfg)))
                        .unwrap_or_else(|_| Err("a worker thread panicked".into()));
                    let _ = send.send((i, done));
                }
                Ok(())
            })
        };
        Self {
            workers: (0..threads).map(worker).collect(),
            crew,
            done,
            sent: 0,
            running: 0,
        }
    }

    /// Whether every worker has a job, and one more waits for each.
    pub fn busy(&self) -> bool {
        self.running >= 2 * self.workers.len()
    }

    /// Whether no job is with them.
    pub fn idle(&self) -> bool {
        self.running == 0
    }

    /// Give a job to the workers. Returns its number.
    pub fn send(&mut self, job: Job) -> usize {
        self.crew.add((self.sent, job));
        self.sent += 1;
        self.running += 1;
        self.sent - 1
    }

    /// The next finished job: its number and result.
    pub fn receive(&mut self) -> Result<(usize, Out), Error> {
        let (i, out) = self.done.recv().map_err(|_| "worker pool stopped")?;
        self.running -= 1;
        Ok((i, out?))
    }

    /// Let the workers end, and return the first error one of them met.
    pub fn finish(self) -> Result<(), Error> {
        self.crew.close();
        let mut result = Ok(());
        for worker in self.workers {
            let ended = worker
                .join()
                .unwrap_or_else(|_| Err("worker thread panicked".into()));
            result = result.and(ended);
        }
        result
    }
}

/// Jobs of one kind that were sent, in order, with the results that came.
pub(super) struct Queue<J, T> {
    jobs: VecDeque<(usize, J, Option<T>)>,
}

impl<J, T> Queue<J, T> {
    pub fn new() -> Self {
        let jobs = VecDeque::new();
        Self { jobs }
    }
    pub fn len(&self) -> usize {
        self.jobs.len()
    }
    pub fn push(&mut self, number: usize, job: J) {
        self.jobs.push_back((number, job, None));
    }
    /// Keep a result until those before it have come.
    pub fn put(&mut self, number: usize, out: T) {
        if let Some(entry) = self.jobs.iter_mut().find(|x| x.0 == number) {
            entry.2 = Some(out);
        }
    }
    /// The oldest job, if its result has come.
    pub fn next(&mut self) -> Option<(J, T)> {
        self.jobs.front()?.2.as_ref()?;
        let (_, job, out) = self.jobs.pop_front()?;
        Some((job, out?))
    }
    /// Wait for the oldest job once more.
    pub fn again(&mut self, number: usize, job: J) {
        self.jobs.push_front((number, job, None));
    }
}

impl Job {
    fn run(self, ctx: &mut Ctx, cfg: &HcConfig) -> Result<Out, Error> {
        match self {
            Job::Activity(windows) => {
                let one = |w: Window| activity_job(ctx, cfg, w.tid, (w.lo, w.hi), w.last);
                let all: Result<_, _> = windows.into_iter().map(one).collect();
                all.map(Out::Activity)
            }
            Job::Call(chunks) => {
                let mut one =
                    |c: Chunk| call_chunk(ctx, cfg, c.tid, &c.regions, c.warm, Before::default());
                let all: Result<_, _> = chunks.into_iter().map(&mut one).collect();
                all.map(Out::Call)
            }
        }
    }
}
