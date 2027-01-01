//! Worker threads, each with its own open files.
use super::HcConfig;
use super::activity::{Activity, activity_job};
use super::chunk::{Before, Called, call_chunk};
use super::input::{Ctx, Shared};
use crate::calling::io::Error;
use crate::calling::pileup::Region;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;
use std::sync::{Arc, Mutex, mpsc};
use std::thread::JoinHandle;

#[derive(Clone)]
pub(super) enum Job {
    Activity {
        tid: usize,
        lo: i64,
        hi: i64,
        /// Look for crowded starts up to here (`hi`, or the end of the
        /// padded interval for its last window).
        last: i64,
    },
    /// Call `regions[warm..]`. The `warm` regions before them (the end of
    /// the previous chunk) are called only to rebuild the upstream deletions.
    Call {
        tid: usize,
        regions: Vec<Region>,
        warm: usize,
    },
}

pub(super) enum Out {
    Activity(Activity),
    Call(Called),
}

type Answer = (usize, Result<Out, Error>);

pub(super) struct Pool {
    tasks: mpsc::Sender<(usize, Job)>,
    done: mpsc::Receiver<Answer>,
    workers: Vec<JoinHandle<Result<(), Error>>>,
    /// Jobs sent so far, which numbers them, and those not received yet.
    sent: usize,
    running: usize,
}

impl Pool {
    pub fn start(
        reference: &Path,
        input: &Path,
        cfg: &HcConfig,
        shared: &Shared,
        threads: usize,
    ) -> Self {
        let (tasks, waiting) = mpsc::channel::<(usize, Job)>();
        let (send, done) = mpsc::channel::<Answer>();
        let waiting = Arc::new(Mutex::new(waiting));
        let worker = |_| {
            let (waiting, send) = (Arc::clone(&waiting), send.clone());
            let (cfg, shared) = (cfg.clone(), shared.clone());
            let (reference, input) = (reference.to_path_buf(), input.to_path_buf());
            std::thread::spawn(move || {
                let mut ctx = Ctx::open(&reference, &input, shared)?;
                loop {
                    let task = waiting.lock().unwrap().recv();
                    let Ok((i, job)) = task else {
                        return Ok(());
                    };
                    // A panic must not leave the run waiting for this job.
                    let done = catch_unwind(AssertUnwindSafe(|| job.run(&mut ctx, &cfg)))
                        .unwrap_or_else(|_| Err("a worker thread panicked".into()));
                    let _ = send.send((i, done));
                }
            })
        };
        Self {
            workers: (0..threads).map(worker).collect(),
            tasks,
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
    pub fn send(&mut self, job: Job) -> Result<usize, Error> {
        (self.tasks.send((self.sent, job))).map_err(|_| "worker pool stopped")?;
        self.sent += 1;
        self.running += 1;
        Ok(self.sent - 1)
    }

    /// The next finished job: its number and result.
    pub fn receive(&mut self) -> Result<(usize, Out), Error> {
        let (i, out) = self.done.recv().map_err(|_| "worker pool stopped")?;
        self.running -= 1;
        Ok((i, out?))
    }

    /// Let the workers end, and return the first error one of them met.
    pub fn finish(self) -> Result<(), Error> {
        drop(self.tasks);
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
pub(super) struct Queue<T> {
    jobs: VecDeque<(usize, Job, Option<T>)>,
}

impl<T> Queue<T> {
    pub fn new() -> Self {
        let jobs = VecDeque::new();
        Self { jobs }
    }
    pub fn len(&self) -> usize {
        self.jobs.len()
    }
    pub fn push(&mut self, number: usize, job: Job) {
        self.jobs.push_back((number, job, None));
    }
    /// Keep a result until those before it have come.
    pub fn put(&mut self, number: usize, out: T) {
        if let Some(entry) = self.jobs.iter_mut().find(|x| x.0 == number) {
            entry.2 = Some(out);
        }
    }
    /// The oldest job, if its result has come.
    pub fn next(&mut self) -> Option<(Job, T)> {
        self.jobs.front()?.2.as_ref()?;
        let (_, job, out) = self.jobs.pop_front()?;
        Some((job, out?))
    }
    /// Wait for the oldest job once more.
    pub fn again(&mut self, number: usize, job: Job) {
        self.jobs.push_front((number, job, None));
    }
}

impl Job {
    fn run(self, ctx: &mut Ctx, cfg: &HcConfig) -> Result<Out, Error> {
        match self {
            Job::Activity { tid, lo, hi, last } => {
                activity_job(ctx, cfg, tid, (lo, hi), last).map(Out::Activity)
            }
            Job::Call { tid, regions, warm } => {
                call_chunk(ctx, cfg, tid, &regions, warm, Before::default()).map(Out::Call)
            }
        }
    }
}
