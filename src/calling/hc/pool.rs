//! Worker threads, each with its own open files.
use super::HcConfig;
use super::activity::{Activity, activity_job};
use super::chunk::{Called, call_chunk};
use super::input::{Ctx, Shared};
use crate::calling::io::Error;
use crate::calling::pileup::Region;
use std::collections::BTreeMap;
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
type Task = (usize, Job, mpsc::Sender<Answer>);

pub(super) struct Pool {
    tasks: mpsc::Sender<Task>,
    workers: Vec<JoinHandle<Result<(), Error>>>,
}

impl Pool {
    pub fn start(
        reference: &Path,
        input: &Path,
        cfg: &HcConfig,
        shared: &Shared,
        threads: usize,
    ) -> Self {
        let (tasks, waiting) = mpsc::channel::<Task>();
        let waiting = Arc::new(Mutex::new(waiting));
        let worker = |_| {
            let waiting = Arc::clone(&waiting);
            let (cfg, shared) = (cfg.clone(), shared.clone());
            let (reference, input) = (reference.to_path_buf(), input.to_path_buf());
            std::thread::spawn(move || {
                let mut ctx = Ctx::open(&reference, &input, shared)?;
                loop {
                    let task = waiting.lock().unwrap().recv();
                    let Ok((i, job, back)) = task else {
                        return Ok(());
                    };
                    let _ = back.send((i, job.run(&mut ctx, &cfg)));
                }
            })
        };
        Self {
            workers: (0..threads).map(worker).collect(),
            tasks,
        }
    }

    /// Run `jobs` on the pool and hand results to `sink` in job order.
    pub fn run_ordered(
        &self,
        jobs: Vec<Job>,
        mut sink: impl FnMut(Out, Job) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let n = jobs.len();
        let mut kept: Vec<Option<Job>> = jobs.iter().map(|j| Some(j.clone())).collect();
        let (send, done) = mpsc::channel::<Answer>();
        let mut pending: BTreeMap<usize, Out> = BTreeMap::new();
        let mut next = 0usize;
        let mut sent = 0usize;
        let mut jobs = jobs.into_iter().enumerate();
        let max_in_flight = self.workers.len() * 3;
        while next < n {
            while sent < n && sent - next < max_in_flight {
                let (i, job) = jobs.next().unwrap();
                self.tasks
                    .send((i, job, send.clone()))
                    .map_err(|_| "worker pool stopped")?;
                sent += 1;
            }
            let (i, r) = done.recv().map_err(|_| "worker pool stopped")?;
            pending.insert(i, r?);
            while let Some(out) = pending.remove(&next) {
                sink(out, kept[next].take().unwrap())?;
                next += 1;
            }
        }
        Ok(())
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

impl Job {
    fn run(self, ctx: &mut Ctx, cfg: &HcConfig) -> Result<Out, Error> {
        match self {
            Job::Activity { tid, lo, hi, last } => {
                activity_job(ctx, cfg, tid, (lo, hi), last).map(Out::Activity)
            }
            Job::Call { tid, regions, warm } => {
                call_chunk(ctx, cfg, tid, &regions, warm, Vec::new()).map(Out::Call)
            }
        }
    }
}
