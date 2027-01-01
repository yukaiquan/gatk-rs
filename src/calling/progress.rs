//! How far a run is, told on standard error every few seconds, and which regions took
//! it longest.
use super::io::{Contig, Interval};
use std::collections::HashMap;
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{JoinHandle, ThreadId};
use std::time::{Duration, Instant};

/// A region counts as slow from here on, or when it took a hundredth of the run.
const SLOW: Duration = Duration::from_secs(1);
/// What took less is not kept at all.
const QUICK: Duration = Duration::from_millis(50);
/// How many slow regions are listed.
const LISTED: usize = 10;

/// Tells how far a run is until it is dropped.
pub struct Progress {
    state: Arc<State>,
    teller: Mutex<Option<JoinHandle<()>>>,
}

struct State {
    started: Instant,
    /// The time between two lines.
    every: Duration,
    names: Vec<String>,
    lengths: Vec<i64>,
    /// What the run goes over, or nothing when only the input knows.
    spans: Vec<Interval>,
    now: Mutex<Now>,
    ended: Condvar,
}

#[derive(Default)]
struct Now {
    /// Everything before it is written.
    reached: Option<(usize, i64)>,
    /// The region each thread works on.
    busy: HashMap<ThreadId, Region>,
    /// The slowest regions, and how long each took.
    slow: Vec<(Duration, Region)>,
    ended: bool,
}

/// A region as it is called.
#[derive(Clone, Copy)]
struct Region {
    tid: usize,
    start: i64,
    end: i64,
    reads: usize,
    since: Instant,
}

impl Progress {
    /// Tell it `every` so often, for a run over `spans`, if that is known.
    pub fn start(every: Duration, contigs: &[Contig], spans: &[Interval]) -> Self {
        let state = Arc::new(State {
            started: Instant::now(),
            every,
            names: contigs.iter().map(|c| c.name.clone()).collect(),
            lengths: contigs.iter().map(|c| c.len).collect(),
            spans: spans.to_vec(),
            now: Mutex::default(),
            ended: Condvar::new(),
        });
        let own = Arc::clone(&state);
        let teller = std::thread::spawn(move || {
            let mut now = own.now.lock().unwrap();
            let mut next = own.started + own.every;
            while !now.ended {
                let wait = next.saturating_duration_since(Instant::now());
                if wait.is_zero() {
                    eprintln!("{}", own.line(&now));
                    next += own.every;
                    continue;
                }
                now = own.ended.wait_timeout(now, wait).unwrap().0;
            }
        });
        Self {
            state,
            teller: Mutex::new(Some(teller)),
        }
    }

    /// Everything before `pos` is written.
    pub fn reached(&self, tid: usize, pos: i64) {
        self.state.now.lock().unwrap().reached = Some((tid, pos));
    }

    /// Time `work` on a region.
    pub fn region<T>(
        &self,
        (tid, start, end): Interval,
        reads: usize,
        work: impl FnOnce() -> T,
    ) -> T {
        let own = std::thread::current().id();
        let since = Instant::now();
        let region = Region {
            tid,
            start,
            end,
            reads,
            since,
        };
        self.state.now.lock().unwrap().busy.insert(own, region);
        let done = work();
        let mut now = self.state.now.lock().unwrap();
        now.busy.remove(&own);
        let took = since.elapsed();
        if took >= QUICK {
            now.slow(took, region);
        }
        done
    }

    /// The run is complete. A short one has nothing to say.
    pub fn finish(&self) {
        self.end();
        let took = self.state.started.elapsed();
        if took < self.state.every {
            return;
        }
        eprintln!("progress: done in {}", duration(took));
        let now = self.state.now.lock().unwrap();
        let slow = (now.slow.iter()).take_while(|x| x.0 >= SLOW.min(took / 100));
        for (i, (took, region)) in slow.enumerate() {
            if i == 0 {
                eprintln!("The regions that took longest:");
            }
            let Region { reads, .. } = region;
            let place = self.state.place(region);
            eprintln!("  {place}  {} for {reads} reads", duration(*took));
        }
    }

    fn end(&self) {
        if let Ok(mut now) = self.state.now.lock() {
            now.ended = true;
        }
        self.state.ended.notify_all();
        let teller = self.teller.lock().ok().and_then(|mut x| x.take());
        if let Some(teller) = teller {
            let _ = teller.join();
        }
    }
}

impl Drop for Progress {
    fn drop(&mut self) {
        self.end();
    }
}

impl Now {
    /// Keep a slow region, if it is one of the slowest. One that was called twice counts
    /// with the longer time.
    fn slow(&mut self, took: Duration, region: Region) {
        let same = |x: &Region| (x.tid, x.start) == (region.tid, region.start);
        match self.slow.iter_mut().find(|x| same(&x.1)) {
            Some(known) => known.0 = known.0.max(took),
            None => self.slow.push((took, region)),
        }
        self.slow.sort_by_key(|x| std::cmp::Reverse(x.0));
        self.slow.truncate(LISTED);
    }
}

impl State {
    fn place(&self, region: &Region) -> String {
        let Region {
            tid, start, end, ..
        } = *region;
        format!("{}:{}-{end}", self.names[tid], start + 1)
    }

    /// One line on how far it is.
    fn line(&self, now: &Now) -> String {
        let mut line = match now.reached {
            None => "progress: starting".to_owned(),
            Some((tid, pos)) => {
                let name = &self.names[tid];
                let share = self.share(tid, pos);
                format!("progress: {name}:{pos}, {share}")
            }
        };
        line += &format!(", {}", duration(self.started.elapsed()));
        // What holds it up.
        let first = now.busy.values().min_by_key(|x| x.since);
        if let Some(x) = first.filter(|x| x.since.elapsed() >= self.every.max(SLOW)) {
            let (place, took) = (self.place(x), duration(x.since.elapsed()));
            line += &format!("; {took} so far on {place} with {} reads", x.reads);
        }
        line
    }

    /// How much of the run lies before a place, or of its contig.
    fn share(&self, tid: usize, pos: i64) -> String {
        let percent = |part: i64, all: i64| format!("{:.1}%", 100.0 * part as f64 / all as f64);
        if self.spans.is_empty() {
            let (name, len) = (&self.names[tid], self.lengths[tid]);
            return format!("{} of {name}", percent(pos.min(len), len.max(1)));
        }
        let (mut part, mut all) = (0, 0);
        for &(t, start, end) in &self.spans {
            all += end - start;
            part += match (t, start) < (tid, pos) {
                true if t == tid => end.min(pos) - start,
                true => end - start,
                false => 0,
            };
        }
        percent(part, all.max(1))
    }
}

fn duration(x: Duration) -> String {
    let seconds = x.as_secs_f64();
    match seconds {
        _ if seconds < 90.0 => format!("{seconds:.1} s"),
        _ if seconds < 5400.0 => format!("{:.1} min", seconds / 60.0),
        _ => format!("{:.1} h", seconds / 3600.0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_line_says_how_much_is_done() {
        let contigs = [Contig::new("a", 1_000), Contig::new("b", 3_000)];
        let hour = Duration::from_secs(3_600);
        let run = |spans: &[Interval]| Progress::start(hour, &contigs, spans);
        let all = run(&[(0, 0, 1_000), (1, 0, 3_000)]);
        let line = |x: &Progress| x.state.line(&x.state.now.lock().unwrap());
        assert!(line(&all).starts_with("progress: starting, 0.0 s"));
        all.reached(1, 1_000);
        assert!(line(&all).starts_with("progress: b:1000, 50.0%, "));
        let some = run(&[(0, 100, 200), (1, 0, 100), (1, 500, 700)]);
        some.reached(1, 600);
        assert!(line(&some).contains(" 75.0%,"));
        let unknown = run(&[]);
        unknown.reached(1, 600);
        assert!(line(&unknown).contains(" 20.0% of b,"));
    }

    #[test]
    fn the_slowest_regions_are_kept() {
        let mut now = Now::default();
        let region = |start| Region {
            tid: 0,
            start,
            end: start + 9,
            reads: 1,
            since: Instant::now(),
        };
        for i in 0..30 {
            now.slow(Duration::from_secs(i), region(i as i64));
        }
        now.slow(Duration::from_secs(40), region(25));
        let kept: Vec<i64> = now.slow.iter().map(|x| x.1.start).collect();
        assert_eq!(kept, [25, 29, 28, 27, 26, 24, 23, 22, 21, 20]);
        assert_eq!(duration(Duration::from_secs(100)), "1.7 min");
    }
}
