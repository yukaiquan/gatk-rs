//! The threads of a run: each takes one task after the other, and those without one
//! help a thread whose task is so large that it shares it out.
use std::cell::RefCell;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};

/// Tasks that wait for a thread, and work that a thread has shared out.
pub struct Crew<T> {
    todo: Mutex<Todo<T>>,
    changed: Condvar,
}

struct Todo<T> {
    tasks: VecDeque<T>,
    shared: Vec<Arc<dyn Pieces>>,
    closed: bool,
}

impl<T> Default for Crew<T> {
    fn default() -> Self {
        Self {
            todo: Mutex::new(Todo {
                tasks: VecDeque::new(),
                shared: Vec::new(),
                closed: false,
            }),
            changed: Condvar::new(),
        }
    }
}

impl<T: Send + 'static> Crew<T> {
    pub fn add(&self, task: T) {
        self.todo.lock().unwrap().tasks.push_back(task);
        self.changed.notify_one();
    }

    /// No more tasks will come.
    pub fn close(&self) {
        self.todo.lock().unwrap().closed = true;
        self.changed.notify_all();
    }

    /// The next task for this thread, which helps others until there is one. `None`
    /// when all is done.
    pub fn next(&self) -> Option<T> {
        let mut todo = self.todo.lock().unwrap();
        loop {
            // What is shared out holds up the tasks after it, so it goes first.
            todo.shared.retain(|work| work.left());
            if let Some(work) = todo.shared.first().cloned() {
                drop(todo);
                while work.one() {}
                todo = self.todo.lock().unwrap();
                continue;
            }
            if let Some(task) = todo.tasks.pop_front() {
                return Some(task);
            }
            if todo.closed {
                return None;
            }
            todo = self.changed.wait(todo).unwrap();
        }
    }

    /// Let what this thread shares out from now on be done by the crew.
    pub fn join(self: &Arc<Self>) {
        let crew: Arc<dyn Hands> = self.clone();
        HANDS.with(|hands| *hands.borrow_mut() = Some(crew));
    }
}

/// Who helps a thread.
trait Hands {
    fn offer(&self, work: Arc<dyn Pieces>);
}

impl<T: Send + 'static> Hands for Crew<T> {
    fn offer(&self, work: Arc<dyn Pieces>) {
        self.todo.lock().unwrap().shared.push(work);
        self.changed.notify_all();
    }
}

thread_local! {
    static HANDS: RefCell<Option<Arc<dyn Hands>>> = const { RefCell::new(None) };
}

/// Work in numbered pieces.
trait Pieces: Send + Sync {
    /// Whether there is a piece that nobody has taken.
    fn left(&self) -> bool;
    /// Do a piece; false if there is none.
    fn one(&self) -> bool;
}

struct Shared<R, F> {
    work: F,
    pieces: usize,
    taken: AtomicUsize,
    /// The results so far, and how many there are. One that failed stays empty.
    done: Mutex<(Vec<Option<R>>, usize)>,
    complete: Condvar,
}

impl<R: Send, F: Fn(usize) -> R + Send + Sync> Pieces for Shared<R, F> {
    fn left(&self) -> bool {
        self.taken.load(Ordering::Relaxed) < self.pieces
    }

    fn one(&self) -> bool {
        let piece = self.taken.fetch_add(1, Ordering::Relaxed);
        if piece >= self.pieces {
            return false;
        }
        // Whoever waits for it must not wait for ever.
        let result = catch_unwind(AssertUnwindSafe(|| (self.work)(piece))).ok();
        let mut done = self.done.lock().unwrap();
        done.0[piece] = result;
        done.1 += 1;
        if done.1 == self.pieces {
            self.complete.notify_all();
        }
        true
    }
}

/// Whether anybody would help this thread.
pub fn has_help() -> bool {
    HANDS.with(|hands| hands.borrow().is_some())
}

/// Do `work` for every number below `pieces`, with the help of the threads of the crew
/// that have nothing else to do. Returns the results in order.
pub fn share<R: Send + 'static>(
    pieces: usize,
    work: impl Fn(usize) -> R + Send + Sync + 'static,
) -> Vec<R> {
    let shared = Arc::new(Shared {
        work,
        pieces,
        taken: AtomicUsize::new(0),
        done: Mutex::new(((0..pieces).map(|_| None).collect(), 0)),
        complete: Condvar::new(),
    });
    HANDS.with(|hands| {
        if let Some(hands) = &*hands.borrow() {
            hands.offer(shared.clone());
        }
    });
    while shared.one() {}
    let done = shared.done.lock().unwrap();
    let mut done = (shared.complete)
        .wait_while(done, |done| done.1 < pieces)
        .unwrap();
    let results = std::mem::take(&mut done.0);
    let expect = |x: Option<R>| x.expect("a thread that helped panicked");
    results.into_iter().map(expect).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc;

    #[test]
    fn work_is_shared_and_its_results_keep_their_order() {
        let crew: Arc<Crew<usize>> = Arc::default();
        let (send, results) = mpsc::channel();
        let threads: Vec<_> = (0..3)
            .map(|_| {
                let (crew, send) = (crew.clone(), send.clone());
                std::thread::spawn(move || {
                    crew.join();
                    while let Some(task) = crew.next() {
                        let sum: usize = share(100 * task, |i| i * i).into_iter().sum();
                        send.send((task, sum)).unwrap();
                    }
                })
            })
            .collect();
        drop(send);
        (0..40).for_each(|task| crew.add(task));
        crew.join();
        assert!(has_help());
        assert_eq!(share(1_000, |i| i), (0..1_000).collect::<Vec<_>>());
        crew.close();
        let mut found: Vec<_> = results.iter().collect();
        found.sort_unstable();
        let squares = |n: usize| (0..100 * n).map(|i| i * i).sum::<usize>();
        assert_eq!(found, (0..40).map(|n| (n, squares(n))).collect::<Vec<_>>());
        threads.into_iter().for_each(|t| t.join().unwrap());
    }

    #[test]
    #[should_panic(expected = "helped panicked")]
    fn a_piece_that_panics_ends_the_work() {
        share(3, |i| assert!(i != 1));
    }
}
