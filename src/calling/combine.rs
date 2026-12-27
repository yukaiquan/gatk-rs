//! General CombineGVCFs: merge per-sample (or already combined) GVCFs into one
//! multi-sample GVCF, following GATK 4.7's ReferenceConfidenceVariantContextMerger.
//!
//! - Records are emitted at every position where any input record starts or
//!   the position after any input record ends, so reference blocks are split
//!   at the union of all inputs' boundaries.
//! - Every position covered by a variant record (including positions inside
//!   a deletion that started earlier) gets its own merged record; a spanning
//!   variant's ALT alleles become `*`.
//! - Alleles are merged against the longest REF; PL and AD are remapped, with
//!   alleles absent from a sample mapped to its `<NON_REF>`.
//! - INFO DP sums the variant records' DP and the reference blocks' MIN_DP;
//!   RAW_MQandDP is summed; other numeric annotations take the median.
//! - Genotypes are written as no-calls; QUAL is missing.

use super::genotype::PlPlans;
use super::gvcf::{
    Contigs, GvcfReader, NON_REF, Rec, RefCache, gt_ploidy, median, merge_intervals, parse_float,
    parse_int, push_int,
};
use super::io::{Error, Reference};
use super::number::format_vcf_double;
use super::vcfout::{Segment, VcfWriter};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::panic::AssertUnwindSafe;
use std::path::{Path, PathBuf};
use std::sync::{Condvar, Mutex, mpsc};

pub struct CombineConfig {
    pub reference: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub intervals: Option<Vec<(usize, i64, i64)>>,
    /// Worker threads; the output does not depend on it.
    pub threads: usize,
}

const DROP_INFO: &[&[u8]] = &[
    b"DP",
    b"END",
    b"MLEAC",
    b"MLEAF",
    b"AC",
    b"AF",
    b"AN",
    b"RAW_MQandDP",
];

#[derive(Clone)]
struct Column {
    input: usize,
    col: usize,
    name: String,
    /// The last text written for this sample's reference block, and what it was written for.
    text: Vec<u8>,
    text_key: TextKey,
}

/// A reference block's text depends only on the record, the output's FORMAT
/// keys and its number of alleles (0 for a block line, which keeps the PLs).
#[derive(Clone, Copy, PartialEq, Eq)]
struct TextKey {
    seq: u64,
    keys: usize,
    alleles: usize,
}

const NO_TEXT: TextKey = TextKey {
    seq: u64::MAX,
    keys: usize::MAX,
    alleles: 0,
};

pub fn run(cfg: &CombineConfig, command: &str) -> Result<(), Error> {
    let reference = Reference::open(&cfg.reference)?;
    let names = Contigs::new(&reference);
    let intervals = cfg.intervals.as_deref().map(merge_intervals);
    let mut readers: Vec<GvcfReader> = Vec::new();
    for p in &cfg.inputs {
        let mut r = GvcfReader::open(p, names.clone(), 1)?;
        if let Some(iv) = &intervals {
            r.restrict(iv)?;
        }
        readers.push(r);
    }
    let mut columns: Vec<Column> = Vec::new();
    for (i, r) in readers.iter().enumerate() {
        for (c, n) in r.samples.iter().enumerate() {
            columns.push(Column {
                input: i,
                col: c,
                name: n.clone(),
                text: Vec::new(),
                text_key: NO_TEXT,
            });
        }
    }
    columns.sort_by(|a, b| a.name.cmp(&b.name));
    for w in columns.windows(2) {
        if w[0].name == w[1].name {
            return Err(format!("sample {} appears in more than one input", w[0].name).into());
        }
    }
    let contigs: Vec<(String, i64)> = reference
        .contigs
        .iter()
        .map(|c| (c.name.clone(), c.len))
        .collect();
    let header = build_header(&readers, &contigs, &columns, command);
    let inputs: Vec<usize> = readers.iter().map(|r| r.samples.len()).collect();
    let mut out = VcfWriter::create(&cfg.output, &header, &contigs)?;
    let threads = cfg.threads.max(1);
    let mut mergers: Vec<Merger> = Vec::with_capacity(threads);
    for _ in 0..threads {
        mergers.push(Merger {
            reference: reference.reopen()?,
            refc: RefCache::default(),
            contigs: contigs.clone(),
            level: out.compressed().then_some(COMPRESSION),
            active: inputs.iter().map(|_| Vec::new()).collect(),
            first_seq: vec![NO_TEXT.seq; inputs.len()],
            by_format: Vec::new(),
            block_keys: None,
            samples: inputs.clone(),
            columns: columns.clone(),
            formats: Formats::default(),
            plans: PlPlans::default(),
            line: Vec::new(),
        });
    }
    let mut cutter = Cutter {
        queue: MergeQueue::new(&mut readers)?,
        readers,
        spare: Vec::new(),
        records: (SEGMENT_COLUMNS / columns.len().max(1))
            .clamp(256, 8192)
            .max(4 * inputs.len()),
        walk: Walk::new(inputs.len(), intervals),
        live: Vec::new(),
        done: false,
    };
    run_pieces(&mut cutter, &mut mergers, &mut out)?;
    if cutter.walk.crossed {
        eprintln!(
            "warning: -L cuts through records on one contig and goes on to the next. As in GATK, \
             samples keep the cut records there until their next record starts, and GenotypeGVCFs \
             may not accept the file. Combine one contig at a time to avoid this."
        );
    }
    out.finish()
}

/// Compression level of the output. At this level a cohort GVCF is still
/// smaller than GATK's, and compressing no longer takes most of the time.
const COMPRESSION: u32 = 3;

/// About how many sample columns one piece of the merge holds. With many
/// inputs it holds more, since each piece repeats a record of every input.
const SEGMENT_COLUMNS: usize = 160_000;

/// A stretch of the merge that can be written on its own.
struct Piece {
    /// Records from before that still take part, in merge order.
    live: Vec<(usize, Rec)>,
    /// The records that start in it, in merge order.
    records: VecDeque<(usize, Rec)>,
    steps: Vec<Step>,
}

/// A contig and a 0-based position on it.
type Place = (usize, i64);

/// What to do next in a piece.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Step {
    /// The next record joins.
    Join,
    /// Record `seq` of an input leaves.
    Leave { input: usize, seq: u64 },
    /// Write a reference block up to and including `end`. `base` is where its
    /// REF comes from.
    Block { from: Place, end: i64, base: Place },
    /// Write a record with ALT alleles.
    Variant { at: Place, base: Place },
}

/// A record in the merge, as far as [`Walk`] needs it.
#[derive(Clone, Copy)]
struct Held {
    input: usize,
    seq: u64,
    tid: usize,
    pos: i64,
    end: i64,
    block: bool,
}

/// Decides which lines are written and which records are in each, step by step
/// as GATK's CombineGVCFs does. Without intervals every record leaves where it
/// ends. With `-L`, a record that ends outside the intervals stays until its
/// samples have a new one, and lines can start before an interval or cover the
/// gap between two.
struct Walk {
    /// Records taking part, in merge order.
    held: Vec<Held>,
    /// Whether an input's samples are taking part (GATK `samples`).
    present: Vec<bool>,
    /// The end of the last line, and where the REF of a block after it comes from.
    last: Option<Place>,
    after: Place,
    /// Contig of the last records that joined.
    tid: usize,
    intervals: Option<Vec<(usize, i64, i64)>>,
    /// Whether records of one contig were held on the next.
    crossed: bool,
    /// Where the last line starts, and whether one started before an earlier one.
    latest: Place,
    unsorted: bool,
}

impl Walk {
    fn new(inputs: usize, intervals: Option<Vec<(usize, i64, i64)>>) -> Self {
        Self {
            held: Vec::new(),
            present: vec![false; inputs],
            last: None,
            after: (0, 0),
            tid: 0,
            intervals,
            crossed: false,
            latest: (0, 0),
            unsorted: false,
        }
    }

    /// All records that start at one place join (GATK `apply`).
    fn join(&mut self, (tid, pos): Place, new: &[Held], steps: &mut Vec<Step>) {
        if let Some(first) = self.held.first() {
            let from = match self.last {
                Some(x) if x.0 == first.tid => x,
                _ => (first.tid, first.pos),
            };
            let to = if from.0 == tid {
                pos - 1
            } else {
                self.furthest()
            };
            self.stops(from, to, steps);
        }
        // Nothing to write or replace: the last line ends just before.
        let skip =
            self.last.is_some_and(|x| x.1 + 1 == pos) && new.iter().all(|x| !self.present[x.input]);
        if !skip && pos > 0 {
            self.line((tid, pos - 1), Some(new), (tid, pos), steps);
        }
        self.held.extend_from_slice(new);
        steps.extend(new.iter().map(|_| Step::Join));
        for x in &self.held {
            self.present[x.input] = true;
            self.crossed |= x.tid != tid;
        }
        self.tid = tid;
    }

    /// The inputs have ended (GATK `onTraversalSuccess`).
    fn finish(&mut self, steps: &mut Vec<Step>) {
        if let Some(x) = self.held.first() {
            self.stops((x.tid, x.pos), self.furthest(), steps);
        }
    }

    fn furthest(&self) -> i64 {
        self.held.iter().map(|x| x.end).max().unwrap_or(-1)
    }

    /// The lines due before the next record starts: one up to each record's
    /// end, and one for each position of a variant record, but only at
    /// positions inside the intervals (GATK `createIntermediateVariants`).
    fn stops(&mut self, (tid, from): Place, to: i64, steps: &mut Vec<Step>) {
        let mut p = from;
        loop {
            let due = self.held.iter().filter(|x| x.end >= p);
            let next = due.map(|x| if x.block { x.end } else { x.pos.max(p) });
            let Some(stop) = next.min().filter(|&x| x <= to) else {
                return;
            };
            let Some(inside) = self.inside(tid, stop) else {
                return;
            };
            if inside > stop {
                p = inside;
                continue;
            }
            self.line((tid, stop), None, (self.tid, stop), steps);
            p = stop + 1;
        }
    }

    fn start(&mut self, at: Place) {
        self.unsorted |= at < self.latest;
        self.latest = at;
    }

    /// The first position from `p` on inside the intervals.
    fn inside(&self, tid: usize, p: i64) -> Option<i64> {
        let Some(v) = &self.intervals else {
            return Some(p);
        };
        let x = v.get(v.partition_point(|x| (x.0, x.2) <= (tid, p)))?;
        (x.0 == tid).then(|| p.max(x.1))
    }

    /// Write the line that ends at `at`, unless one has, and let the records
    /// that end there or give way to `new` leave (GATK `endPreviousStates`).
    /// `base` is where the REF of a position without a record of its own comes
    /// from: before `new`, that is where `new` starts, one past `at`.
    fn line(&mut self, at: Place, new: Option<&[Held]>, base: Place, steps: &mut Vec<Step>) {
        let Some(&first) = self.held.last() else {
            return;
        };
        if self.last.is_none_or(|x| at > x) {
            if self.held.iter().all(|x| x.block) {
                let (from, base) = match self.last {
                    Some((t, p)) if t == first.tid && first.pos <= p => ((t, p + 1), self.after),
                    _ => ((first.tid, first.pos), (first.tid, first.pos)),
                };
                let end = at.1;
                steps.push(Step::Block { from, end, base });
                self.start(from);
            } else {
                let at = (first.tid, at.1);
                steps.push(Step::Variant { at, base });
                self.start(at);
            }
            self.last = Some((first.tid, at.1));
            self.after = match new {
                Some(_) => base,
                None => (base.0, at.1 + 1),
            };
        }
        let new = new.unwrap_or_default();
        let present = &mut self.present;
        self.held.retain(|x| {
            let leaves = x.end == at.1 || new.iter().any(|n| n.input == x.input);
            if leaves {
                let (input, seq) = (x.input, x.seq);
                steps.push(Step::Leave { input, seq });
                present[input] = false;
            }
            !leaves
        });
    }
}

/// Reads the inputs in merge order and cuts the merge into pieces. The order
/// of records that start together depends on all records before them, so this
/// part runs on one thread.
struct Cutter {
    readers: Vec<GvcfReader>,
    queue: MergeQueue,
    /// Line buffers of finished records, for new ones.
    spare: Vec<Vec<u8>>,
    /// Records in a piece.
    records: usize,
    walk: Walk,
    /// The records `walk` holds.
    live: Vec<(usize, Rec)>,
    done: bool,
}

impl Cutter {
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
                let next = self.queue.pop(&mut self.readers, &mut self.spare)?;
                let (input, x) = next.expect("a record is queued");
                new.push(Held {
                    input,
                    seq: x.seq,
                    tid: x.tid,
                    pos: x.pos,
                    end: x.end,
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
            let start = records.front().map_or(0, |x| x.1.seq);
            for x in &self.walk.held {
                let from = match x.seq.checked_sub(start) {
                    Some(i) => &records[i as usize],
                    None => old.find(|o| o.1.seq == x.seq).expect("a held record"),
                };
                self.live.push(from.clone());
            }
        }
        Ok(Some(Piece {
            live,
            records,
            steps,
        }))
    }
}

/// Merge every piece, one thread per merger, and write them in order.
fn run_pieces(
    cutter: &mut Cutter,
    mergers: &mut [Merger],
    out: &mut VcfWriter,
) -> Result<(), Error> {
    let (own, others) = mergers.split_first_mut().unwrap();
    if others.is_empty() {
        while let Some(piece) = cutter.next()? {
            let x = own.merge(piece)?;
            out.append(&x.segment)?;
            cutter.reuse(x.spent);
        }
        return Ok(());
    }
    // Pieces read ahead of the ones being merged.
    let ahead = 2 * (others.len() + 1);
    let jobs: Mutex<(VecDeque<(usize, Piece)>, bool)> = Mutex::new((VecDeque::new(), false));
    let more = Condvar::new();
    std::thread::scope(|s| {
        let (send, done) = mpsc::channel::<(usize, Result<Merged, Error>)>();
        for m in others {
            let (send, jobs, more) = (send.clone(), &jobs, &more);
            s.spawn(move || {
                loop {
                    let mut q = jobs.lock().unwrap();
                    let (n, piece) = loop {
                        if let Some(x) = q.0.pop_front() {
                            break x;
                        }
                        if q.1 {
                            return;
                        }
                        q = more.wait(q).unwrap();
                    };
                    drop(q);
                    // A panic must not leave the others waiting.
                    let merged = std::panic::catch_unwind(AssertUnwindSafe(|| m.merge(piece)))
                        .unwrap_or_else(|_| Err("a merging thread panicked".into()));
                    if send.send((n, merged)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(send);
        let mut ready: BTreeMap<usize, Merged> = BTreeMap::new();
        let (mut cut, mut written, mut all_cut) = (0, 0, false);
        let mut step = || -> Result<bool, Error> {
            while let Some(x) = ready.remove(&written) {
                out.append(&x.segment)?;
                cutter.reuse(x.spent);
                written += 1;
            }
            if all_cut && written == cut {
                return Ok(false);
            }
            if !all_cut && cut - written < ahead {
                match cutter.next()? {
                    Some(piece) => {
                        jobs.lock().unwrap().0.push_back((cut, piece));
                        more.notify_one();
                        cut += 1;
                    }
                    None => all_cut = true,
                }
            } else {
                // Enough is waiting: help merge, or wait for the others.
                let job = jobs.lock().unwrap().0.pop_front();
                let (n, x) = match job {
                    Some((n, piece)) => (n, own.merge(piece)),
                    None => done.recv().map_err(|_| "a merging thread stopped")?,
                };
                ready.insert(n, x?);
            }
            for (n, x) in done.try_iter() {
                ready.insert(n, x?);
            }
            Ok(true)
        };
        let result = loop {
            match step() {
                Ok(true) => {}
                Ok(false) => break Ok(()),
                Err(e) => break Err(e),
            }
        };
        let mut q = jobs.lock().unwrap_or_else(|e| e.into_inner());
        q.0.clear();
        q.1 = true;
        more.notify_all();
        drop(q);
        result
    })
}

/// A merged piece, and the line buffers of its records.
struct Merged {
    segment: Segment,
    spent: Vec<Vec<u8>>,
}

/// Merges pieces. The buffers and tables it keeps never change the output.
struct Merger {
    reference: Reference,
    refc: RefCache,
    contigs: Vec<(String, i64)>,
    /// Compression level, or `None` for plain text.
    level: Option<u32>,
    active: Vec<Vec<Active>>,
    /// The `seq` of each input's first record in `active`, kept flat: most
    /// lines change one input out of many.
    first_seq: Vec<u64>,
    /// Active records by FORMAT column.
    by_format: Vec<usize>,
    /// The key set of all active records, until `by_format` gains or loses a column.
    block_keys: Option<usize>,
    /// Samples in each input.
    samples: Vec<usize>,
    columns: Vec<Column>,
    formats: Formats,
    plans: PlPlans,
    line: Vec<u8>,
}

/// A record taking part in the merge.
struct Active {
    rec: Rec,
    /// Its FORMAT column in [`Formats`].
    format: usize,
    /// For a reference block, once needed: the depth it adds to INFO DP.
    dp: Option<i64>,
}

/// The FORMAT columns seen so far and, for each set of them that met at one
/// position, the merged keys (sorted, without GT).
#[derive(Default)]
struct Formats {
    columns: Vec<Vec<u8>>,
    sets: Vec<KeySet>,
    /// Members of the set being looked up, as a bit set.
    want: Vec<u64>,
}

struct KeySet {
    members: Vec<u64>,
    keys: Vec<Vec<u8>>,
    /// The output FORMAT column.
    text: Vec<u8>,
    /// For each known FORMAT column, where GT and each key are in it.
    index: Vec<Option<KeyIndex>>,
}

#[derive(Clone, Default)]
struct KeyIndex {
    gt: Option<usize>,
    keys: Vec<Option<usize>>,
}

impl Formats {
    fn id(&mut self, format: &[u8]) -> usize {
        match self.columns.iter().position(|f| f == format) {
            Some(i) => i,
            None => {
                self.columns.push(format.to_vec());
                self.columns.len() - 1
            }
        }
    }

    /// The key set for the FORMAT columns `ids`.
    fn key_set(&mut self, ids: impl Iterator<Item = usize>) -> usize {
        self.want.clear();
        self.want.resize(self.columns.len().div_ceil(64), 0);
        for i in ids {
            self.want[i / 64] |= 1 << (i % 64);
        }
        while self.want.last() == Some(&0) {
            self.want.pop();
        }
        if let Some(i) = self.sets.iter().position(|s| s.members == self.want) {
            return i;
        }
        let split = |f: &Vec<u8>| -> Vec<Vec<u8>> {
            f.split(|&b| b == b':')
                .filter(|_| !f.is_empty())
                .map(<[u8]>::to_vec)
                .collect()
        };
        let mut index = vec![None; self.columns.len()];
        let mut keys: BTreeSet<Vec<u8>> = BTreeSet::new();
        let members: Vec<usize> = (0..self.want.len() * 64)
            .filter(|&i| self.want[i / 64] >> (i % 64) & 1 == 1)
            .collect();
        for &m in &members {
            keys.extend(split(&self.columns[m]).into_iter().filter(|k| k != b"GT"));
        }
        let keys: Vec<Vec<u8>> = keys.into_iter().collect();
        for &m in &members {
            let f = split(&self.columns[m]);
            let find = |k: &[u8]| f.iter().position(|x| x == k);
            index[m] = Some(KeyIndex {
                gt: find(b"GT"),
                keys: keys.iter().map(|k| find(k)).collect(),
            });
        }
        let mut text = b"GT".to_vec();
        for k in &keys {
            text.push(b':');
            text.extend_from_slice(k);
        }
        self.sets.push(KeySet {
            members: self.want.clone(),
            keys,
            text,
            index,
        });
        self.sets.len() - 1
    }
}

/// Hands out records from all inputs in coordinate order, breaking ties the
/// way GATK's merging iterator does: with a binary heap keyed on contig and
/// start only. The order of records that start at the same position decides
/// the merged ALT allele order, so ties must leave the heap in the same order
/// as from Java's, rather than by input.
struct MergeQueue {
    heap: Vec<usize>,
    keys: Vec<(usize, i64)>,
    seq: u64,
}

impl MergeQueue {
    fn new(readers: &mut [GvcfReader]) -> Result<Self, Error> {
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 0); readers.len()],
            seq: 0,
        };
        for (i, r) in readers.iter_mut().enumerate() {
            if let Some(x) = r.peek()? {
                q.keys[i] = (x.tid, x.pos);
                q.offer(i);
            }
        }
        Ok(q)
    }

    fn less(&self, a: usize, b: usize) -> bool {
        self.keys[a] < self.keys[b]
    }

    /// Add an input: it moves up while it comes strictly before its parent.
    fn offer(&mut self, input: usize) {
        let mut at = self.heap.len();
        self.heap.push(input);
        while at > 0 {
            let above = (at - 1) / 2;
            if !self.less(self.heap[at], self.heap[above]) {
                return;
            }
            self.heap.swap(at, above);
            at = above;
        }
    }

    /// Take the first input: the last one takes its place and moves down while
    /// a child comes strictly before it. Of two equal children the left moves up.
    fn poll(&mut self) -> Option<usize> {
        if self.heap.is_empty() {
            return None;
        }
        let first = self.heap.swap_remove(0);
        let mut at = 0;
        loop {
            let (left, right) = (2 * at + 1, 2 * at + 2);
            if left >= self.heap.len() {
                return Some(first);
            }
            let right_first =
                right < self.heap.len() && self.less(self.heap[right], self.heap[left]);
            let below = if right_first { right } else { left };
            if !self.less(self.heap[below], self.heap[at]) {
                return Some(first);
            }
            self.heap.swap(at, below);
            at = below;
        }
    }

    fn head(&self) -> Option<(usize, i64)> {
        self.heap.first().map(|&i| self.keys[i])
    }

    /// Next record and the input it came from.
    fn pop(
        &mut self,
        readers: &mut [GvcfReader],
        spare: &mut Vec<Vec<u8>>,
    ) -> Result<Option<(usize, Rec)>, Error> {
        let Some(i) = self.poll() else {
            return Ok(None);
        };
        let mut rec = readers[i].next_rec()?.expect("queued reader has a record");
        rec.seq = self.seq;
        self.seq += 1;
        readers[i].recycle(spare);
        if let Some(x) = readers[i].peek()? {
            self.keys[i] = (x.tid, x.pos);
            self.offer(i);
        }
        Ok(Some((i, rec)))
    }
}

impl Merger {
    /// Write the merged records of a piece.
    fn merge(&mut self, piece: Piece) -> Result<Merged, Error> {
        let Piece {
            live,
            mut records,
            steps,
        } = piece;
        let mut spent = Vec::with_capacity(records.len() + live.len());
        for (i, x) in live {
            self.activate(i, x);
        }
        let mut out = Segment::new(self.level);
        for step in steps {
            match step {
                Step::Join => {
                    let (i, x) = records.pop_front().expect("a record for each join");
                    self.activate(i, x);
                }
                Step::Leave { input, seq } => self.retire(input, |x| x.seq == seq, &mut spent),
                Step::Block { from, end, base } => {
                    self.block_line(from, end, base)?;
                    let past = (end + 1).max(from.1 + 1);
                    out.record(from.0, from.1, past, &self.line)?;
                }
                Step::Variant { at, base } => {
                    let len = self.variant_line(at, base)?;
                    out.record(at.0, at.1, at.1 + len, &self.line)?;
                }
            }
        }
        out.close()?;
        for i in 0..self.active.len() {
            self.retire(i, |_| true, &mut spent);
        }
        Ok(Merged {
            segment: out,
            spent,
        })
    }

    fn activate(&mut self, input: usize, rec: Rec) {
        let format = self.formats.id(rec.format());
        if format >= self.by_format.len() {
            self.by_format.resize(format + 1, 0);
        }
        self.by_format[format] += 1;
        if self.by_format[format] == 1 {
            self.block_keys = None;
        }
        if self.active[input].is_empty() {
            self.first_seq[input] = rec.seq;
        }
        self.active[input].push(Active {
            rec,
            format,
            dp: None,
        });
    }

    /// Take the records for which `ended` holds out of the merge.
    fn retire(&mut self, input: usize, ended: impl Fn(&Rec) -> bool, spent: &mut Vec<Vec<u8>>) {
        let active = &mut self.active[input];
        for x in active.extract_if(.., |x| ended(&x.rec)) {
            self.by_format[x.format] -= 1;
            if self.by_format[x.format] == 0 {
                self.block_keys = None;
            }
            spent.push(x.rec.into_line());
        }
        self.first_seq[input] = active.first().map_or(NO_TEXT.seq, |x| x.rec.seq);
    }

    /// Merged reference block from `(tid, s)` to `e`, written to `self.line`.
    fn block_line(&mut self, (tid, s): Place, e: i64, base: Place) -> Result<(), Error> {
        let base = self.refc.base(&mut self.reference, base.0, base.1)?;
        let ks = match self.block_keys {
            Some(ks) => ks,
            None => {
                let present = self.by_format.iter().enumerate();
                self.formats
                    .key_set(present.filter(|(_, n)| **n > 0).map(|(f, _)| f))
            }
        };
        self.block_keys = Some(ks);
        let max_ploidy = match self.active.iter().any(Vec::is_empty) {
            true => highest_ploidy(self.active.iter().filter_map(|a| Some(&a.first()?.rec))),
            false => 0,
        };
        let set = &self.formats.sets[ks];
        let line = &mut self.line;
        line.clear();
        line.extend_from_slice(self.contigs[tid].0.as_bytes());
        line.push(b'\t');
        push_int(line, s + 1);
        line.extend_from_slice(b"\t.\t");
        line.push(base);
        line.extend_from_slice(b"\t<NON_REF>\t.\t.\t");
        if e != s {
            line.extend_from_slice(b"END=");
            push_int(line, e + 1);
        } else {
            line.push(b'.');
        }
        line.push(b'\t');
        line.extend_from_slice(&set.text);
        for c in &mut self.columns {
            let key = TextKey {
                seq: self.first_seq[c.input],
                keys: ks,
                alleles: 0,
            };
            if c.text_key != key {
                c.text_key = key;
                c.text.clear();
                let Some(a) = self.active[c.input].first() else {
                    // Without a record there is no text to keep.
                    c.text_key = NO_TEXT;
                    absent(line, max_ploidy);
                    continue;
                };
                let s = SampleText::new(&a.rec, c.col, set.index[a.format].as_ref().unwrap());
                s.push_gt(&mut c.text, s.gt_ploidy().unwrap_or(2));
                s.push_values(&mut c.text, set.keys.len(), |out, _, v| {
                    out.extend_from_slice(v);
                    true
                });
            }
            line.extend_from_slice(&c.text);
        }
        line.push(b'\n');
        Ok(())
    }

    /// Merged record at `(tid, p)`, written to `self.line`. Returns the length
    /// of its REF, which is the base at `base` when no record starts here.
    fn variant_line(&mut self, (tid, p): Place, base: Place) -> Result<i64, Error> {
        // One record per input: a variant starting here, else a spanning variant, else a block.
        let chosen: Vec<Option<(usize, Kind)>> = self
            .active
            .iter()
            .map(|a| {
                let mut span = None;
                for (k, r) in a.iter().enumerate() {
                    if !r.rec.is_block() {
                        if r.rec.pos == p {
                            return Some((k, Kind::Start));
                        }
                        span = span.or(Some((k, Kind::Span)));
                    }
                }
                span.or((!a.is_empty()).then_some((0, Kind::Block)))
            })
            .collect();
        let longest = chosen
            .iter()
            .zip(&self.active)
            .filter_map(|(c, a)| match c {
                Some((k, Kind::Start)) if a[*k].rec.tid == tid => Some(a[*k].rec.ref_allele()),
                _ => None,
            })
            .max_by_key(|r| r.len());
        let ref_allele: Vec<u8> = match longest {
            Some(r) => r.to_vec(),
            None => {
                let starts = |x: &Active| (x.rec.tid, x.rec.pos) == (tid, p);
                let own = self.active.iter().flatten().any(starts);
                let (tid, p) = if own { (tid, p) } else { base };
                vec![self.refc.base(&mut self.reference, tid, p)?]
            }
        };
        // The inputs with a variant and their remapped alleles, as indices
        // into the site's distinct alleles.
        let mut site = SiteAlleles::new(ref_allele);
        let mut variants: Vec<(usize, usize, Kind, Vec<usize>)> = Vec::new();
        for (i, c) in chosen.iter().enumerate() {
            if let Some((k, kind @ (Kind::Start | Kind::Span))) = *c {
                let r = &self.active[i][k].rec;
                let remapped = site.remap(r, kind);
                variants.push((i, k, kind, remapped));
            }
        }
        // Merged ALT order: first appearance, walking the records from the most
        // recently handed out to the oldest (GATK collects the overlapping
        // records back to front); <NON_REF> last.
        let mut order: Vec<usize> = (0..variants.len()).collect();
        order.sort_by_key(|&v| {
            let (i, k, ..) = variants[v];
            std::cmp::Reverse(self.active[i][k].rec.seq)
        });
        let mut merged: Vec<usize> = vec![SiteAlleles::REF];
        for v in order {
            for &a in &variants[v].3[1..] {
                if a < SiteAlleles::NONE && a != SiteAlleles::NON_REF && !merged[1..].contains(&a) {
                    merged.push(a);
                }
            }
        }
        // A variant from upstream always brings `*`, even without a deletion:
        // GATK asks for a spanning record of mixed type, which one with an
        // ALT and <NON_REF> is.
        if variants.iter().any(|v| v.2 == Kind::Span) {
            let star = site.index(b"*", 0..0);
            if !merged.contains(&star) {
                merged.push(star);
            }
        }
        merged.push(SiteAlleles::NON_REF);
        let n_alleles = merged.len();

        // INFO.
        let mut dp: i64 = 0;
        let mut info_dp = false;
        let mut raw_mq: Option<Vec<f64>> = None;
        let mut numeric: Vec<(&[u8], Vec<f64>)> = Vec::new();
        let mut other: Vec<(&[u8], Option<&[u8]>)> = Vec::new();
        let mut id: &[u8] = b".";
        for ((c, a), r) in chosen.iter().zip(&mut self.active).zip(&self.samples) {
            if let Some((_, Kind::Block)) = c {
                let a = &mut a[0];
                let rec = &a.rec;
                dp += *a.dp.get_or_insert_with(|| sample_depth(rec, *r));
            }
        }
        for &(i, k, kind, _) in &variants {
            let r = &self.active[i][k].rec;
            // GATK calculateVCDepth.
            dp += match r.info(b"DP") {
                Some(v) => parse_int(v).unwrap_or(0),
                None => sample_depth(r, self.samples[i]),
            };
            if kind == Kind::Span {
                continue;
            }
            if id == b"." && r.id() != b"." {
                id = r.id();
            }
            info_dp |= r.info(b"DP").is_some();
            for (key, val) in r.info_entries() {
                if key == b"RAW_MQandDP" {
                    if let Some(v) = val {
                        let xs: Vec<f64> =
                            v.split(|&b| b == b',').filter_map(parse_float).collect();
                        match &mut raw_mq {
                            Some(acc) if acc.len() == xs.len() => {
                                for (a, x) in acc.iter_mut().zip(xs) {
                                    *a += x;
                                }
                            }
                            None => raw_mq = Some(xs),
                            _ => {}
                        }
                    }
                    continue;
                }
                if DROP_INFO.contains(&key) {
                    continue;
                }
                match val.map(parse_float) {
                    Some(Some(x)) => match numeric.iter_mut().find(|(k, _)| *k == key) {
                        Some((_, v)) => v.push(x),
                        None => numeric.push((key, vec![x])),
                    },
                    _ => {
                        if !other.iter().any(|(k, _)| *k == key) {
                            other.push((key, val));
                        }
                    }
                }
            }
        }
        let mut info: Vec<(&[u8], Vec<u8>)> = Vec::new();
        // GATK writes a depth of 0 only when a record that starts here has it
        // in its INFO.
        if dp > 0 || info_dp {
            info.push((b"DP", dp.to_string().into_bytes()));
        }
        if let Some(v) = raw_mq {
            let s: Vec<String> = v.iter().map(|x| fmt_num(*x)).collect();
            info.push((b"RAW_MQandDP", s.join(",").into_bytes()));
        }
        for (k, mut v) in numeric {
            if let Some(m) = median(&mut v) {
                info.push((k, format_vcf_double(m).into_bytes()));
            }
        }
        let flags = info.len();
        info.extend(other.iter().map(|(k, v)| (*k, v.unwrap_or(b"").to_vec())));
        let mut info_order: Vec<usize> = (0..info.len()).collect();
        info_order.sort_by_key(|&i| info[i].0);

        let ks = self.formats.key_set(
            chosen
                .iter()
                .zip(&self.active)
                .filter_map(|(c, a)| c.map(|(k, _)| a[k].format)),
        );
        let set = &self.formats.sets[ks];
        let line = &mut self.line;
        line.clear();
        line.extend_from_slice(self.contigs[tid].0.as_bytes());
        line.push(b'\t');
        push_int(line, p + 1);
        line.push(b'\t');
        line.extend_from_slice(id);
        line.push(b'\t');
        line.extend_from_slice(site.bytes(SiteAlleles::REF));
        for (i, &a) in merged[1..].iter().enumerate() {
            line.push(if i == 0 { b'\t' } else { b',' });
            line.extend_from_slice(site.bytes(a));
        }
        line.extend_from_slice(b"\t.\t.\t");
        if info.is_empty() {
            line.push(b'.');
        }
        for (n, &i) in info_order.iter().enumerate() {
            if n > 0 {
                line.push(b';');
            }
            line.extend_from_slice(info[i].0);
            if i < flags || other[i - flags].1.is_some() {
                line.push(b'=');
                line.extend_from_slice(&info[i].1);
            }
        }
        line.push(b'\t');
        line.extend_from_slice(&set.text);

        // A block sample's alleles are REF and <NON_REF>, which stands for every ALT.
        let block_map: Vec<usize> = merged
            .iter()
            .map(|&a| usize::from(a != SiteAlleles::REF))
            .collect();
        let plain_map = !block_map[1..].contains(&0);
        let mut variant_of: Vec<usize> = vec![usize::MAX; self.active.len()];
        for (v, x) in variants.iter().enumerate() {
            variant_of[x.0] = v;
        }
        let mut scratch = Scratch::default();
        let max_ploidy = match chosen.iter().any(Option::is_none) {
            true => highest_ploidy(
                chosen
                    .iter()
                    .zip(&self.active)
                    .filter_map(|(c, a)| Some(&a[(*c)?.0].rec)),
            ),
            false => 0,
        };
        for c in &mut self.columns {
            let Some((k, kind)) = chosen[c.input] else {
                absent(line, max_ploidy);
                continue;
            };
            let a = &self.active[c.input][k];
            let index = set.index[a.format].as_ref().unwrap();
            if kind == Kind::Block {
                let key = TextKey {
                    seq: a.rec.seq,
                    keys: ks,
                    alleles: n_alleles,
                };
                if c.text_key != key {
                    c.text_key = if plain_map { key } else { NO_TEXT };
                    c.text.clear();
                    SampleText::new(&a.rec, c.col, index).push_remapped(
                        &mut c.text,
                        &set.keys,
                        &mut self.plans,
                        &mut scratch,
                        2,
                        |_, _, map| map.extend_from_slice(&block_map),
                    );
                }
                line.extend_from_slice(&c.text);
                continue;
            }
            let remapped = &variants[variant_of[c.input]].3;
            SampleText::new(&a.rec, c.col, index).push_remapped(
                line,
                &set.keys,
                &mut self.plans,
                &mut scratch,
                remapped.len(),
                |pl, ploidy, map| site.relevant_alleles(&merged, remapped, pl, ploidy, map),
            );
        }
        line.push(b'\n');
        Ok(site.bytes(SiteAlleles::REF).len() as i64)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Start,
    Span,
    Block,
}

/// The highest ploidy among the samples of the records merged at a position.
fn highest_ploidy<'a>(records: impl Iterator<Item = &'a Rec>) -> usize {
    records
        .flat_map(|r| {
            let gt = r.format().split(|&b| b == b':').position(|k| k == b"GT");
            r.sample_texts().filter_map(move |s| {
                let gt = s.split(|&b| b == b':').nth(gt?)?;
                Some(gt_ploidy(gt))
            })
        })
        .max()
        .unwrap_or(2)
}

/// The column of a sample without a record: a no-call of the highest ploidy
/// at the position, as htsjdk writes a missing genotype.
fn absent(out: &mut Vec<u8>, ploidy: usize) {
    out.push(b'\t');
    push_no_call(out, ploidy, false);
}

/// What a record without INFO DP adds to it: each sample's MIN_DP, or DP without one.
fn sample_depth(r: &Rec, samples: usize) -> i64 {
    (0..samples)
        .filter_map(|s| {
            r.fmt(s, b"MIN_DP")
                .or_else(|| r.fmt(s, b"DP"))
                .and_then(parse_int)
        })
        .sum()
}

/// The distinct alleles at a site, written against its longest REF.
struct SiteAlleles {
    alleles: Vec<Vec<u8>>,
}

impl SiteAlleles {
    const REF: usize = 0;
    const NON_REF: usize = 1;
    /// An allele that takes no part in the merge.
    const NONE: usize = usize::MAX;

    fn new(ref_allele: Vec<u8>) -> Self {
        Self {
            alleles: vec![ref_allele, NON_REF.to_vec()],
        }
    }

    fn bytes(&self, a: usize) -> &[u8] {
        &self.alleles[a]
    }

    /// The index of allele `a` followed by `suffix`, added if it is new.
    fn index(&mut self, a: &[u8], suffix: std::ops::Range<usize>) -> usize {
        let tail = &self.alleles[Self::REF][suffix];
        let found = self
            .alleles
            .iter()
            .position(|x| x.len() == a.len() + tail.len() && x.starts_with(a) && x.ends_with(tail));
        if let Some(i) = found {
            return i;
        }
        let new = [a, tail].concat();
        self.alleles.push(new);
        self.alleles.len() - 1
    }

    /// The record's alleles over the site's REF. In a record from upstream, a
    /// deletion becomes `*` and any other ALT, over before this position,
    /// drops out (GATK `replaceWithNoCallsAndDels`).
    fn remap(&mut self, r: &Rec, kind: Kind) -> Vec<usize> {
        self.remap_alleles(r.ref_allele().len(), r.alts(), kind)
    }

    fn remap_alleles<'a>(
        &mut self,
        ref_len: usize,
        alts: impl Iterator<Item = &'a [u8]>,
        kind: Kind,
    ) -> Vec<usize> {
        let mut v = vec![Self::REF];
        let site_len = self.alleles[Self::REF].len();
        for a in alts {
            let symbolic = a.first() == Some(&b'<');
            v.push(if a == NON_REF {
                Self::NON_REF
            } else if kind == Kind::Span {
                if symbolic || a.len() < ref_len {
                    self.index(b"*", 0..0)
                } else {
                    Self::NONE
                }
            } else if symbolic || a == b"*" {
                self.index(a, 0..0)
            } else {
                self.index(a, ref_len.min(site_len)..site_len)
            });
        }
        v
    }

    /// GATK `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF`: the
    /// source allele behind each merged allele, `<NON_REF>` when there is none.
    /// When the sample's remapped alleles hold more than one `*` (a deletion
    /// turned into `*` beside an existing `*`), the merged `*` takes the one
    /// whose hom-alt PL is lowest (`indexOfBestDel`, first on ties).
    fn relevant_alleles(
        &self,
        merged: &[usize],
        remapped: &[usize],
        pl: Option<&IntList>,
        ploidy: usize,
        map: &mut Vec<usize>,
    ) {
        let star = |a: usize| self.alleles.get(a).is_some_and(|x| x == b"*");
        let nr = remapped
            .iter()
            .position(|&a| a == Self::NON_REF)
            .unwrap_or(0);
        let spans = remapped.iter().filter(|&&a| star(a)).count();
        for (i, &a) in merged.iter().enumerate() {
            if i == 0 {
                map.push(0);
                continue;
            }
            if spans > 1
                && star(a)
                && let Some(pl) = pl
            {
                let best = (0..remapped.len())
                    .filter(|&j| star(remapped[j]))
                    .min_by_key(|&j| {
                        let hom = super::genotype::genotype_count(ploidy, j + 1) - 1;
                        pl.get(hom).and_then(parse_int).unwrap_or(i64::MAX)
                    });
                map.push(best.unwrap_or(nr));
                continue;
            }
            map.push(remapped.iter().position(|&x| x == a).unwrap_or(nr));
        }
    }
}

/// A comma-separated list of integers, kept as text. Entries that are not
/// integers are left out.
#[derive(Default)]
struct IntList {
    text: Vec<u8>,
    ends: Vec<u32>,
}

impl IntList {
    fn set(&mut self, v: &[u8]) {
        self.text.clear();
        self.ends.clear();
        for x in v.split(|&b| b == b',') {
            let plain = !x.is_empty()
                && x.len() <= 18
                && x.iter().all(u8::is_ascii_digit)
                && (x[0] != b'0' || x.len() == 1);
            if plain {
                self.text.extend_from_slice(x);
            } else if let Some(n) = parse_int(x) {
                push_int(&mut self.text, n);
            } else {
                continue;
            }
            self.ends.push(self.text.len() as u32);
        }
    }
    fn len(&self) -> usize {
        self.ends.len()
    }
    fn get(&self, i: usize) -> Option<&[u8]> {
        let end = *self.ends.get(i)? as usize;
        let start = if i == 0 { 0 } else { self.ends[i - 1] as usize };
        Some(&self.text[start..end])
    }
}

/// Buffers reused from sample to sample.
#[derive(Default)]
struct Scratch {
    pl: IntList,
    map: Vec<usize>,
}

/// One sample's column, with the places of the output's FORMAT keys in it.
struct SampleText<'a> {
    text: &'a [u8],
    index: &'a KeyIndex,
}

impl<'a> SampleText<'a> {
    fn new(rec: &'a Rec, col: usize, index: &'a KeyIndex) -> Self {
        Self {
            text: rec.sample(col).unwrap_or(b""),
            index,
        }
    }

    /// The value at place `i`, unless missing.
    fn value(&self, i: Option<usize>) -> Option<&'a [u8]> {
        self.text
            .split(|&b| b == b':')
            .nth(i?)
            .filter(|v| *v != b".")
    }

    fn gt_ploidy(&self) -> Option<usize> {
        self.value(self.index.gt).map(gt_ploidy)
    }

    /// Tab and no-call genotype; phased (`.|.`) when the input genotype was phased.
    fn push_gt(&self, out: &mut Vec<u8>, ploidy: usize) {
        let phased = self.value(self.index.gt).is_some_and(|g| g.contains(&b'|'));
        out.push(b'\t');
        push_no_call(out, ploidy, phased);
    }

    /// The other values, leaving out trailing missing ones. `write` appends
    /// the value of key `k`, or returns false (appending nothing) if there is none.
    fn push_values(
        &self,
        out: &mut Vec<u8>,
        keys: usize,
        mut write: impl FnMut(&mut Vec<u8>, usize, &[u8]) -> bool,
    ) {
        let mut keep = out.len();
        for k in 0..keys {
            out.push(b':');
            match self.value(self.index.keys[k]) {
                Some(v) if write(out, k, v) => keep = out.len(),
                _ => out.push(b'.'),
            }
        }
        out.truncate(keep);
    }

    /// The sample over the merged alleles. `n_alleles` is how many the record
    /// has; `map_alleles` appends the record's allele for each merged one,
    /// given the sample's PLs and ploidy.
    fn push_remapped(
        &self,
        out: &mut Vec<u8>,
        keys: &[Vec<u8>],
        plans: &mut PlPlans,
        scratch: &mut Scratch,
        n_alleles: usize,
        map_alleles: impl FnOnce(Option<&IntList>, usize, &mut Vec<usize>),
    ) {
        let Scratch { pl, map } = scratch;
        let has_pl = keys
            .iter()
            .position(|k| k == b"PL")
            .and_then(|k| self.value(self.index.keys[k]))
            .map(|v| pl.set(v))
            .is_some();
        let ploidy = self
            .gt_ploidy()
            .or_else(|| has_pl.then(|| ploidy_from_pl(pl.len(), n_alleles))?)
            .unwrap_or(2);
        map.clear();
        map_alleles(has_pl.then_some(&*pl), ploidy, map);
        self.push_gt(out, ploidy);
        self.push_values(out, keys.len(), |out, k, v| {
            let start = out.len();
            let ok = match keys[k].as_slice() {
                b"PL" => push_remapped_pl(out, pl, plans.get(map, ploidy)),
                b"AD" => map.iter().enumerate().all(|(i, &j)| {
                    let x = v.split(|&b| b == b',').nth(j);
                    if i > 0 {
                        out.push(b',');
                    }
                    out.extend_from_slice(x.unwrap_or(b""));
                    x.is_some()
                }),
                _ => {
                    out.extend_from_slice(v);
                    true
                }
            };
            // A computed value can come out missing.
            let ok = ok && &out[start..] != b".";
            if !ok {
                out.truncate(start);
            }
            ok
        });
    }
}

/// PL over the merged alleles: each merged genotype takes the PL of the
/// sample genotype its alleles map to. False if the sample has too few PLs.
fn push_remapped_pl(out: &mut Vec<u8>, pl: &IntList, plan: &[u32]) -> bool {
    for (i, &j) in plan.iter().enumerate() {
        let Some(v) = pl.get(j as usize) else {
            return false;
        };
        if i > 0 {
            out.push(b',');
        }
        out.extend_from_slice(v);
    }
    true
}

fn push_no_call(out: &mut Vec<u8>, ploidy: usize, phased: bool) {
    out.push(b'.');
    for _ in 1..ploidy {
        out.extend_from_slice(if phased { b"|." } else { b"/." });
    }
}

fn fmt_num(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 9.0e15 {
        format!("{}", x as i64)
    } else {
        format_vcf_double(x)
    }
}

fn ploidy_from_pl(len: usize, alleles: usize) -> Option<usize> {
    (1..=20).find(|&p| super::genotype::genotype_count(p, alleles) == len)
}

fn build_header(
    readers: &[GvcfReader],
    contigs: &[(String, i64)],
    columns: &[Column],
    command: &str,
) -> String {
    let mut lines: BTreeSet<String> = BTreeSet::new();
    let mut ids: BTreeSet<String> = BTreeSet::new();
    for r in readers {
        for m in &r.meta {
            if m.starts_with("##fileformat")
                || m.starts_with("##contig")
                || m.starts_with("##source=CombineGVCFs")
            {
                continue;
            }
            // One definition per INFO/FORMAT/FILTER/ALT ID.
            if let Some(rest) = [
                "##INFO=<",
                "##FORMAT=<",
                "##FILTER=<",
                "##ALT=<",
                "##GATKCommandLine=<",
                "##gatkrsCommandLine=<",
            ]
            .iter()
            .find(|p| m.starts_with(**p))
            {
                let id = m[rest.len()..].split(',').next().unwrap_or("").to_string();
                if !ids.insert(format!("{rest}{id}")) {
                    continue;
                }
            }
            lines.insert(m.clone());
        }
    }
    let mut ensure = |prefix: &str, line: &str| {
        if ids.insert(prefix.to_string()) {
            lines.insert(line.to_string());
        }
    };
    ensure(
        "##FORMAT=<ID=MIN_DP",
        "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">",
    );
    ensure(
        "##INFO=<ID=DP",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
    );
    ensure(
        "##INFO=<ID=END",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">",
    );
    // Standard annotations that joint genotyping fills in later.
    ensure(
        "##INFO=<ID=AC",
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    );
    ensure(
        "##INFO=<ID=AF",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    );
    ensure(
        "##INFO=<ID=AN",
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
    );
    ensure(
        "##INFO=<ID=FS",
        "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
    );
    ensure(
        "##INFO=<ID=MQ",
        "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
    );
    ensure(
        "##INFO=<ID=QD",
        "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
    );
    ensure(
        "##INFO=<ID=SOR",
        "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
    );
    ensure(
        "##ALT=<ID=NON_REF",
        "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">",
    );
    lines.retain(|l| !l.starts_with("##gatkrsCommandLine=<ID=CombineGVCFs,"));
    lines.insert(format!(
        "##gatkrsCommandLine=<ID=CombineGVCFs,CommandLine=\"{}\">",
        command.replace('"', "'")
    ));
    lines.insert("##source=CombineGVCFs".to_string());
    let mut h = String::from("##fileformat=VCFv4.2\n");
    let (pre, post): (Vec<&String>, Vec<&String>) =
        lines.iter().partition(|l| l.as_str() < "##contig");
    for l in pre {
        h.push_str(l);
        h.push('\n');
    }
    for (n, l) in contigs {
        h.push_str(&format!("##contig=<ID={n},length={l}>\n"));
    }
    for l in post {
        h.push_str(l);
        h.push('\n');
    }
    h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for c in columns {
        h.push('\t');
        h.push_str(&c.name);
    }
    h.push('\n');
    h
}

pub fn input_list(path: &Path) -> Result<Vec<PathBuf>, Error> {
    let s = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(s.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(PathBuf::from)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int_list(v: &str) -> IntList {
        let mut l = IntList::default();
        l.set(v.as_bytes());
        l
    }

    /// The lines a walk over `records` (input, contig, first and last 1-based
    /// position, whether a block) writes, as `contig:start-end`, `*` for a variant.
    fn lines(
        records: &[(usize, usize, i64, i64, bool)],
        intervals: Option<Vec<(usize, i64, i64)>>,
    ) -> (Vec<String>, Walk) {
        let mut walk = Walk::new(3, intervals);
        let mut steps = Vec::new();
        for g in records.chunk_by(|a, b| (a.1, a.2) == (b.1, b.2)) {
            let new: Vec<Held> = g
                .iter()
                .map(|&(input, tid, first, end, block)| Held {
                    input,
                    seq: 0,
                    tid,
                    pos: first - 1,
                    end: end - 1,
                    block,
                })
                .collect();
            walk.join((g[0].1, g[0].2 - 1), &new, &mut steps);
        }
        walk.finish(&mut steps);
        let text = steps.iter().filter_map(|s| match s {
            Step::Block { from, end, .. } => Some(format!("{}:{}-{}", from.0, from.1 + 1, end + 1)),
            Step::Variant { at, .. } => Some(format!("{}:{}*", at.0, at.1 + 1)),
            _ => None,
        });
        (text.collect(), walk)
    }

    #[test]
    fn lines_follow_gatk_at_interval_edges() {
        // Input 1 starts inside a block of input 0, then a deletion of input 1.
        let records = [
            (0, 0, 1, 10, true),
            (1, 0, 4, 20, true),
            (0, 0, 11, 30, true),
            (1, 0, 21, 23, false),
            (1, 0, 24, 30, true),
        ];
        let (all, _) = lines(&records, None);
        let want = [
            "0:1-3", "0:4-10", "0:11-20", "0:21*", "0:22*", "0:23*", "0:24-30",
        ];
        assert_eq!(all, want);
        // Lines start with the records, before the interval 6-22, and end at
        // the last boundary inside it.
        let (cut, walk) = lines(&records[..4], Some(vec![(0, 5, 22)]));
        assert_eq!(cut, want[..5]);
        assert_eq!(walk.held.len(), 2);
        // Between intervals 6-12 and 27-40, one line covers the gap.
        let two = Some(vec![(0, 5, 12), (0, 26, 40)]);
        let (gap, _) = lines(&[records[0], records[1], records[2], records[4]], two);
        assert_eq!(gap, ["0:1-3", "0:4-10", "0:11-23", "0:24-30"]);
    }

    #[test]
    fn cut_records_go_on_to_the_next_contig_as_in_gatk() {
        let records = [
            (0, 0, 1, 50, true),
            (1, 0, 1, 60, true),
            (0, 1, 20, 40, true),
            (1, 1, 30, 40, true),
        ];
        let intervals = Some(vec![(0, 4, 10), (1, 24, 40)]);
        let (cut, walk) = lines(&records, intervals);
        assert_eq!(cut, ["0:1-19", "1:20-29", "1:30-40"]);
        assert!(walk.crossed && !walk.unsorted);
        // Here a line would go back to the first contig, where GATK stops too.
        let records = [
            (0, 0, 1, 50, true),
            (1, 0, 1, 60, true),
            (0, 1, 1, 3, true),
            (0, 1, 5, 9, true),
        ];
        let (_, walk) = lines(&records, Some(vec![(0, 0, 10), (1, 0, 40)]));
        assert!(walk.unsorted);
    }

    #[test]
    fn merged_span_del_takes_the_best_of_two() {
        // A deletion remapped to "*" beside an existing "*": GATK takes the
        // one with the lower hom-alt PL (here the second, 461 < 470).
        let site = SiteAlleles {
            alleles: vec![b"G".to_vec(), NON_REF.to_vec(), b"*".to_vec()],
        };
        let map = |pl: Option<&IntList>| {
            let mut m = Vec::new();
            site.relevant_alleles(&[0, 2, 1], &[0, 2, 2, 1], pl, 2, &mut m);
            m
        };
        let pl = int_list("1389,547,470,553,0,461,1280,540,543,1231");
        assert_eq!(map(Some(&pl)), vec![0, 2, 3]);
        assert_eq!(map(None), vec![0, 1, 3]);
    }

    #[test]
    fn a_depth_of_zero_is_written_as_in_gatk() {
        // Lines GATK 4.7.0.0 gives for the same files: the INFO DP of 0 stays
        // out, unless a record that starts there has it in its own INFO.
        let dir = std::env::temp_dir().join(format!("gatkrs-{}-depth0", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            path
        };
        let reference = file("r.fa", format!(">1\n{}\n", "A".repeat(60)));
        file("r.fa.fai", "1\t60\t3\t60\t61\n".into());
        file("r.dict", "@HD\tVN:1.6\n@SQ\tSN:1\tLN:60\n".into());
        let gvcf = |sample: &str, records: &str| {
            let head = "##fileformat=VCFv4.2\n\
                ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
            file(
                &format!("{sample}.g.vcf"),
                format!("{head}{sample}\n{records}"),
            )
        };
        let block = "1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=60\tGT:DP:GQ:MIN_DP:PL\t0/0:0:0:0:0,0,0\n";
        let tail = "GT:GQ:PL\t./.:0:0,0,0,0,0,0\n";
        let sites = format!(
            "1\t10\t.\tA\tC,<NON_REF>\t0\t.\t.\t{tail}1\t20\t.\tA\tC,<NON_REF>\t0\t.\tDP=0\t{tail}"
        );
        let cfg = CombineConfig {
            reference,
            inputs: vec![gvcf("s1", block), gvcf("s2", &sites)],
            output: dir.join("out.g.vcf"),
            intervals: None,
            threads: 1,
        };
        run(&cfg, "test").unwrap();
        let out = std::fs::read_to_string(&cfg.output).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        let info: Vec<_> = out
            .lines()
            .filter(|l| !l.starts_with('#') && l.contains("C,<NON_REF>"))
            .map(|l| l.split('\t').nth(7).unwrap())
            .collect();
        assert_eq!(info, [".", "DP=0"]);
    }

    #[test]
    fn only_deletions_span() {
        // Seen in a 100-sample cohort: past its first base, a record with a
        // deletion and an insertion is only the deletion.
        let mut site = SiteAlleles::new(b"T".to_vec());
        let ids = site.remap_alleles(
            7,
            [&b"T"[..], b"TGTAGATCTGGCTA", NON_REF].into_iter(),
            Kind::Span,
        );
        assert_eq!(ids, [0, 2, SiteAlleles::NONE, 1]);
        let mut map = Vec::new();
        site.relevant_alleles(&[0, 2, 1], &ids, None, 2, &mut map);
        assert_eq!(map, [0, 1, 3]);
    }

    #[test]
    fn remapped_pl_moves_missing_alleles_to_non_ref() {
        // Input alleles A,T,<NON_REF>; merged alleles A,G,T,<NON_REF>.
        let mut plans = PlPlans::default();
        let plan = plans.get(&[0, 2, 1, 2], 2).to_vec();
        let mut out = Vec::new();
        assert!(push_remapped_pl(&mut out, &int_list("0,1,2,3,4,5"), &plan));
        assert_eq!(out, b"0,3,5,1,4,2,3,5,4,5");
        // Too short a PL for the ploidy gives no value instead of a panic.
        assert!(!push_remapped_pl(&mut out, &int_list("0,1,2"), &plan));
    }

    #[test]
    fn int_lists_keep_only_integers() {
        let l = int_list("7,x,007,,-3,0");
        let v: Vec<&[u8]> = (0..l.len()).map(|i| l.get(i).unwrap()).collect();
        assert_eq!(v, [&b"7"[..], b"7", b"-3", b"0"]);
        assert_eq!(l.get(4), None);
    }

    #[test]
    fn no_calls_keep_ploidy_and_phasing() {
        let text = |ploidy, phased| {
            let mut v = Vec::new();
            push_no_call(&mut v, ploidy, phased);
            String::from_utf8(v).unwrap()
        };
        assert_eq!(text(2, false), "./.");
        assert_eq!(text(2, true), ".|.");
        assert_eq!(text(6, false), "./././././.");
    }

    #[test]
    fn merge_queue_breaks_ties_like_java_priority_queue() {
        // Four inputs whose next records all start at the same position.
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 10); 4],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![0, 3, 2, 1]);

        // Earlier starts always come first.
        let mut q = MergeQueue {
            heap: Vec::new(),
            keys: vec![(0, 30), (0, 10), (1, 5), (0, 20)],
            seq: 0,
        };
        for i in 0..4 {
            q.offer(i);
        }
        let order: Vec<usize> = std::iter::from_fn(|| q.poll()).collect();
        assert_eq!(order, vec![1, 3, 0, 2]);
    }
}
