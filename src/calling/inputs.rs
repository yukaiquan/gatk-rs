//! The reads of one sample out of several files, in the order in which GATK sees them.
//!
//! GATK merges the files as htsjdk's `MergingSamRecordIterator` does: of the next record of
//! every file, the smallest goes first, by position and then by what [`Rank`] holds. It
//! merges before it filters, so a record that is filtered out still holds back what comes
//! after it in its file. The order decides which reads stay at a crowded start.
//!
//! Records of two files can also be equal in all of that: the same read, aligned or
//! recalibrated twice, or one file given twice. Which goes first then depends on how
//! the files lie in Java's heap, and so on what was read before ([`Heads`]).
use super::io::{Alignments, Contig, Error, Interval, Keep, ReadCache, Reference};
use super::read::Read;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

/// What orders the records of one position: htsjdk's `SAMRecordCoordinateComparator`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Rank<N = Vec<u8>> {
    pub reverse: bool,
    pub name: N,
    pub flags: u16,
    pub mapq: u8,
    /// -1 for none, as is the position.
    pub mate_tid: i64,
    pub mate_start: i64,
    pub tlen: i64,
}

impl Rank {
    fn parts(&self) -> Rank<&[u8]> {
        Rank {
            reverse: self.reverse,
            name: &self.name,
            flags: self.flags,
            mapq: self.mapq,
            mate_tid: self.mate_tid,
            mate_start: self.mate_start,
            tlen: self.tlen,
        }
    }
}

impl Rank<&[u8]> {
    fn own(&self) -> Rank {
        Rank {
            reverse: self.reverse,
            name: self.name.to_vec(),
            flags: self.flags,
            mapq: self.mapq,
            mate_tid: self.mate_tid,
            mate_start: self.mate_start,
            tlen: self.tlen,
        }
    }
}

fn rank(read: &Read) -> Rank<&[u8]> {
    Rank {
        reverse: read.is_reverse(),
        name: &read.name,
        flags: read.flags,
        mapq: read.mapq,
        mate_tid: read.mate_tid.map_or(-1, |tid| tid as i64),
        mate_start: read.mate_start,
        tlen: read.tlen,
    }
}

/// Contig and start of a record.
type At = (usize, i64);

/// A read of a file, and the greatest rank among the records before it at its start, where
/// that is greater than its own: the read has to wait for that one.
#[derive(Clone)]
pub(super) struct Found {
    pub read: Arc<Read>,
    pub after: Option<Arc<Rank>>,
}

impl Found {
    pub fn new(read: Arc<Read>) -> Self {
        Self { read, after: None }
    }

    fn rank(&self) -> Rank<&[u8]> {
        self.after
            .as_ref()
            .map_or_else(|| rank(&self.read), |x| x.parts())
    }

    /// Let it wait for `other` too.
    fn wait(&mut self, other: &Arc<Rank>) {
        if other.parts() > self.rank() {
            self.after = Some(Arc::clone(other));
        }
    }
}

/// A record of a file: a read, or the rank of one that is filtered out.
pub(super) type Record = (At, Result<Arc<Read>, Rank>);

/// The reads of a piece of a file, and the greatest rank at its last start: the next
/// piece can go on there.
#[derive(Default)]
pub(super) struct Piece {
    pub reads: Vec<Found>,
    last: Option<(At, Arc<Rank>)>,
}

impl Piece {
    /// For reads that no other file is merged with.
    pub fn alone(reads: Vec<Arc<Read>>) -> Self {
        let reads = reads.into_iter().map(Found::new).collect();
        Self { reads, last: None }
    }

    /// For consecutive `records` of a file.
    pub fn of(records: Vec<Record>) -> Self {
        let mut out = Self::default();
        let mut groups = records.chunk_by(|a, b| a.0 == b.0).peekable();
        while let Some(group) = groups.next() {
            if let [(_, Ok(read))] = group
                && groups.peek().is_some()
            {
                out.reads.push(Found::new(Arc::clone(read)));
                continue;
            }
            let mut greatest: Option<Arc<Rank>> = None;
            for record in group {
                let own = rank_of(record);
                let waits = greatest.as_ref().is_some_and(|x| **x > own);
                if let Ok(read) = &record.1 {
                    out.reads.push(Found {
                        read: Arc::clone(read),
                        after: greatest.clone().filter(|_| waits),
                    });
                }
                if !waits {
                    greatest = Some(Arc::new(own));
                }
            }
            out.last = greatest.map(|x| (group[0].0, x));
        }
        out
    }

    /// Its reads, where `before` is the last start of the pieces before it in the file,
    /// with the greatest rank there. Leaves the same for the next piece.
    pub fn follow<'a>(
        &'a self,
        before: &mut Option<(At, Arc<Rank>)>,
    ) -> impl Iterator<Item = Found> + 'a {
        let held = before.take();
        *before = match (&held, &self.last) {
            (Some(x), Some(y)) if x.0 == y.0 && x.1 > y.1 => held.clone(),
            (_, Some(y)) => Some(y.clone()),
            (_, None) => held.clone(),
        };
        self.reads.iter().map(move |found| {
            let mut found = found.clone();
            if let Some((at, rank)) = &held
                && *at == (found.read.tid, found.read.start)
            {
                found.wait(rank);
            }
            found
        })
    }
}

/// The files of one sample.
pub struct Inputs {
    files: Vec<Alignments>,
    pub sample: String,
}

impl Inputs {
    pub fn open(paths: &[PathBuf], reference: &Reference) -> Result<Self, Error> {
        let open = |path: &PathBuf| Alignments::open(path, reference);
        let files: Vec<Alignments> = paths.iter().map(open).collect::<Result<_, _>>()?;
        let (first, others) = files.split_first().ok_or("no input files")?;
        let named = |file: &Alignments| file.path().display().to_string();
        if let Some(other) = others.iter().find(|x| x.sample != first.sample) {
            return Err(format!(
                "the input files are of different samples: {} in {} and {} in {}. HaplotypeCaller \
                 takes several files of one sample; call each sample with -ERC GVCF and join \
                 them with GenotypeGVCFs",
                first.sample,
                named(first),
                other.sample,
                named(other)
            )
            .into());
        }
        let contigs = |file: &Alignments| -> Vec<(String, i64)> {
            file.contigs()
                .into_iter()
                .map(|c| (c.name, c.len))
                .collect()
        };
        if let Some(other) = others.iter().find(|x| contigs(x) != contigs(first)) {
            return Err(format!(
                "{} and {} do not list the same contigs in the same order. Files that are \
                 called together have to be aligned to one reference",
                named(first),
                named(other)
            )
            .into());
        }
        if !others.is_empty()
            && let Some(file) = files.iter().find(|x| !x.says_sorted())
        {
            return Err(format!(
                "{}: its header does not say that it is sorted by position (SO:coordinate), which \
                 GATK needs to merge it with others. samtools sort writes that",
                named(file)
            )
            .into());
        }
        let sample = first.sample.clone();
        Ok(Self { files, sample })
    }

    /// The contigs of their headers.
    pub fn contigs(&self) -> Vec<Contig> {
        self.files[0].contigs()
    }

    /// Reads overlapping an interval that `keep` lets through, sorted by start and in the
    /// order of GATK. With several files that holds for a start at which all reads overlap
    /// the interval. `caches` has one for each file.
    pub fn fetch(
        &mut self,
        interval: Interval,
        keep: &Keep,
        caches: &[ReadCache],
    ) -> Result<Fetched, Error> {
        if let ([file], [cache]) = (&mut self.files[..], caches) {
            let found = file.fetch(interval, keep, cache)?;
            let reads = found.into_iter().map(|x| x.read).collect();
            return Ok(Fetched {
                reads,
                tied: Vec::new(),
            });
        }
        let mut all: Vec<(Found, usize)> = Vec::new();
        for (i, (file, cache)) in self.files.iter_mut().zip(caches).enumerate() {
            let found = file.fetch(interval, keep, cache)?;
            all.extend(found.into_iter().map(|x| (x, i)));
        }
        all.sort_by(|a, b| order(&a.0, &b.0));
        let mut tied = Vec::new();
        for equal in all.chunk_by(|a, b| order(&a.0, &b.0).is_eq()) {
            let [(first, file), others @ ..] = equal else {
                continue;
            };
            if others.iter().all(|x| x.1 == *file) {
                continue;
            }
            if others.iter().any(|x| !alike(&first.read, &x.0.read)) {
                tied.push(first.read.start);
            }
        }
        Ok(Fetched {
            reads: all.into_iter().map(|x| x.0.read).collect(),
            tied,
        })
    }

    /// The reads that `keep` lets through and that start in an interval, in the order of GATK
    /// also where records of several files are equal in rank. What is found out about that
    /// order on the way goes to `known`.
    pub fn untied(
        &mut self,
        (tid, start, end): Interval,
        keep: &Keep,
        known: &Known,
    ) -> Result<Vec<Arc<Read>>, Error> {
        let seen = keep.seen.as_ref().ok_or("one file has no ties")?;
        let (first, last) = seen.bounds(tid);
        let mut known = known.0.lock().unwrap();
        let before = known.range((tid, i64::MIN)..=(tid, start)).next_back();
        let before = before.map(|(at, heap)| (at.1, heap.clone()));
        let mut back = 200;
        loop {
            let from = start - back;
            back *= 8;
            let (mut at, mut before) = match &before {
                Some((at, heap)) if from <= *at => (*at, Before::Known(vec![heap.clone()])),
                _ if from <= first => (i64::MIN, Before::Nothing),
                _ if self.files.len() <= MOST_ARRANGED => (from, Before::Unknown),
                _ => continue,
            };
            while at < start {
                let to = at.max(first).saturating_add(STEP).min(start);
                let records = self.records((tid, at, to), (first, last), keep)?;
                let (heaps, _) = merged(&records, to, before);
                if let [heap] = &heaps[..] {
                    known.insert((tid, to), heap.clone());
                }
                (at, before) = (to, Before::Known(heaps));
            }
            let records = self.records((tid, at, end), (first, last), keep)?;
            let (heaps, reads) = merged(&records, end, before);
            if let [heap] = &heaps[..] {
                known.insert((tid, end), heap.clone());
            }
            if let Some(reads) = reads {
                return Ok(reads);
            }
        }
    }

    /// The records of each file that start in an interval, and at least one more, unless
    /// that was the last that GATK reads between `first` and `last`.
    fn records(
        &mut self,
        (tid, start, end): Interval,
        (first, last): (i64, i64),
        keep: &Keep,
    ) -> Result<Vec<Vec<Record>>, Error> {
        let of_file = |file: &mut Alignments| {
            let mut ahead = 500;
            loop {
                let to = (end + ahead).min(last);
                let mut records = file.records((tid, start.max(first), to), keep)?;
                records.retain(|x| x.0.1 >= start);
                if to == last || records.last().is_some_and(|x| x.0.1 >= end) {
                    return Ok(records);
                }
                ahead *= 8;
            }
        };
        self.files.iter_mut().map(of_file).collect()
    }
}

/// How the files lie in the heap at some places: behind all records that start before.
#[derive(Default)]
pub struct Known(Mutex<BTreeMap<At, Vec<usize>>>);

/// Reads of an interval.
pub struct Fetched {
    pub reads: Vec<Arc<Read>>,
    /// The starts where reads of several files are equal in rank but not in all else, so
    /// that their order is not known yet.
    pub tied: Vec<i64>,
}

fn alike(a: &Read, b: &Read) -> bool {
    let indel = |x: &Read| {
        x.indel_qual
            .as_ref()
            .map(|x| (x.insertion.clone(), x.deletion.clone()))
    };
    rank(a) == rank(b)
        && a.tags == b.tags
        && a.cigar[..] == b.cigar[..]
        && a.seq == b.seq
        && a.qual == b.qual
        && indel(a) == indel(b)
}

/// So much of the files is read at once on the way to a stretch with ties.
const STEP: i64 = 200_000;

/// With more files than this, they can lie in the heap in too many ways to try them all.
const MOST_ARRANGED: usize = 6;

/// What is known of the heap before the first record.
enum Before {
    /// GATK starts to read here.
    Nothing,
    /// It is one of these.
    Known(Vec<Vec<usize>>),
    Unknown,
}

/// Merges the `records` of each file that start before `end` as htsjdk does. Returns how the
/// files can lie in the heap after that, and the reads, if their order is the same for all
/// that is possible before.
fn merged(
    records: &[Vec<Record>],
    end: i64,
    before: Before,
) -> (Vec<Vec<usize>>, Option<Vec<Arc<Read>>>) {
    let ranks: Vec<Vec<(At, Rank)>> = (records.iter())
        .map(|file| file.iter().map(|x| (x.0, rank_of(x))).collect())
        .collect();
    let with = |heap| Heads {
        next: vec![0; ranks.len()],
        heap,
    };
    let all = match before {
        Before::Nothing => vec![with(Vec::new()).offered(&ranks)],
        Before::Known(heaps) => heaps.into_iter().map(with).collect(),
        Before::Unknown => with(Vec::new()).arranged(&ranks),
    };
    let count: usize = (ranks.iter())
        .map(|x| x.partition_point(|x| x.0.1 < end))
        .sum();
    // The ways that are left, and whether all took the same records so far.
    let (mut all, mut same) = (all, true);
    let mut reads = Vec::new();
    for _ in 0..count {
        let taken: Vec<_> = all.iter_mut().map(|heads| heads.poll(&ranks)).collect();
        same &= taken.iter().all(|x| *x == taken[0]);
        if let Some(&(file, i)) = taken.first()
            && let Ok(read) = &records[file][i].1
        {
            reads.push(Arc::clone(read));
        }
        if all.len() > 1 {
            all.sort_unstable();
            all.dedup();
        }
    }
    let mut heaps: Vec<Vec<usize>> = all.into_iter().map(|x| x.heap).collect();
    heaps.sort_unstable();
    heaps.dedup();
    (heaps, same.then_some(reads))
}

/// The next record of each file, and the files as they lie in the `PriorityQueue` of
/// htsjdk's `MergingSamRecordIterator`. A file without more records is not in it.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Heads {
    next: Vec<usize>,
    heap: Vec<usize>,
}

type Ranks = [Vec<(At, Rank)>];

impl Heads {
    fn order(&self, ranks: &Ranks, a: usize, b: usize) -> Ordering {
        ranks[a][self.next[a]].cmp(&ranks[b][self.next[b]])
    }

    /// With all files added one after the other.
    fn offered(mut self, ranks: &Ranks) -> Self {
        for file in 0..ranks.len() {
            self.offer(ranks, file);
        }
        self
    }

    /// Every way in which the files can lie in the heap.
    fn arranged(&self, ranks: &Ranks) -> Vec<Self> {
        let files: Vec<usize> = (0..ranks.len()).filter(|&i| !ranks[i].is_empty()).collect();
        let mut out = vec![self.clone()];
        for k in 0..files.len() {
            let longer = out.iter().flat_map(|x| {
                let others = files.iter().filter(|file| !x.heap.contains(file));
                let fits = others
                    .filter(|&&file| k == 0 || x.order(ranks, x.heap[(k - 1) / 2], file).is_le());
                fits.map(|&file| {
                    let mut x = x.clone();
                    x.heap.push(file);
                    x
                })
            });
            out = longer.collect();
        }
        out
    }

    /// Adds a file, unless it is through.
    fn offer(&mut self, ranks: &Ranks, file: usize) {
        if self.next[file] == ranks[file].len() {
            return;
        }
        let mut k = self.heap.len();
        self.heap.push(file);
        while k > 0 {
            let parent = (k - 1) / 2;
            if self.order(ranks, file, self.heap[parent]).is_ge() {
                break;
            }
            self.heap.swap(k, parent);
            k = parent;
        }
    }

    /// Takes the smallest record: its file and its place there.
    fn poll(&mut self, ranks: &Ranks) -> (usize, usize) {
        let file = self.heap.swap_remove(0);
        let n = self.heap.len();
        let mut k = 0;
        while k < n / 2 {
            let (left, right) = (2 * k + 1, 2 * k + 2);
            let heap = &self.heap;
            let second = right < n && self.order(ranks, heap[left], heap[right]).is_gt();
            let child = if second { right } else { left };
            if self.order(ranks, heap[k], heap[child]).is_le() {
                break;
            }
            self.heap.swap(k, child);
            k = child;
        }
        let taken = (file, self.next[file]);
        self.next[file] += 1;
        self.offer(ranks, file);
        taken
    }
}

fn rank_of(record: &Record) -> Rank {
    match &record.1 {
        Ok(read) => rank(read).own(),
        Err(rank) => rank.clone(),
    }
}

/// The smallest of the next records goes first, so a read comes out when all others that
/// still wait are behind something greater than what it had to wait for.
fn order(a: &Found, b: &Found) -> Ordering {
    (a.read.start.cmp(&b.read.start)).then_with(|| a.rank().cmp(&b.rank()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::read::flag;

    fn record(start: i64, name: &str, flags: u16, kept: bool) -> Record {
        let read = Read {
            name: name.as_bytes().into(),
            flags,
            start,
            ..Read::default()
        };
        let rank = rank(&read).own();
        (
            (read.tid, start),
            if kept { Ok(Arc::new(read)) } else { Err(rank) },
        )
    }

    /// Merges as htsjdk does, and leaves out what is filtered.
    fn slowly(files: &[Vec<Record>]) -> Vec<String> {
        let mut next = vec![0; files.len()];
        let mut out = Vec::new();
        let key = |x: &Record| {
            let own = match &x.1 {
                Ok(read) => rank(read).own(),
                Err(rank) => rank.clone(),
            };
            (x.0, own)
        };
        loop {
            let waiting = (0..files.len()).filter(|&i| next[i] < files[i].len());
            let Some(i) = waiting.min_by_key(|&i| key(&files[i][next[i]])) else {
                return out;
            };
            if let Ok(read) = &files[i][next[i]].1 {
                out.push(String::from_utf8_lossy(&read.name).into_owned());
            }
            next[i] += 1;
        }
    }

    #[test]
    fn files_are_merged_as_htsjdk_merges_them() {
        let mut random = numbers();
        for _ in 0..500 {
            let files: Vec<Vec<Record>> = (0..3)
                .map(|file| {
                    let mut starts: Vec<i64> = (0..random(12)).map(|_| random(3) as i64).collect();
                    starts.sort_unstable();
                    let one = |start| {
                        let name = format!("{}{file}", random(30));
                        let flags = [0, flag::REVERSE][random(2) as usize];
                        record(start, &name, flags, random(3) > 0)
                    };
                    starts.into_iter().map(one).collect()
                })
                .collect();
            let mut all: Vec<Found> = Vec::new();
            for file in &files {
                // However the file is cut into pieces.
                let mut before = None;
                let size = 1 + random(4) as usize;
                let pieces: Vec<Piece> = file
                    .chunks(size)
                    .map(|x| Piece::of(x.iter().map(copy).collect()))
                    .collect();
                for piece in &pieces {
                    all.extend(piece.follow(&mut before));
                }
            }
            all.sort_by(order);
            let names = all
                .iter()
                .map(|x| String::from_utf8_lossy(&x.read.name).into_owned());
            assert_eq!(names.collect::<Vec<_>>(), slowly(&files));
        }
    }

    #[test]
    fn equal_records_go_as_in_javas_heap() {
        // What `java.util.PriorityQueue` gives for records that differ in their starts only.
        let starts: [&[i64]; 5] = [
            &[1, 1, 2, 5],
            &[1, 2, 2],
            &[1, 1, 3, 3],
            &[2, 3],
            &[2, 2, 2, 5, 5],
        ];
        let of = |v: &&[i64]| v.iter().map(|&x| record(x, "r", 0, true)).collect();
        let files: Vec<Vec<Record>> = starts.iter().map(of).collect();
        let (_, reads) = merged(&files, 9, Before::Nothing);
        let order: String = reads.unwrap().iter().map(|x| which(&files, x)).collect();
        assert_eq!(order, "abacceaedebbcdcaee");
    }

    /// The file that a read is from.
    fn which(files: &[Vec<Record>], read: &Arc<Read>) -> char {
        let has = |x: &Vec<Record>| {
            let same = |x: &Record| x.1.as_ref().is_ok_and(|x| Arc::ptr_eq(x, read));
            x.iter().any(same)
        };
        char::from(b'a' + files.iter().position(has).unwrap() as u8)
    }

    #[test]
    fn the_order_of_equal_records_is_known_only_where_it_is_certain() {
        let mut random = numbers();
        let (mut known, mut unknown) = (0, 0);
        for round in 0..2000 {
            let files: Vec<Vec<Record>> = (0..2 + round % 3)
                .map(|_| {
                    let mut starts: Vec<i64> = (0..random(25)).map(|_| random(20) as i64).collect();
                    starts.sort_unstable();
                    let names = ["a", "a", "b"];
                    let one = |x| record(x, names[random(3) as usize], 0, random(4) > 0);
                    let mut file: Vec<Record> = starts.into_iter().map(one).collect();
                    file.sort_by_key(|x| (x.0, rank_of(x)));
                    file
                })
                .collect();
            let order =
                |x: &[Arc<Read>]| -> Vec<*const Read> { x.iter().map(Arc::as_ptr).collect() };
            let (_, all) = merged(&files, 99, Before::Nothing);
            let all = all.unwrap();
            let (from, to) = (5 + random(5) as i64, 11 + random(5) as i64);
            let after =
                |x: &Vec<Record>, from| x.iter().filter(|x| x.0.1 >= from).map(copy).collect();
            let rest =
                |from: i64| -> Vec<Vec<Record>> { files.iter().map(|x| after(x, from)).collect() };
            let want = all
                .iter()
                .filter(|x| (from..to).contains(&x.start))
                .cloned();
            let want = order(&want.collect::<Vec<_>>());
            // In two goes, the second from where the first ended.
            let (heaps, _) = merged(&files, from, Before::Nothing);
            assert_eq!(heaps.len(), 1);
            let (_, reads) = merged(&rest(from), to, Before::Known(heaps.clone()));
            assert_eq!(order(&reads.unwrap()), want);
            // Without what came before.
            let (ways, reads) = merged(&rest(0), from, Before::Unknown);
            assert!(ways.contains(&heaps[0]));
            match merged(&rest(from), to, Before::Known(ways)).1 {
                Some(reads) => {
                    known += 1;
                    assert_eq!(order(&reads), want);
                }
                None => unknown += 1,
            }
            drop(reads);
        }
        assert!(known > 20 && unknown > 20, "{known} {unknown}");
    }

    fn numbers() -> impl FnMut(u64) -> u64 {
        let mut seed = 1u64;
        move |n| {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 33) % n
        }
    }

    fn copy(x: &Record) -> Record {
        let record = match &x.1 {
            Ok(read) => Ok(Arc::clone(read)),
            Err(rank) => Err(rank.clone()),
        };
        (x.0, record)
    }
}
