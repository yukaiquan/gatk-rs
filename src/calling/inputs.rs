//! The reads of one sample out of several files, in the order in which GATK sees them.
//!
//! GATK merges the files as htsjdk's `MergingSamRecordIterator` does: of the next record of
//! every file, the smallest goes first, by position and then by what [`Rank`] holds. It
//! merges before it filters, so a record that is filtered out still holds back what comes
//! after it in its file. The order decides which reads stay at a crowded start.
use super::io::{Alignments, Contig, Error, Interval, Keep, ReadCache, Reference};
use super::read::Read;
use std::cmp::Ordering;
use std::path::PathBuf;
use std::sync::Arc;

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
        let parts = |x: &Record| match &x.1 {
            Ok(read) => rank(read).own(),
            Err(rank) => rank.clone(),
        };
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
                let own = parts(record);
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
    ) -> Result<Vec<Arc<Read>>, Error> {
        let mut all: Vec<Found> = Vec::new();
        for (file, cache) in self.files.iter_mut().zip(caches) {
            all.extend(file.fetch(interval, keep, cache)?);
        }
        if self.files.len() > 1 {
            all.sort_by(order);
        }
        Ok(all.into_iter().map(|x| x.read).collect())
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
        let mut seed = 1u64;
        let mut random = |n: u64| {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            (seed >> 33) % n
        };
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

    fn copy(x: &Record) -> Record {
        let record = match &x.1 {
            Ok(read) => Ok(Arc::clone(read)),
            Err(rank) => Err(rank.clone()),
        };
        (x.0, record)
    }
}
