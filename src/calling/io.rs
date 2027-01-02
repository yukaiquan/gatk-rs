//! Reference and alignment input for the calling pipeline (noodles-based).

use super::bytes::Bytes;
use super::cram_mates;
use super::files::named;
use super::filters::Filters;
use super::inputs::{Found, Piece, Rank, Record};
use super::read::{self, DEFAULT_INDEL_QUAL, IndelQual, Op, Read};
use noodles::core::{Position, Region};
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Value, value::Array};
use noodles::sam::header::record::value::map::reference_sequence::tag;
use noodles::{bam, cram, csi, fasta, sam};
use std::collections::{HashMap, HashSet};
use std::ffi::OsStr;
use std::fs::File;
use std::hash::{DefaultHasher, Hasher as _};
use std::io::{self, Seek as _, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

pub type Error = Box<dyn std::error::Error + Send + Sync>;

#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub len: i64,
    /// Its `##contig` line, where the input has one or says more than this.
    pub line: Option<String>,
}

impl Contig {
    pub fn new(name: impl Into<String>, len: i64) -> Self {
        let (name, line) = (name.into(), None);
        Self { name, len, line }
    }
}

/// `[start, end)` on a contig, 0-based.
pub type Interval = (usize, i64, i64);

/// Indexed FASTA reference (requires .fai).
pub struct Reference {
    path: PathBuf,
    pub contigs: Vec<Contig>,
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
}

impl Reference {
    pub fn open(path: &Path) -> Result<Self, Error> {
        named(path, File::open(path))?;
        let reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| {
                let path = path.display();
                format!("{path}: cannot open its index {path}.fai (samtools faidx makes it): {e}")
            })?;
        let contigs = reader
            .index()
            .as_ref()
            .iter()
            .map(|r| Contig::new(r.name().to_string(), r.length() as i64))
            .collect();
        Ok(Self {
            path: path.to_path_buf(),
            contigs,
            reader,
        })
    }
    pub fn reopen(&self) -> Result<Self, Error> {
        let mut again = Self::open(&self.path)?;
        again.contigs.clone_from(&self.contigs);
        Ok(again)
    }

    /// Number the contigs as `input` lists them, which is the order GATK works
    /// and writes in. Returns `intervals` in the new numbering, `None` where
    /// the input does not have the contig.
    pub fn follow(
        &mut self,
        contigs: Vec<Contig>,
        input: &Path,
        intervals: &[Interval],
    ) -> Result<Vec<Option<Interval>>, Error> {
        let numbers: HashMap<&str, usize> = (contigs.iter().enumerate())
            .map(|(i, c)| (c.name.as_str(), i))
            .collect();
        let mut shared = 0;
        for own in &self.contigs {
            let Some(&i) = numbers.get(own.name.as_str()) else {
                continue;
            };
            shared += 1;
            if contigs[i].len != own.len {
                return Err(format!(
                    "{}: contig {} has {} bases there and {} in the reference",
                    input.display(),
                    own.name,
                    contigs[i].len,
                    own.len
                )
                .into());
            }
        }
        if shared == 0 && !contigs.is_empty() {
            let input = input.display();
            return Err(format!("{input}: no contig in common with the reference").into());
        }
        let renumber = |&(tid, a, b): &Interval| {
            let name = self.contigs[tid].name.as_str();
            numbers.get(name).map(|&i| (i, a, b))
        };
        let intervals = intervals.iter().map(renumber).collect();
        self.contigs = contigs;
        Ok(intervals)
    }

    /// The names of the contigs that the reference has a sequence of.
    pub fn own(&self) -> HashSet<&[u8]> {
        let index = self.reader.index().as_ref();
        index.iter().map(|r| r.name().as_ref()).collect()
    }

    /// The first contig that the reference has no sequence of.
    pub fn absent(&self) -> Option<&Contig> {
        let own = self.own();
        self.contigs
            .iter()
            .find(|c| !own.contains(c.name.as_bytes()))
    }
    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn tid(&self, name: &str) -> Option<usize> {
        self.contigs.iter().position(|c| c.name == name)
    }
    /// Uppercase bases of [start, end) (0-based, clipped to the contig).
    pub fn fetch(&mut self, tid: usize, start: i64, end: i64) -> Result<Vec<u8>, Error> {
        let c = &self.contigs[tid];
        let s = start.max(0);
        let e = end.min(c.len);
        if e <= s {
            return Ok(Vec::new());
        }
        let region = Region::new(
            c.name.as_str(),
            Position::try_from((s + 1) as usize)?..=Position::try_from(e as usize)?,
        );
        let rec = (self.reader.query(&region)).map_err(|e| {
            let path = self.path.display();
            format!(
                "{path}: cannot read contig {} ({e}). Its .fai may belong to another file",
                c.name
            )
        })?;
        let mut v: Vec<u8> = rec.sequence().as_ref().to_vec();
        for b in v.iter_mut() {
            *b = match b.to_ascii_uppercase() {
                x @ (b'A' | b'C' | b'G' | b'T') => x,
                _ => b'N',
            };
        }
        Ok(v)
    }
}

/// Which reads of a file are kept when it is read.
#[derive(Clone)]
pub struct Keep {
    /// All that `read` lets through passes these too; they are asked first, for what a
    /// record's flags and mapping quality decide.
    pub filters: Arc<Filters>,
    pub read: Arc<dyn Fn(&Read) -> bool + Send + Sync>,
    /// Only where the file is merged with others: whether GATK, reading only its
    /// intervals, comes across a record of this stretch.
    pub seen: Option<Arc<Seen>>,
}

/// What GATK reads of each contig: sorted, separate stretches [start, end).
pub struct Seen(pub Vec<Vec<(i64, i64)>>);

impl Seen {
    /// Whether it comes across a record of this stretch.
    pub fn sees(&self, (tid, start, end): Interval) -> bool {
        let v = &self.0[tid];
        let i = v.partition_point(|&(_, e)| e <= start);
        v.get(i).is_some_and(|&(s, _)| s < end)
    }

    /// The first position that it reads on a contig, and the end of the last.
    pub fn bounds(&self, tid: usize) -> (i64, i64) {
        let v = &self.0[tid];
        match (v.first(), v.last()) {
            (Some(first), Some(last)) => (first.0, last.1),
            _ => (0, 0),
        }
    }
}

impl Keep {
    /// Add a record to `out`. What the flags and the mapping quality turn down is not
    /// looked at any further.
    fn take<R: sam::alignment::Record>(
        &self,
        rec: &R,
        header: &sam::Header,
        out: &mut Taken,
    ) -> io::Result<()> {
        let mut read = None;
        if self.may_take(rec)? && !out.skips(rec, header)? {
            read = convert(rec, header)?.filter(|r| (self.read)(r));
            if let (Some(read), Some(references)) = (&mut read, &out.references) {
                add_edit_tags(read, rec, header, references)?;
            }
        }
        match (&self.seen, read.map(Arc::new)) {
            (None, read) => out.reads.extend(read),
            (Some(_), Some(read)) => out.records.push(((read.tid, read.start), Ok(read))),
            (Some(seen), None) => {
                if let Some((stretch, rank)) = ranked(rec, header)?
                    && seen.sees(stretch)
                {
                    out.records.push(((stretch.0, stretch.1), Err(rank)));
                }
            }
        }
        Ok(())
    }

    fn may_take<R: sam::alignment::Record>(&self, rec: &R) -> io::Result<bool> {
        let (flags, mapq) = (rec.flags()?.into(), mapq(rec)?);
        Ok(self.filters.pass_flags(flags, mapq))
    }
}

fn mapq<R: sam::alignment::Record>(rec: &R) -> io::Result<u8> {
    Ok(rec.mapping_quality().transpose()?.map_or(255, u8::from))
}

/// Contig and position of the mate; -1 without a contig.
fn mate<R: sam::alignment::Record>(
    rec: &R,
    header: &sam::Header,
) -> io::Result<(Option<usize>, i64)> {
    let tid = rec.mate_reference_sequence_id(header).transpose()?;
    let start = rec.mate_alignment_start().transpose()?;
    let start = start.filter(|_| tid.is_some());
    Ok((tid, start.map_or(-1, |p| usize::from(p) as i64 - 1)))
}

/// What [`Keep::take`] let through of a file, in its order.
#[derive(Default)]
struct Taken {
    /// From a CRAM, which does not have the bases of a read past the end of its contig.
    cram: bool,
    /// For a CRAM that is merged with other files.
    references: Option<fasta::Repository>,
    reads: Vec<Arc<Read>>,
    /// Instead of the reads, where the file is merged with others.
    records: Vec<Record>,
}

impl Taken {
    fn skips<R: sam::alignment::Record>(&self, rec: &R, header: &sam::Header) -> io::Result<bool> {
        Ok(self.cram && reaches_past_contig(rec, header)?)
    }

    fn piece(self) -> Piece {
        match self.records.is_empty() {
            true => Piece::alone(self.reads),
            false => Piece::of(self.records),
        }
    }
}

/// The stretch of a record that is filtered out, and its rank.
fn ranked<R: sam::alignment::Record>(
    rec: &R,
    header: &sam::Header,
) -> io::Result<Option<(Interval, Rank)>> {
    let tid = rec.reference_sequence_id(header).transpose()?;
    let (Some(tid), Some(start)) = (tid, rec.alignment_start().transpose()?) else {
        return Ok(None);
    };
    let flags = u16::from(rec.flags()?);
    let start = usize::from(start) as i64 - 1;
    // A read that is not aligned has the position of its mate.
    let end = match flags & read::flag::UNMAPPED {
        0 => rec.alignment_end().transpose()?,
        _ => None,
    };
    let end = end.map_or(start + 1, |x| usize::from(x) as i64);
    let (mate_tid, mate_start) = mate(rec, header)?;
    let rank = Rank {
        reverse: flags & read::flag::REVERSE != 0,
        name: rec.name().map_or(Vec::new(), |n| n.to_vec()),
        flags,
        mapq: mapq(rec)?,
        mate_tid: mate_tid.map_or(-1, |tid| tid as i64),
        mate_start,
        tlen: rec.template_length()?.into(),
    };
    Ok(Some(((tid, start, end), rank)))
}

/// Reads that were read and decoded, for all workers: both passes look at every
/// read, neighbouring windows share some, and a CRAM container is decoded as a
/// whole however little of it a window needs.
///
/// A piece is a tile of a BAM or a container of a CRAM. It stays until the run
/// has moved past it ([`ReadCache::release`]); asked for again, it is read again.
#[derive(Default)]
pub struct ReadCache {
    /// What the run reads, sorted and apart; BAM tiles do not reach beyond it.
    stretches: Vec<Interval>,
    slots: Mutex<HashMap<u64, Slot>>,
}

struct Slot {
    /// Contig and position where the piece ends.
    end: (usize, i64),
    /// Empty until one worker has read the piece; others wait for it.
    piece: Arc<Mutex<Option<Arc<Piece>>>>,
}

impl ReadCache {
    /// Bases in a tile of a BAM.
    const TILE: i64 = 50_000;

    /// For a run that reads these `stretches`.
    pub fn new(stretches: impl Iterator<Item = Interval>) -> Self {
        let mut stretches: Vec<Interval> = stretches.collect();
        stretches.sort_unstable();
        let mut apart: Vec<Interval> = Vec::new();
        for x in stretches {
            match apart.last_mut() {
                Some(last) if last.0 == x.0 && x.1 <= last.2 => last.2 = last.2.max(x.2),
                _ => apart.push(x),
            }
        }
        Self {
            stretches: apart,
            slots: Mutex::default(),
        }
    }

    /// The stretch that holds all of [start, end).
    fn stretch(&self, (tid, start, end): Interval) -> Option<Interval> {
        let after = self
            .stretches
            .partition_point(|x| (x.0, x.1) <= (tid, start));
        let found = self.stretches[..after].last().copied();
        found.filter(|x| x.0 == tid && end <= x.2)
    }

    /// The key of the tile that starts at `lo`. The others are positions in a CRAM,
    /// which do not have the highest bit.
    fn tile(tid: usize, lo: i64) -> u64 {
        1 << 63 | (tid as u64) << 32 | lo as u64
    }

    /// Forget the pieces that end before `pos`.
    pub fn release(&self, tid: usize, pos: i64) {
        let mut slots = self.slots.lock().unwrap();
        slots.retain(|_, slot| slot.end >= (tid, pos));
    }

    /// The piece `key`, which `read` reads if it is not held.
    fn piece(
        &self,
        key: u64,
        end: (usize, i64),
        read: impl FnOnce() -> Result<Piece, Error>,
    ) -> Result<Arc<Piece>, Error> {
        let piece = {
            let mut slots = self.slots.lock().unwrap();
            let slot = slots.entry(key).or_insert_with(|| Slot {
                end,
                piece: Arc::default(),
            });
            Arc::clone(&slot.piece)
        };
        // A worker that failed here has ended the run.
        let mut piece = piece.lock().unwrap();
        if let Some(piece) = &*piece {
            return Ok(Arc::clone(piece));
        }
        let mut new = read()?;
        new.reads.sort_by_key(|x| x.read.start);
        Ok(Arc::clone(piece.insert(Arc::new(new))))
    }
}

/// Coordinate-sorted, indexed alignment file (BAM with BAI/CSI, or CRAM with CRAI).
pub struct Alignments {
    path: PathBuf,
    pub header: sam::Header,
    inner: Inner,
    pub sample: String,
}

enum Inner {
    Bam(Box<bam::io::IndexedReader<noodles::bgzf::io::Reader<File>>>),
    Cram(Box<Cram>),
}

struct Cram {
    reader: cram::io::IndexedReader<File>,
    references: fasta::Repository,
    /// Per contig, the containers with reads of it, in the order of the index.
    containers: HashMap<usize, Vec<Stored>>,
}

/// A container of a CRAM, as far as one contig goes.
#[derive(Clone, Copy)]
struct Stored {
    /// The first and last position (from 1) of its reads.
    first: i64,
    last: i64,
    /// The last position of any container so far.
    reach: i64,
    /// Its place in the file.
    offset: u64,
    /// Contig and position where it ends, which can be on a later contig.
    end: (usize, i64),
}

impl Cram {
    fn open(path: &Path, reference: &Reference) -> Result<Self, Error> {
        check_cram_version(path)?;
        // CRAM decoding needs the reference sequences; reuse the indexed FASTA given with -R.
        let fasta = fasta::io::indexed_reader::Builder::default()
            .build_from_path(reference.path())
            .map_err(|e| format!("{}: {e}", reference.path().display()))?;
        let references =
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fasta));
        let index = find_index(path, ".cram", &["crai"])
            .ok_or_else(|| no_index(path, "CRAM", "for S.cram: S.crai or S.cram.crai"))?;
        warn_if_older(&index, path);
        let index =
            cram::crai::fs::read(&index).map_err(|e| format!("{}: {e}", index.display()))?;
        let reader = cram::io::indexed_reader::Builder::default()
            .set_reference_sequence_repository(references.clone())
            .set_index(index)
            .build_from_path(path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let mut containers: HashMap<usize, Vec<Stored>> = HashMap::new();
        let mut ends: HashMap<u64, (usize, i64)> = HashMap::new();
        for x in reader.index() {
            let (Some(tid), Some(start)) = (x.reference_sequence_id(), x.alignment_start()) else {
                continue;
            };
            let start = usize::from(start) as i64;
            let end = start + x.alignment_span() as i64 - 1;
            if end < start {
                continue;
            }
            // A container with several slices has a line for each.
            let of_contig = containers.entry(tid).or_default();
            match of_contig.last_mut() {
                Some(own) if own.offset == x.offset() => {
                    (own.first, own.last) = (own.first.min(start), own.last.max(end));
                }
                _ => of_contig.push(Stored {
                    first: start,
                    last: end,
                    reach: 0,
                    offset: x.offset(),
                    end: (0, 0),
                }),
            }
            let of_file = ends.entry(x.offset()).or_default();
            *of_file = (*of_file).max((tid, end));
        }
        for of_contig in containers.values_mut() {
            of_contig.sort_by_key(|x| (x.first, x.offset));
            let mut reach = 0;
            for own in of_contig {
                reach = reach.max(own.last);
                (own.reach, own.end) = (reach, ends[&own.offset]);
            }
        }
        Ok(Self {
            reader,
            references,
            containers,
        })
    }

    /// The containers with reads that overlap an interval.
    fn near(&self, (tid, start, end): Interval) -> Vec<Stored> {
        let containers = self.containers.get(&tid).map_or(&[][..], |v| v);
        let from = containers.partition_point(|x| x.reach <= start);
        let near = containers[from..].iter().take_while(|x| x.first <= end);
        near.filter(|x| x.last > start).copied().collect()
    }

    /// The reads of the container at `offset`.
    fn container(&mut self, header: &sam::Header, offset: u64, keep: &Keep) -> io::Result<Piece> {
        let mut out = Taken {
            cram: true,
            ..Taken::default()
        };
        self.take(header, offset, keep, &mut out)?;
        Ok(out.piece())
    }

    fn take(
        &mut self,
        header: &sam::Header,
        offset: u64,
        keep: &Keep,
        out: &mut Taken,
    ) -> io::Result<()> {
        self.reader.get_mut().seek(SeekFrom::Start(offset))?;
        let mut container = cram::io::reader::Container::default();
        self.reader.read_container(&mut container)?;
        out.references = keep.seen.is_some().then(|| self.references.clone());
        let take = |record: &cram_mates::Linked<cram::Record>| {
            keep.take(record, header, out).map(|()| true)
        };
        cram_mates::each_record(&container, &self.references, header, take)?;
        Ok(())
    }
}

/// Whether a read ends past its contig, so that a CRAM does not have the bases
/// it is written against. That is an error, but for a read with a skipped
/// region (`N`), which no GATK caller takes.
fn reaches_past_contig(
    rec: &impl sam::alignment::Record,
    header: &sam::Header,
) -> io::Result<bool> {
    let tid = rec.reference_sequence_id(header).transpose()?;
    let sequence = tid.and_then(|tid| header.reference_sequences().get_index(tid));
    let (Some((name, map)), Some(start)) = (sequence, rec.alignment_start().transpose()?) else {
        return Ok(false);
    };
    let length = usize::from(map.length());
    // Most reads need no look at the CIGAR.
    if usize::from(start) + rec.sequence().len() + 10_000 <= length {
        return Ok(false);
    }
    let (mut end, mut skips) = (usize::from(start) - 1, false);
    for op in rec.cigar().iter() {
        let op = op?;
        if op.kind().consumes_reference() {
            end += op.len();
        }
        skips |= op.kind() == Kind::Skip;
    }
    if end > length && !skips {
        let read = rec.name().map(|n| n.to_string()).unwrap_or_default();
        return Err(io::Error::other(format!(
            "read {read} reaches past the end of contig {name}"
        )));
    }
    Ok(end > length)
}

/// The index of an alignment file, found as htsjdk's `SamFiles.findIndex` finds
/// it: `S.bai` or `S.csi` for `S.bam`, then `S.bam.bai` or `S.bam.csi`, and if
/// `S.bam` is a symbolic link the same beside the file that it leads to.
fn find_index(path: &Path, own: &str, kinds: &[&str]) -> Option<PathBuf> {
    let beside = |path: &Path| {
        let name = path.as_os_str();
        let short = name.to_str().and_then(|n| n.strip_suffix(own));
        [short.map(OsStr::new), Some(name)]
            .into_iter()
            .flatten()
            .flat_map(|stem| kinds.iter().map(move |kind| (stem, kind)))
            .map(|(stem, kind)| {
                let mut index = stem.to_owned();
                index.push(".");
                index.push(kind);
                PathBuf::from(index)
            })
            .find(|index| index.is_file())
    };
    beside(path).or_else(|| beside(&path.canonicalize().ok()?))
}

fn no_index(path: &Path, kind: &str, names: &str) -> Error {
    let path = path.display();
    format!("{path}: cannot find the index of this {kind} file ({names})").into()
}

/// Refuse an index that points where its file can't have reads. A `.bai` has no checksum,
/// and reads that a damaged one doesn't lead to would be missed without a word.
fn check_index<I>(index: &csi::binning_index::Index<I>, length: u64) -> io::Result<()>
where
    I: csi::binning_index::index::reference_sequence::Index,
{
    use csi::binning_index::BinningIndex as _;
    let bins = (1u64 << (3 * (u32::from(index.depth()) + 1))) / 7;
    for sequence in index.reference_sequences() {
        for (&id, bin) in sequence.bins() {
            let within = bin
                .chunks()
                .iter()
                .all(|chunk| chunk.start() <= chunk.end() && chunk.end().compressed() <= length);
            if id as u64 >= bins || !within {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "the index is damaged, or belongs to another file; make it again \
                     (samtools index)",
                ));
            }
        }
    }
    Ok(())
}

/// An index that was made before its file was last written may belong to an earlier one.
/// Copying can also do this to good files, so it is only said, as htsjdk does.
fn warn_if_older(index: &Path, path: &Path) {
    // Each thread opens the files.
    static SAID: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());
    let written = |path: &Path| std::fs::metadata(path)?.modified();
    let (Ok(index_time), Ok(time)) = (written(index), written(path)) else {
        return;
    };
    let mut said = SAID.lock().unwrap_or_else(|e| e.into_inner());
    if index_time < time && !said.iter().any(|x| x == index) {
        said.push(index.to_owned());
        eprintln!(
            "warning: {} is older than {}; if the file has changed since, make the index again",
            index.display(),
            path.display()
        );
    }
}

impl Alignments {
    pub fn open(path: &Path, reference: &Reference) -> Result<Self, Error> {
        let name = path.to_string_lossy().to_ascii_lowercase();
        let (header, inner) = if name.ends_with(".cram") {
            let mut cram = Cram::open(path, reference)?;
            let header = named(path, cram.reader.read_header())?;
            (header, Inner::Cram(Box::new(cram)))
        } else {
            let index = find_index(path, ".bam", &["bai", "csi"]).ok_or_else(|| {
                no_index(
                    path,
                    "BAM",
                    "for S.bam: S.bai, S.bam.bai, S.csi or S.bam.csi",
                )
            })?;
            let builder = bam::io::indexed_reader::Builder::default();
            let length = named(path, std::fs::metadata(path))?.len();
            let builder = match index.extension().is_some_and(|e| e == "bai") {
                true => bam::bai::fs::read(&index).and_then(|i| {
                    check_index(&i, length)?;
                    Ok(builder.set_index(i))
                }),
                false => csi::fs::read(&index).and_then(|i| {
                    check_index(&i, length)?;
                    Ok(builder.set_index(i))
                }),
            };
            warn_if_older(&index, path);
            let mut reader = builder
                .map_err(|e| format!("{}: {e}", index.display()))?
                .build_from_path(path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let header = named(path, reader.read_header())?;
            (header, Inner::Bam(Box::new(reader)))
        };
        let sample = sample_name(&header, path)?;
        Ok(Self {
            path: path.to_owned(),
            header,
            inner,
            sample,
        })
    }

    /// The contigs of the header.
    pub fn contigs(&self) -> Vec<Contig> {
        let sequences = self.header.reference_sequences().iter();
        let contigs = sequences.map(|(name, map)| {
            let mut contig = Contig::new(name.to_string(), usize::from(map.length()) as i64);
            if let Some(assembly) = map.other_fields().get(&tag::ASSEMBLY_ID) {
                let mut text = assembly.to_string();
                if text.contains([' ', ',']) {
                    text = format!("\"{}\"", text.replace('"', "\\\""));
                }
                contig.line = Some(format!(
                    "##contig=<ID={},length={},assembly={text}>",
                    contig.name, contig.len
                ));
            }
            contig
        });
        contigs.collect()
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Whether the header says that the records are sorted by position.
    pub fn says_sorted(&self) -> bool {
        let header = self.header.header();
        header.is_some_and(|x| {
            x.other_fields()
                .get(b"SO")
                .is_some_and(|so| so == "coordinate")
        })
    }

    /// All records that overlap an interval, and maybe some before it, in the order of
    /// the file.
    pub(super) fn records(
        &mut self,
        (tid, start, end): Interval,
        keep: &Keep,
    ) -> Result<Vec<Record>, Error> {
        let Some((_, map)) = self.header.reference_sequences().get_index(tid) else {
            return Ok(Vec::new());
        };
        let interval = (tid, start, end.min(usize::from(map.length()) as i64));
        let (header, mut out) = (&self.header, Taken::default());
        match &mut self.inner {
            Inner::Bam(reader) => bam_records(reader, header, interval, keep, &mut out)?,
            Inner::Cram(cram) => {
                out.cram = true;
                for Stored { offset, .. } in cram.near(interval) {
                    cram.take(header, offset, keep, &mut out)?;
                }
            }
        }
        let mut records = out.records;
        records.retain(|x| x.0.0 == tid && x.0.1 < end);
        Ok(records)
    }

    /// Reads overlapping [start, end) on contig `tid` of the header that `keep`
    /// lets through, sorted by start.
    pub(super) fn fetch(
        &mut self,
        (tid, start, end): Interval,
        keep: &Keep,
        cache: &ReadCache,
    ) -> Result<Vec<Found>, Error> {
        let Some((_, map)) = self.header.reference_sequences().get_index(tid) else {
            return Ok(Vec::new());
        };
        let end = end.min(usize::from(map.length()) as i64);
        let start = start.max(0);
        let wanted = |x: &Found| {
            let r = &x.read;
            r.tid == tid && r.end() > start && r.start < end
        };
        let mut out: Vec<Found> = Vec::new();
        let (header, file) = (&self.header, self.path.display());
        let unreadable = |e: Error| -> Error {
            format!(
                "{file}: cannot be read ({e}). The file may be damaged, or its index may \
                 belong to another one"
            )
            .into()
        };
        match &mut self.inner {
            Inner::Bam(reader) => {
                if let Some(stretch) = cache.stretch((tid, start, end)) {
                    let first = start / ReadCache::TILE;
                    for tile in first..=(end - 1).max(start) / ReadCache::TILE {
                        let lo = (tile * ReadCache::TILE).max(stretch.1);
                        let hi = ((tile + 1) * ReadCache::TILE).min(stretch.2);
                        let key = ReadCache::tile(tid, lo);
                        let read =
                            || bam_reads(reader, header, (tid, lo, hi), keep).map_err(unreadable);
                        let piece = cache.piece(key, (tid, hi), read)?;
                        // A read over the edge of two tiles is in both.
                        let reads = &piece.reads;
                        let new = reads.partition_point(|x| tile > first && x.read.start < lo);
                        out.extend(reads[new..].iter().filter(|x| wanted(x)).cloned());
                    }
                } else {
                    let piece =
                        bam_reads(reader, header, (tid, start, end), keep).map_err(unreadable)?;
                    out.extend(piece.reads.into_iter().filter(wanted));
                }
            }
            Inner::Cram(cram) => {
                let mut before = None;
                for Stored {
                    offset, end: last, ..
                } in cram.near((tid, start, end))
                {
                    let read = || {
                        cram.container(header, offset, keep).map_err(|e| -> Error {
                            format!("{file}: CRAM decoding failed ({e}); check that -R is the reference the CRAM was written against").into()
                        })
                    };
                    let piece = cache.piece(offset, last, read)?;
                    out.extend(piece.follow(&mut before).filter(wanted));
                }
            }
        }
        out.sort_by_key(|x| x.read.start);
        Ok(out)
    }
}

/// The reads of a BAM that overlap [start, end) of a contig and pass `keep`.
fn bam_reads(
    reader: &mut bam::io::IndexedReader<noodles::bgzf::io::Reader<File>>,
    header: &sam::Header,
    interval: Interval,
    keep: &Keep,
) -> Result<Piece, Error> {
    let mut out = Taken::default();
    bam_records(reader, header, interval, keep, &mut out)?;
    Ok(out.piece())
}

fn bam_records(
    reader: &mut bam::io::IndexedReader<noodles::bgzf::io::Reader<File>>,
    header: &sam::Header,
    (tid, start, end): Interval,
    keep: &Keep,
    out: &mut Taken,
) -> Result<(), Error> {
    let sequence = header.reference_sequences().get_index(tid);
    let Some((name, _)) = sequence.filter(|_| start < end) else {
        return Ok(());
    };
    let region = Region::new(
        name.clone(),
        Position::try_from((start + 1) as usize)?..=Position::try_from(end as usize)?,
    );
    let mut query = reader.query(header, &region)?;
    let mut record = bam::Record::default();
    while query.read_record(&mut record)? != 0 {
        keep.take(&record, header, out)?;
    }
    Ok(())
}

/// noodles reads CRAM 3.0 and 3.1; older files fail later with an unclear checksum error.
fn check_cram_version(path: &Path) -> Result<(), Error> {
    use std::io::Read as _;
    let mut magic = [0u8; 6];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    if &magic[..4] != b"CRAM" {
        return Err(format!("{}: not a CRAM file", path.display()).into());
    }
    if magic[4] != 3 {
        return Err(format!(
            "{}: CRAM version {}.{} is not supported; convert it to CRAM 3.0/3.1 or BAM",
            path.display(),
            magic[4],
            magic[5]
        )
        .into());
    }
    Ok(())
}

fn sample_name(header: &sam::Header, path: &Path) -> Result<String, Error> {
    let mut names: Vec<String> = Vec::new();
    for (_, rg) in header.read_groups() {
        if let Some(sm) = rg.other_fields().get(b"SM") {
            let s = sm.to_string();
            if !names.contains(&s) {
                names.push(s);
            }
        }
    }
    match names.len() {
        1 => Ok(names.pop().unwrap()),
        0 => Err(format!("{}: no read group with SM (sample) tag", path.display()).into()),
        _ => Err(format!(
            "{}: multiple samples in read groups ({}); one sample per GVCF",
            path.display(),
            names.join(",")
        )
        .into()),
    }
}

fn convert<R: sam::alignment::Record>(rec: &R, header: &sam::Header) -> io::Result<Option<Read>> {
    let flags = u16::from(rec.flags()?);
    let Some(tid) = rec.reference_sequence_id(header).transpose()? else {
        return Ok(None);
    };
    let Some(pos) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let Some(tags) = Tags::read(rec)? else {
        return Ok(None);
    };
    let mut cigar = Vec::new();
    for op in rec.cigar().iter() {
        let op = op?;
        let o = match op.kind() {
            Kind::Match => Op::M,
            Kind::Insertion => Op::I,
            Kind::Deletion => Op::D,
            Kind::Skip => Op::N,
            Kind::SoftClip => Op::S,
            Kind::HardClip => Op::H,
            Kind::Pad => Op::P,
            Kind::SequenceMatch => Op::Eq,
            Kind::SequenceMismatch => Op::X,
        };
        cigar.push((o, op.len() as u32));
    }
    // Original hard clips are tracked as counts, not CIGAR operators.
    let hard_left = cigar
        .iter()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    let hard_right = cigar
        .iter()
        .rev()
        .take_while(|(o, _)| *o == Op::H)
        .map(|(_, l)| *l)
        .sum::<u32>();
    cigar.retain(|(o, _)| *o != Op::H);
    let bases = rec.sequence();
    let name = rec.name().map_or(&[][..], |n| n.as_ref());
    // The name, bases and qualities share a buffer.
    let mut text: Vec<u8> = Vec::with_capacity(name.len() + 2 * bases.len());
    text.extend_from_slice(name);
    text.extend(bases.iter().map(|b| match b.to_ascii_uppercase() {
        x @ (b'A' | b'C' | b'G' | b'T') => x,
        _ => b'N',
    }));
    // A read without base qualities ("*") fails GATK's WellformedReadFilter.
    let quals = rec.quality_scores();
    for q in quals.iter() {
        text.push(q?);
    }
    let from = name.len() + bases.len();
    if text.get(from) == Some(&0xff) {
        text.truncate(from);
    }
    let parts = [name.len(), bases.len(), text.len() - from];
    let [name, seq, qual] = Bytes::split(&text, parts);
    let (mate_tid, mate_start) = mate(rec, header)?;
    Ok(Some(Read {
        name,
        flags,
        tid,
        start: usize::from(pos) as i64 - 1,
        mapq: mapq(rec)?,
        cigar: cigar.into(),
        seq,
        qual,
        mate_tid,
        mate_start,
        tlen: rec.template_length()? as i64,
        hard_left,
        hard_right,
        tags: tags.hash,
        indel_qual: tags.indel_qual(rec.sequence().len())?,
    }))
}

fn hash_array(values: &Array<'_>, hash: &mut DefaultHasher) -> io::Result<()> {
    macro_rules! add {
        ($values:expr) => {
            for x in $values.iter() {
                hash.write_i64(x?.into());
            }
        };
    }
    match values {
        Array::Int8(v) => add!(v),
        Array::UInt8(v) => add!(v),
        Array::Int16(v) => add!(v),
        Array::UInt16(v) => add!(v),
        Array::Int32(v) => add!(v),
        Array::UInt32(v) => add!(v),
        Array::Float(v) => {
            for x in v.iter() {
                hash.write_u32(x?.to_bits());
            }
        }
    }
    Ok(())
}

fn hash_tag(tag: &[u8], value: &Value<'_>) -> io::Result<u64> {
    let mut hash = DefaultHasher::new();
    hash.write(tag);
    match value {
        Value::Character(c) => hash.write_u8(*c),
        Value::Float(x) => hash.write_u32(x.to_bits()),
        Value::String(s) | Value::Hex(s) => hash.write(s),
        Value::Array(values) => hash_array(values, &mut hash)?,
        number => hash.write_i64(number.as_int().unwrap_or_default()),
    }
    Ok(hash.finish())
}

/// Gives a read from a CRAM the MD and NM that htsjdk works out where the CRAM does not
/// have them, so that it is no copy of a read in a BAM that lacks them.
fn add_edit_tags<R: sam::alignment::Record>(
    read: &mut Read,
    rec: &R,
    header: &sam::Header,
    references: &fasta::Repository,
) -> io::Result<()> {
    let (mut md, mut nm) = (true, true);
    for field in rec.data().iter() {
        match field?.0.as_ref() {
            b"MD" => md = false,
            b"NM" => nm = false,
            _ => {}
        }
    }
    let name = header.reference_sequences().get_index(read.tid);
    let (true, Some((name, _))) = (md || nm, name) else {
        return Ok(());
    };
    let Some(reference) = references.get(name)? else {
        return Ok(());
    };
    let bases: &[u8] = reference.as_ref();
    let (text, edits) = edits(read, bases.get(read.start as usize..).unwrap_or_default());
    let mut add = |tag: &[u8], value| -> io::Result<()> {
        read.tags = read.tags.wrapping_add(hash_tag(tag, &value)?);
        Ok(())
    };
    if md {
        add(b"MD", Value::String(text.as_bytes().into()))?;
    }
    if nm {
        add(b"NM", Value::Int32(edits))?;
    }
    Ok(())
}

/// The MD and NM of a read on a `reference` from its start on.
fn edits(read: &Read, reference: &[u8]) -> (String, i32) {
    let (mut md, mut nm, mut same) = (String::new(), 0, 0);
    let (mut at, mut i) = (0, 0);
    let base = |at: usize| reference.get(at).map_or(b'N', u8::to_ascii_uppercase);
    for &(op, n) in &read.cigar[..] {
        let n = n as usize;
        match op {
            Op::I => nm += n as i32,
            Op::D => {
                md.push_str(&format!("{same}^"));
                md.extend((at..at + n).map(|k| char::from(base(k))));
                (nm, same) = (nm + n as i32, 0);
            }
            op if op.consumes_ref() && op.consumes_read() => {
                for k in 0..n {
                    let other = base(at + k);
                    if read.seq[i + k].eq_ignore_ascii_case(&other) {
                        same += 1;
                    } else {
                        md.push_str(&format!("{same}{}", char::from(other)));
                        (nm, same) = (nm + 1, 0);
                    }
                }
            }
            _ => {}
        }
        at += if op.consumes_ref() { n } else { 0 };
        i += if op.consumes_read() { n } else { 0 };
    }
    md.push_str(&same.to_string());
    (md, nm)
}

/// The tags of a record that calling looks at.
#[derive(Default)]
struct Tags {
    insertion: Option<Vec<u8>>,
    deletion: Option<Vec<u8>>,
    /// Of all tags and their values, in whatever order.
    hash: u64,
}

impl Tags {
    /// `None` for a read without a read group, which GATK leaves out
    /// (`WellformedReadFilter`).
    fn read<R: sam::alignment::Record>(rec: &R) -> io::Result<Option<Self>> {
        let mut tags = Self::default();
        let mut grouped = false;
        let quals = |v: Value<'_>| match v {
            Value::String(s) => Some(s.iter().map(|b| b.wrapping_sub(33)).collect()),
            _ => None,
        };
        for field in rec.data().iter() {
            let (tag, value) = field?;
            tags.hash = tags.hash.wrapping_add(hash_tag(tag.as_ref(), &value)?);
            match tag.as_ref() {
                b"RG" => grouped = true,
                b"BI" => tags.insertion = quals(value),
                b"BD" => tags.deletion = quals(value),
                _ => {}
            }
        }
        Ok(grouped.then_some(tags))
    }

    fn indel_qual(self, len: usize) -> io::Result<Option<Box<IndelQual>>> {
        if self.insertion.is_none() && self.deletion.is_none() {
            return Ok(None);
        }
        let fill = |q: Option<Vec<u8>>| q.unwrap_or_else(|| vec![DEFAULT_INDEL_QUAL; len]);
        let (insertion, deletion) = (fill(self.insertion), fill(self.deletion));
        if insertion.len() != len || deletion.len() != len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "a read's BI or BD tag has another length than its sequence",
            ));
        }
        Ok(Some(Box::new(IndelQual {
            insertion,
            deletion,
        })))
    }
}

#[cfg(test)]
mod tests {
    use super::{check_cram_version, check_index, find_index, reaches_past_contig, sam};

    #[test]
    fn edits_are_written_as_htsjdk_writes_them() {
        use super::{Op, Read, edits};
        let text = |cigar: &[(Op, u32)], seq: &str, reference: &str| {
            let read = Read {
                cigar: cigar.to_vec().into(),
                seq: seq.as_bytes().to_vec().into(),
                ..Read::default()
            };
            edits(&read, reference.as_bytes())
        };
        assert_eq!(text(&[(Op::M, 4)], "ACGT", "acgt"), ("4".into(), 0));
        assert_eq!(text(&[(Op::M, 4)], "TCGA", "ACGT"), ("0A2T0".into(), 2));
        let mixed = [
            (Op::S, 1),
            (Op::M, 2),
            (Op::I, 1),
            (Op::M, 1),
            (Op::D, 2),
            (Op::M, 2),
        ];
        assert_eq!(text(&mixed, "GACTGAT", "ACGTTCT"), ("3^TT0C1".into(), 4));
    }

    fn with_magic(name: &str, magic: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("gatkrs-{}-{name}", std::process::id()));
        std::fs::write(&p, magic).unwrap();
        p
    }

    #[test]
    fn cram_version_gate() {
        for (name, magic, ok) in [
            ("v30.cram", &b"CRAM\x03\x00"[..], true),
            ("v31.cram", &b"CRAM\x03\x01"[..], true),
            ("v21.cram", &b"CRAM\x02\x01"[..], false),
            ("bam.cram", &b"BAM\x01\x00\x00"[..], false),
        ] {
            let p = with_magic(name, magic);
            assert_eq!(check_cram_version(&p).is_ok(), ok, "{name}");
            std::fs::remove_file(p).unwrap();
        }
    }

    #[test]
    fn an_index_that_cannot_be_right_is_refused() {
        use noodles::bgzf::VirtualPosition;
        use noodles::csi::binning_index::{
            Index,
            index::{
                Header, ReferenceSequence,
                reference_sequence::{Bin, bin::Chunk, index::LinearIndex},
            },
        };
        let refused = |bin: usize, from: u64, to: u64| {
            let at = |x: u64| VirtualPosition::try_from((x, 0)).unwrap();
            let bins = [(bin, Bin::new(vec![Chunk::new(at(from), at(to))]))];
            let of = ReferenceSequence::new(bins.into_iter().collect(), LinearIndex::new(), None);
            let index = Index::<LinearIndex>::builder()
                .set_header(Header::default())
                .set_reference_sequences(vec![of])
                .build();
            check_index(&index, 1_000).is_err()
        };
        assert!(!refused(4_681, 100, 1_000));
        assert!(!refused(37_448, 100, 100));
        assert!(refused(37_449, 100, 200));
        assert!(refused(4_681, 100, 1_001));
        assert!(refused(4_681, 200, 100));
    }

    #[test]
    fn an_index_is_found_under_the_names_gatk_knows() {
        let root = std::env::temp_dir().join(format!("gatkrs-index-{}", std::process::id()));
        std::fs::create_dir_all(root.join("a.b")).unwrap();
        let bam = root.join("a.b/S.1.bam");
        let find = |path: &std::path::Path| {
            let found = find_index(path, ".bam", &["bai", "csi"])?;
            Some(found.file_name()?.to_str()?.to_owned())
        };
        assert_eq!(find(&bam), None);
        // From the last choice to the first, as in GATK 4.7.0.0.
        for name in ["S.1.bam.csi", "S.1.bam.bai", "S.1.csi", "S.1.bai"] {
            std::fs::write(root.join("a.b").join(name), "").unwrap();
            assert_eq!(find(&bam).as_deref(), Some(name));
        }
        #[cfg(unix)]
        {
            std::fs::write(&bam, "").unwrap();
            let link = root.join("link.bam");
            std::os::unix::fs::symlink(&bam, &link).unwrap();
            assert_eq!(find(&link).as_deref(), Some("S.1.bai"));
            std::fs::write(root.join("link.bam.csi"), "").unwrap();
            assert_eq!(find(&link).as_deref(), Some("link.bam.csi"));
        }
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn what_is_read_is_found_in_its_stretch() {
        let given = [(1, 0, 50), (0, 100, 200), (0, 150, 300), (0, 400, 500)];
        let cache = super::ReadCache::new(given.into_iter());
        assert_eq!(cache.stretch((0, 120, 290)), Some((0, 100, 300)));
        assert_eq!(cache.stretch((0, 400, 500)), Some((0, 400, 500)));
        assert_eq!(cache.stretch((1, 10, 50)), Some((1, 0, 50)));
        for outside in [(0, 90, 120), (0, 250, 420), (0, 499, 501), (1, 50, 51)] {
            assert_eq!(cache.stretch(outside), None);
        }
    }

    #[test]
    fn a_read_past_the_end_of_its_contig_is_noticed() {
        let text = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n";
        let header: sam::Header = text.parse().unwrap();
        let past = |start: usize, cigar: &str| {
            let line = format!("r1\t0\tc1\t{start}\t60\t{cigar}\t*\t0\t0\tACGTA\tIIIII\n");
            let mut reader = sam::io::Reader::new(line.as_bytes());
            let mut record = sam::Record::default();
            reader.read_record(&mut record).unwrap();
            reaches_past_contig(&record, &header).map_err(|e| e.to_string())
        };
        assert_eq!(past(96, "5M"), Ok(false));
        assert!(past(97, "5M").unwrap_err().contains("contig c1"));
        // GATK leaves such a read out whatever it covers.
        assert_eq!(past(90, "2M20N3M"), Ok(true));
        assert_eq!(past(97, "4M1S"), Ok(false));
    }
}
