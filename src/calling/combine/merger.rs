//! Writes the merged lines.
use super::Place;
use super::format::Formats;
use super::info::Info;
use super::pieces::{Done, Piece};
use super::record::{Active, Names, Record};
use super::sample::{Given, SampleText, Scratch, push_block, push_no_call};
use super::site::{Kind, SiteAlleles, Variant};
use super::sweep::{Slot, Unusual};
use super::walk::Step;
use crate::calling::genotype::PlPlans;
use crate::calling::gvcf::scan::LastFormat;
use crate::calling::gvcf::{Rec, RefCache, drop_unused_format, gt_ploidy, push_int};
use crate::calling::info::InfoTypes;
use crate::calling::io::{Contig, Error, Reference};
use crate::calling::vcfout::{Segment, Shape};
use std::sync::{Arc, Mutex};

/// Merges pieces. The buffers and tables it keeps never change the output.
pub(super) struct Merger {
    reference: Reference,
    refc: RefCache,
    contigs: Vec<Contig>,
    /// Compression level, or `None` for plain text, and what is left out.
    output: (Option<u32>, Shape),
    /// Whether every position has its own line, which then never has END.
    bp: bool,
    /// The records of each input that take part.
    active: Vec<Active>,
    /// The number of the last piece, whose end `active` stands at.
    piece: usize,
    /// Where the last record with ALT alleles starts.
    newest: Place,
    names: Arc<Names>,
    format: LastFormat,
    /// Active records by FORMAT column.
    by_format: Vec<usize>,
    /// The key set of all active records, until `by_format` gains or loses a column.
    block_keys: Option<usize>,
    columns: Vec<Column>,
    /// The places in `columns` of each input's samples.
    places: Vec<Vec<u32>>,
    blocks: Blocks,
    formats: Formats,
    types: Arc<InfoTypes>,
    plans: PlPlans,
    pub line: Vec<u8>,
}

/// The sample columns of the last block line. Most of them are the same in
/// the next one, which copies whatever lies between the columns of the inputs
/// that have another record.
#[derive(Default)]
struct Blocks {
    text: Vec<u8>,
    /// Where each column ends.
    ends: Vec<u32>,
    /// The keys the columns were written for, or `None` if they are of no use.
    keys: Option<usize>,
    /// The columns to write anew, one bit each.
    stale: Vec<u64>,
    /// The last `text`, for its buffer.
    old: Vec<u8>,
}

impl Blocks {
    fn set_stale(&mut self, places: &[u32]) {
        for &c in places {
            self.stale[c as usize / 64] |= 1 << (c % 64);
        }
    }

    /// Write the stale columns with `write` and move the others.
    fn renew(&mut self, mut write: impl FnMut(&mut Vec<u8>, usize)) {
        std::mem::swap(&mut self.text, &mut self.old);
        let (text, old, ends) = (&mut self.text, &self.old, &mut self.ends);
        text.clear();
        text.reserve(old.len() + 1024);
        // The first column not dealt with yet, and where it started.
        let (mut next, mut start) = (0, 0);
        let keep = |text: &mut Vec<u8>, ends: &mut [u32], start: usize| {
            if let Some(&end) = ends.last() {
                let shift = (text.len() as u32).wrapping_sub(start as u32);
                text.extend_from_slice(&old[start..end as usize]);
                ends.iter_mut().for_each(|x| *x = x.wrapping_add(shift));
            }
        };
        for (w, stale) in self.stale.iter_mut().enumerate() {
            while *stale != 0 {
                let c = 64 * w + stale.trailing_zeros() as usize;
                *stale &= *stale - 1;
                let end = ends[c] as usize;
                keep(text, &mut ends[next..c], start);
                write(text, c);
                ends[c] = text.len() as u32;
                (next, start) = (c + 1, end);
            }
        }
        keep(text, &mut ends[next..], start);
    }
}

#[derive(Clone)]
pub(super) struct Column {
    input: usize,
    col: usize,
    pub name: String,
    /// The keys that the last block line has a value for.
    in_block: Given,
    /// The last text written for this sample's reference block in a variant's
    /// line, what it was written for and the keys that it has a value for.
    text: Vec<u8>,
    text_key: TextKey,
    given: Given,
}

impl Column {
    pub fn new(input: usize, col: usize, name: String) -> Self {
        Self {
            input,
            col,
            name,
            in_block: Given::default(),
            text: Vec::new(),
            text_key: NO_TEXT,
            given: Given::default(),
        }
    }
}

/// A reference block's text depends only on the record, the output's FORMAT
/// keys and its number of alleles.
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

impl Merger {
    pub fn new(
        reference: Reference,
        contigs: &[Contig],
        output: (Option<u32>, Shape),
        bp: bool,
        inputs: usize,
        columns: &[Column],
        types: Arc<InfoTypes>,
    ) -> Self {
        let mut places = vec![Vec::new(); inputs];
        for (i, c) in columns.iter().enumerate() {
            places[c.input].push(i as u32);
        }
        Self {
            reference,
            refc: RefCache::default(),
            contigs: contigs.to_vec(),
            output,
            bp,
            active: (0..inputs).map(|_| Active::default()).collect(),
            piece: 0,
            newest: (0, -1),
            names: Arc::default(),
            format: LastFormat::default(),
            by_format: Vec::new(),
            block_keys: None,
            columns: columns.to_vec(),
            places,
            blocks: Blocks {
                ends: vec![0; columns.len()],
                stale: vec![0; columns.len().div_ceil(64)],
                ..Blocks::default()
            },
            formats: Formats::default(),
            types,
            plans: PlPlans::default(),
            line: Vec::new(),
        }
    }

    /// Take over the records that a piece goes on with.
    fn enter(&mut self, piece: &mut Piece, spent: &mut Vec<Vec<u8>>) {
        // Right after the piece before, its records are still here.
        let follows = self.piece > 0 && self.piece + 1 == piece.number;
        self.piece = piece.number;
        self.names = piece.names.clone();
        if !follows {
            for i in 0..self.active.len() {
                while let Some(seq) = self.active[i].first.as_ref().map(Record::seq) {
                    self.retire(i, seq, spent);
                }
            }
            for (i, x) in std::mem::take(&mut piece.live) {
                self.activate(i, x);
            }
        }
    }

    /// Write the merged records of a piece.
    pub fn merge(&mut self, mut piece: Piece) -> Result<Done<Segment>, Error> {
        let mut spent = Vec::new();
        self.enter(&mut piece, &mut spent);
        let mut records = piece.records;
        let mut out = Segment::new(self.output.0, &self.output.1);
        for step in piece.steps {
            match step {
                Step::Join => {
                    let (i, x) = records.pop_front().expect("a record for each join");
                    self.activate(i, x);
                }
                Step::Leave { input, seq } => self.retire(input, seq, &mut spent),
                Step::Block { from, end, base } => {
                    let whole = self.block_line(from, end, base)?;
                    let past = (end + 1).max(from.1 + 1);
                    let columns: &[u8] = if whole { b"" } else { &self.blocks.text };
                    let end_of_line: &[u8] = if whole { b"" } else { b"\n" };
                    out.record(from.0, from.1, past, &[&self.line, columns, end_of_line])?;
                }
                Step::Variant { at, base } => {
                    let len = self.variant_line(at, base)?;
                    out.record(at.0, at.1, at.1 + len, &[&self.line])?;
                }
            }
        }
        out.close()?;
        Ok(Done { made: out, spent })
    }

    /// Pass the merged records of a piece to `take`, in order: those that have an
    /// ALT to genotype, or `all`.
    pub fn sites(
        &mut self,
        mut piece: Piece,
        all: bool,
        mut take: impl FnMut(&Rec) -> Result<(), Error>,
    ) -> Result<Vec<Vec<u8>>, Error> {
        let mut spent = Vec::new();
        self.enter(&mut piece, &mut spent);
        let mut records = piece.records;
        for step in piece.steps {
            match step {
                Step::Join => {
                    let (i, x) = records.pop_front().expect("a record for each join");
                    self.activate(i, x);
                }
                Step::Leave { input, seq } => self.retire(input, seq, &mut spent),
                Step::Block { from, end, .. } if end < from.1 => {
                    return Err(
                        "-L cuts through records on one contig and goes on to the next. GATK \
                         stops here too. Genotype one contig at a time."
                            .into(),
                    );
                }
                Step::Block { from, end, base } if all => {
                    if !self.block_line(from, end, base)? {
                        self.line.extend_from_slice(&self.blocks.text);
                    }
                    let line = std::mem::take(&mut self.line);
                    let rec = Rec::merged_block(from, end, line);
                    take(&rec)?;
                    self.line = rec.into_line();
                }
                Step::Block { .. } => {}
                // Records from upstream only bring `*`.
                Step::Variant { at, .. } if !all && at != self.newest => {}
                Step::Variant { at, base } => {
                    self.variant_line(at, base)?;
                    let line = std::mem::take(&mut self.line);
                    let rec = Rec::merged(at, line);
                    take(&rec)?;
                    self.line = rec.into_line();
                }
            }
        }
        Ok(spent)
    }

    /// The merged record at a place where a variant starts, from the last record
    /// that each input started. `leaves` tells whether one that ends at a place
    /// has left the merge after it.
    pub fn site(
        &mut self,
        at: Place,
        records: Vec<Option<Slot>>,
        names: &Mutex<Names>,
        leaves: impl Fn(Place) -> bool,
    ) -> Result<Rec, Error> {
        for (a, x) in self.active.iter_mut().zip(records) {
            let Some(x) = x else {
                a.first = None;
                continue;
            };
            let record = match a.first.take() {
                Some(same) if same.seq() == x.seq => same,
                _ => {
                    let mut new = x.batch.record(x.at as usize, names, &mut self.format)?;
                    if new.format() >= self.names.list.len() {
                        self.names = Arc::new(names.lock().unwrap().clone());
                    }
                    new.set_seq(x.seq);
                    new
                }
            };
            let end = (record.tid(), record.end());
            if end >= at {
                a.first = Some(record);
            } else if !leaves(end) {
                return Err(Unusual.into());
            }
        }
        self.variant_line(at, at)?;
        Ok(Rec::merged(at, std::mem::take(&mut self.line)))
    }

    fn activate(&mut self, input: usize, rec: Record) {
        let format = rec.format();
        if format >= self.by_format.len() {
            self.by_format.resize(format + 1, 0);
        }
        self.by_format[format] += 1;
        if self.by_format[format] == 1 {
            self.block_keys = None;
        }
        self.blocks.set_stale(&self.places[input]);
        if !rec.is_block() {
            self.newest = self.newest.max((rec.tid(), rec.pos()));
        }
        self.active[input].push(rec);
    }

    /// Take a record that has ended out of the merge.
    fn retire(&mut self, input: usize, seq: u64, spent: &mut Vec<Vec<u8>>) {
        let Some(x) = self.active[input].take(seq) else {
            return;
        };
        self.blocks.set_stale(&self.places[input]);
        self.by_format[x.format()] -= 1;
        if self.by_format[x.format()] == 0 {
            self.block_keys = None;
        }
        if let Record::Full(x, _) = x {
            spent.extend(Arc::try_unwrap(x).ok().map(Rec::into_line));
        }
    }

    /// Merged reference block from `(tid, s)` to `e`: its first columns, up to
    /// FORMAT, go to `self.line` and the samples' to `self.blocks`. Returns
    /// whether `self.line` has the whole line instead.
    fn block_line(&mut self, (tid, s): Place, e: i64, base: Place) -> Result<bool, Error> {
        let base = self.refc.base(&mut self.reference, base.0, base.1)?;
        let ks = match self.block_keys {
            Some(ks) => ks,
            None => {
                let present = self.by_format.iter().enumerate();
                let present = present.filter(|(_, n)| **n > 0).map(|(f, _)| f);
                self.formats.key_set(&self.names.list, present)
            }
        };
        self.block_keys = Some(ks);
        let set = &self.formats.sets[ks];
        let line = &mut self.line;
        start_line(line, &self.contigs[tid].name, s);
        line.extend_from_slice(b".\t");
        line.push(base);
        line.extend_from_slice(b"\t<NON_REF>\t.\t.\t");
        if e != s && !self.bp {
            line.extend_from_slice(b"END=");
            push_int(line, e + 1);
        } else {
            line.push(b'.');
        }
        line.push(b'\t');
        line.extend_from_slice(&set.text);
        if self.blocks.keys != Some(ks) {
            self.blocks.keys = Some(ks);
            self.blocks.stale.fill(!0);
            let past = self.columns.len() % 64;
            if past > 0 {
                *self.blocks.stale.last_mut().unwrap() = (1 << past) - 1;
            }
        }
        // The text of a sample without a record depends on the others', so
        // it is not kept.
        let mut absences = None;
        let (active, columns) = (&self.active, &mut self.columns);
        self.blocks.renew(|text, c| {
            let c = &mut columns[c];
            c.in_block = match &active[c.input].first {
                Some(a) => {
                    let index = set.index[a.format()].as_ref().unwrap();
                    push_block(text, a.sample(c.col).unwrap_or(b""), index, &set.keys)
                }
                None => {
                    let ploidy = absences.get_or_insert_with(|| {
                        highest_ploidy(active.iter().filter_map(|a| a.first.as_ref()), &self.names)
                    });
                    absent(text, *ploidy);
                    Given::default()
                }
            };
        });
        if absences.is_some() {
            self.blocks.keys = None;
        }
        let all = |x: Given| x.all(set.keys.len());
        if self.columns.iter().any(|c| all(c.in_block)) {
            return Ok(false);
        }
        let mut given = Given::default();
        self.columns.iter().for_each(|c| given |= c.in_block);
        if all(given) {
            return Ok(false);
        }
        line.extend_from_slice(&self.blocks.text);
        let mut hidden = Vec::new();
        for c in &self.columns {
            for a in self.active[c.input].iter().skip(1) {
                let index = set.index[a.format()].as_ref().unwrap();
                push_block(
                    &mut hidden,
                    a.sample(c.col).unwrap_or(b""),
                    index,
                    &set.keys,
                );
            }
        }
        drop_unused_format(line, &hidden);
        line.push(b'\n');
        Ok(true)
    }

    /// Merged record at `at`, written to `self.line`. Returns the length of its
    /// REF, which is the base at `base` when no record starts here.
    fn variant_line(&mut self, at: Place, base: Place) -> Result<i64, Error> {
        // What each input has here. Its samples are those of the first record, as in GATK,
        // where an input has more than one.
        let inputs = self.active.iter().enumerate();
        let chosen: Vec<Option<Chosen>> = inputs
            .map(|(i, a)| a.first.as_ref().map(|x| (i, 0, kind(x, at.1))))
            .collect();
        let more = self.active.iter().enumerate().flat_map(|(i, a)| {
            let more = a.iter().enumerate().skip(1);
            more.map(move |(k, x)| Some((i, k, kind(x, at.1))))
        });
        let more: Vec<Option<Chosen>> = more.collect();
        let all = || chosen.iter().chain(&more).copied();
        for (i, k, kind) in all().flatten() {
            if kind != Kind::Block {
                self.check(self.active[i].get(k).full())?;
            }
        }
        let ref_allele = self.longest_ref(all().flatten(), at, base)?;
        let ref_len = ref_allele.len() as i64;
        let block_depth = self.block_depth(all().flatten());
        let mut info = Info::new(&self.types, block_depth);
        let mut site = SiteAlleles::new(ref_allele);
        let variants: Vec<Option<Variant>> = all()
            .map(|x| {
                let (i, k, kind) = x.filter(|x| x.2 != Kind::Block)?;
                let rec = self.active[i].get(k).full();
                info.add(rec, kind);
                let alleles = site.remap(rec, kind);
                Some(Variant { rec, kind, alleles })
            })
            .collect();
        let merged = site.merge(&variants);
        let records = || all().flatten().map(|(i, k, _)| self.active[i].get(k));
        let formats = records().map(Record::format);
        let ks = self.formats.key_set(&self.names.list, formats);
        let set = &self.formats.sets[ks];
        let max_ploidy = match chosen.iter().any(Option::is_none) {
            true => highest_ploidy(records(), &self.names),
            false => 0,
        };

        let line = &mut self.line;
        start_line(line, &self.contigs[at.0].name, at.1);
        push_ids(line, &variants);
        line.push(b'\t');
        line.extend_from_slice(site.bytes(SiteAlleles::REF));
        for (i, &a) in merged[1..].iter().enumerate() {
            line.push(if i == 0 { b'\t' } else { b',' });
            line.extend_from_slice(site.bytes(a));
        }
        line.extend_from_slice(b"\t.\t.\t");
        info.push(line);
        line.push(b'\t');
        line.extend_from_slice(&set.text);

        // A block sample's alleles are REF and <NON_REF>, which stands for every ALT.
        let block_map: Vec<usize> = merged
            .iter()
            .map(|&a| usize::from(a != SiteAlleles::REF))
            .collect();
        // An ALT equal to REF would make the text depend on more than its key.
        let keep = !block_map[1..].contains(&0);
        let mut scratch = Scratch::default();
        let mut given = Given::default();
        for c in &mut self.columns {
            let Some((_, k, _)) = chosen[c.input] else {
                absent(line, max_ploidy);
                continue;
            };
            let a = self.active[c.input].get(k);
            let sample = || SampleText::new(a, c.col, set.index[a.format()].as_ref().unwrap());
            if let Some(Variant { alleles, .. }) = &variants[c.input] {
                given |= sample().push_remapped(
                    line,
                    &set.keys,
                    &mut self.plans,
                    &mut scratch,
                    alleles.len(),
                    |pl, ploidy, map| site.relevant_alleles(&merged, alleles, pl, ploidy, map),
                );
                continue;
            }
            let key = TextKey {
                seq: a.seq(),
                keys: ks,
                alleles: merged.len(),
            };
            if c.text_key != key {
                c.text_key = if keep { key } else { NO_TEXT };
                c.text.clear();
                c.given = sample().push_remapped(
                    &mut c.text,
                    &set.keys,
                    &mut self.plans,
                    &mut scratch,
                    2,
                    |_, _, map| map.extend_from_slice(&block_map),
                );
            }
            line.extend_from_slice(&c.text);
            given |= c.given;
        }
        if !given.all(set.keys.len()) {
            // GATK also counts the samples of records that others stand in front of.
            let mut hidden = Vec::new();
            let behind = more.iter().zip(&variants[chosen.len()..]);
            for (&(i, k, _), variant) in behind.filter_map(|(x, v)| Some((x.as_ref()?, v))) {
                let rec = self.active[i].get(k);
                let index = set.index[rec.format()].as_ref().unwrap();
                for c in self.columns.iter().filter(|c| c.input == i) {
                    SampleText::new(rec, c.col, index).push_remapped(
                        &mut hidden,
                        &set.keys,
                        &mut self.plans,
                        &mut scratch,
                        variant.as_ref().map_or(2, |x| x.alleles.len()),
                        |pl, ploidy, map| match variant {
                            Some(Variant { alleles, .. }) => {
                                site.relevant_alleles(&merged, alleles, pl, ploidy, map)
                            }
                            None => map.extend_from_slice(&block_map),
                        },
                    );
                }
            }
            drop_unused_format(line, &hidden);
        }
        line.push(b'\n');
        Ok(ref_len)
    }

    /// Stop at a record that GATK does not merge.
    fn check(&self, rec: &Rec) -> Result<(), Error> {
        let place = || format!("{}:{}", self.contigs[rec.tid].name, rec.pos + 1);
        rec.check_non_ref(place)?;
        if rec.is_mnp() {
            return Err(format!(
                "the record at {} is a multi-nucleotide variant, which cannot be merged; GATK \
                 stops here too. HaplotypeCaller writes such records only with --max-mnp-distance",
                place()
            )
            .into());
        }
        Ok(())
    }

    /// The longest REF of the records that start at `at`, or the base there.
    /// When no record at all starts there, GATK takes the base at `base`.
    fn longest_ref(
        &mut self,
        chosen: impl Iterator<Item = Chosen>,
        at: Place,
        base: Place,
    ) -> Result<Vec<u8>, Error> {
        let starting = chosen.filter(|x| x.2 == Kind::Start);
        let longest = starting
            .map(|(i, k, _)| self.active[i].get(k))
            .filter(|x| x.tid() == at.0)
            .map(|x| x.full().ref_allele())
            .max_by_key(|r| r.len());
        if let Some(r) = longest {
            return Ok(r.to_vec());
        }
        let starts = |x: &Record| (x.tid(), x.pos()) == at;
        let own = self.active.iter().any(|a| a.iter().any(starts));
        let (tid, p) = if own { at } else { base };
        Ok(vec![self.refc.base(&mut self.reference, tid, p)?])
    }

    /// The depth the reference blocks add to INFO DP.
    fn block_depth(&self, chosen: impl Iterator<Item = Chosen>) -> i64 {
        let blocks = chosen.filter(|x| x.2 == Kind::Block);
        blocks
            .map(|(i, k, _)| {
                let rec = self.active[i].get(k);
                rec.depth(&self.names.list[rec.format()])
            })
            .sum()
    }
}

/// The highest ploidy among the samples of the records merged at a position.
fn highest_ploidy<'a>(records: impl Iterator<Item = &'a Record>, names: &Names) -> usize {
    records
        .flat_map(|r| {
            let format = &names.list[r.format()];
            let gt = format.split(|&b| b == b':').position(|k| k == b"GT");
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

/// A record of an input, by its place among the active ones, and what it is at a position.
type Chosen = (usize, usize, Kind);

fn kind(rec: &Record, p: i64) -> Kind {
    match rec.is_block() {
        true => Kind::Block,
        false if rec.pos() == p => Kind::Start,
        false => Kind::Span,
    }
}

/// The distinct IDs of the records that start here, in GATK's order of the
/// records: from the most recently handed out to the oldest.
fn push_ids(line: &mut Vec<u8>, variants: &[Option<Variant>]) {
    let starting = variants.iter().flatten().filter(|v| v.kind == Kind::Start);
    let mut ids: Vec<&Rec> = starting.map(|v| v.rec).filter(|r| r.id() != b".").collect();
    if ids.is_empty() {
        line.push(b'.');
        return;
    }
    ids.sort_by_key(|r| std::cmp::Reverse(r.seq));
    for (i, r) in ids.iter().enumerate() {
        if ids[..i].iter().any(|x| x.id() == r.id()) {
            continue;
        }
        if i > 0 {
            line.push(b',');
        }
        line.extend_from_slice(r.id());
    }
}

/// Start a line with its contig and 0-based position.
fn start_line(line: &mut Vec<u8>, contig: &str, pos: i64) {
    line.clear();
    line.extend_from_slice(contig.as_bytes());
    line.push(b'\t');
    push_int(line, pos + 1);
    line.push(b'\t');
}
