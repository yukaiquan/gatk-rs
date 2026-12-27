//! Writes the merged lines.
use super::Place;
use super::format::Formats;
use super::info::{Info, sample_depth};
use super::pieces::{Merged, Piece};
use super::sample::{Given, SampleText, Scratch, push_no_call};
use super::site::{Kind, SiteAlleles, Variant};
use super::walk::Step;
use crate::calling::genotype::PlPlans;
use crate::calling::gvcf::{Rec, RefCache, drop_empty_format, gt_ploidy, push_int};
use crate::calling::info::InfoTypes;
use crate::calling::io::{Contig, Error, Reference};
use crate::calling::vcfout::Segment;
use std::sync::Arc;

/// Merges pieces. The buffers and tables it keeps never change the output.
pub(super) struct Merger {
    reference: Reference,
    refc: RefCache,
    contigs: Vec<Contig>,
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
    types: Arc<InfoTypes>,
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

#[derive(Clone)]
pub(super) struct Column {
    input: usize,
    col: usize,
    pub name: String,
    /// The last text written for this sample's reference block, and what it was written for.
    text: Vec<u8>,
    text_key: TextKey,
    /// The keys that `text` has a value for.
    given: Given,
}

impl Column {
    pub fn new(input: usize, col: usize, name: String) -> Self {
        Self {
            input,
            col,
            name,
            text: Vec::new(),
            text_key: NO_TEXT,
            given: Given::default(),
        }
    }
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

impl Merger {
    /// `samples` has the number of samples in each input.
    pub fn new(
        reference: Reference,
        contigs: &[Contig],
        level: Option<u32>,
        samples: &[usize],
        columns: &[Column],
        types: Arc<InfoTypes>,
    ) -> Self {
        Self {
            reference,
            refc: RefCache::default(),
            contigs: contigs.to_vec(),
            level,
            active: samples.iter().map(|_| Vec::new()).collect(),
            first_seq: vec![NO_TEXT.seq; samples.len()],
            by_format: Vec::new(),
            block_keys: None,
            samples: samples.to_vec(),
            columns: columns.to_vec(),
            formats: Formats::default(),
            types,
            plans: PlPlans::default(),
            line: Vec::new(),
        }
    }

    /// Write the merged records of a piece.
    pub fn merge(&mut self, piece: Piece) -> Result<Merged, Error> {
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
        start_line(line, &self.contigs[tid].name, s);
        line.extend_from_slice(b".\t");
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
        let mut given = Given::default();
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
                c.given = s.push_values(&mut c.text, set.keys.len(), |out, _, v| {
                    out.extend_from_slice(v);
                    true
                });
            }
            line.extend_from_slice(&c.text);
            given |= c.given;
        }
        if !given.all(set.keys.len()) {
            drop_empty_format(line);
        }
        line.push(b'\n');
        Ok(())
    }

    /// Merged record at `at`, written to `self.line`. Returns the length of its
    /// REF, which is the base at `base` when no record starts here.
    fn variant_line(&mut self, at: Place, base: Place) -> Result<i64, Error> {
        let chosen: Vec<Option<(usize, Kind)>> =
            self.active.iter().map(|a| choose(a, at.1)).collect();
        for (c, a) in chosen.iter().zip(&self.active) {
            if let Some((k, Kind::Start | Kind::Span)) = *c {
                self.check(&a[k].rec)?;
            }
        }
        let ref_allele = self.longest_ref(&chosen, at, base)?;
        let ref_len = ref_allele.len() as i64;
        let block_depth = self.block_depth(&chosen);
        let mut info = Info::new(&self.types, block_depth);
        let mut site = SiteAlleles::new(ref_allele);
        let mut variants: Vec<Option<Variant>> = Vec::with_capacity(chosen.len());
        for ((c, a), &samples) in chosen.iter().zip(&self.active).zip(&self.samples) {
            variants.push(match *c {
                Some((k, kind @ (Kind::Start | Kind::Span))) => {
                    let rec = &a[k].rec;
                    info.add(rec, kind, samples);
                    let alleles = site.remap(rec, kind);
                    Some(Variant { rec, kind, alleles })
                }
                _ => None,
            });
        }
        let merged = site.merge(&variants);
        let records = || {
            let of_input = chosen.iter().zip(&self.active);
            of_input.filter_map(|(c, a)| Some(&a[(*c)?.0]))
        };
        let ks = self.formats.key_set(records().map(|a| a.format));
        let set = &self.formats.sets[ks];
        let max_ploidy = match chosen.iter().any(Option::is_none) {
            true => highest_ploidy(records().map(|a| &a.rec)),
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
            let Some((k, _)) = chosen[c.input] else {
                absent(line, max_ploidy);
                continue;
            };
            let a = &self.active[c.input][k];
            let sample = || SampleText::new(&a.rec, c.col, set.index[a.format].as_ref().unwrap());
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
                seq: a.rec.seq,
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
            drop_empty_format(line);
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
        chosen: &[Option<(usize, Kind)>],
        at: Place,
        base: Place,
    ) -> Result<Vec<u8>, Error> {
        let longest = chosen
            .iter()
            .zip(&self.active)
            .filter_map(|(c, a)| match c {
                Some((k, Kind::Start)) if a[*k].rec.tid == at.0 => Some(a[*k].rec.ref_allele()),
                _ => None,
            })
            .max_by_key(|r| r.len());
        if let Some(r) = longest {
            return Ok(r.to_vec());
        }
        let starts = |x: &Active| (x.rec.tid, x.rec.pos) == at;
        let own = self.active.iter().flatten().any(starts);
        let (tid, p) = if own { at } else { base };
        Ok(vec![self.refc.base(&mut self.reference, tid, p)?])
    }

    /// The depth the reference blocks add to INFO DP.
    fn block_depth(&mut self, chosen: &[Option<(usize, Kind)>]) -> i64 {
        let mut dp = 0;
        for ((c, a), &samples) in chosen.iter().zip(&mut self.active).zip(&self.samples) {
            if let Some((_, Kind::Block)) = c {
                let a = &mut a[0];
                let rec = &a.rec;
                dp += *a.dp.get_or_insert_with(|| sample_depth(rec, samples));
            }
        }
        dp
    }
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

/// The record that stands for an input at `p`: a variant starting there, else a
/// spanning variant, else a block.
fn choose(active: &[Active], p: i64) -> Option<(usize, Kind)> {
    let mut span = None;
    for (k, r) in active.iter().enumerate() {
        if !r.rec.is_block() {
            if r.rec.pos == p {
                return Some((k, Kind::Start));
            }
            span = span.or(Some((k, Kind::Span)));
        }
    }
    span.or((!active.is_empty()).then_some((0, Kind::Block)))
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
