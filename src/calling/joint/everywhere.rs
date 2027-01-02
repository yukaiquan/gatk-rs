//! GenotypeGVCFs `--include-non-variant-sites`: a line for every position that
//! the input covers.
//!
//! - Where one record starts, only it counts. Elsewhere every record that reaches
//!   the position does: what is left of a deletion is `*`, and REF is the base
//!   of the reference.
//! - A record with an ALT and reads is genotyped as always, but written whatever
//!   its QUAL is. `LowQual` marks one below `-stand-call-conf`.
//! - Where no sample is called with an ALT, a sample has DP and RGQ, which is its
//!   GQ as a reference call, and is a no-call if that is 0.
use super::samples::{Places, other_keys};
use super::write::{
    Call, Info, Line, Outcome, arrange_samples, filter, push_alleles, push_info, shared_tail,
};
use super::{
    Genotyped, GvcfInputs, JointConfig, Output, Site, Worker, Written, in_batches, site_depth,
    too_many_alleles,
};
use crate::calling::combine::info::Info as MergedInfo;
use crate::calling::combine::site::Kind;
use crate::calling::genotype::genotype_count;
use crate::calling::gvcf::{
    GvcfReader, NON_REF, Rec, RefCache, gt_ploidy, parse_gq, parse_int, push_int,
};
use crate::calling::io::{Error, Interval, Reference};
use crate::calling::{jmath, vcfout::format_qual};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Positions that only reference blocks cover, all with the same columns.
pub(super) struct Blocks {
    tid: usize,
    /// The first and the last position.
    from: i64,
    to: i64,
    /// REF of the first position, if not the base of the reference.
    first: Option<u8>,
    /// The line after REF.
    columns: Vec<u8>,
}

impl Output {
    pub(super) fn blocks(&mut self, x: Blocks) -> Result<(), Error> {
        let mut first = x.first;
        for pos in x.from..=x.to {
            let base = match first.take() {
                Some(base) => base,
                None => self.bases.base(&mut self.reference, x.tid, pos)?,
            };
            let line = &mut self.line;
            line.clear();
            line.extend_from_slice(self.reference.contigs[x.tid].name.as_bytes());
            line.push(b'\t');
            push_int(line, pos + 1);
            line.extend_from_slice(b"\t.\t");
            line.push(base);
            line.extend_from_slice(&x.columns);
            self.vcf.record(x.tid, pos, pos + 1, line)?;
        }
        Ok(())
    }
}

/// What to write a part of the output from.
enum Task {
    /// The position where a record starts.
    Start(Arc<Rec>),
    /// Positions that these records reach. `bases` are those of the reference, if
    /// not all records are reference blocks.
    Reach {
        records: Vec<Arc<Rec>>,
        from: i64,
        to: i64,
        /// REF, where the only record starts at `from`.
        first: Option<u8>,
        bases: Vec<u8>,
    },
}

/// Goes through the positions that records cover, in order.
struct Loci {
    intervals: Option<Vec<Interval>>,
    /// Records that reach on.
    held: Vec<Arc<Rec>>,
    /// Their contig and the first position not dealt with.
    next: (usize, i64),
    reference: Reference,
    bases: RefCache,
}

impl Loci {
    fn new(reference: &Reference, intervals: Option<Vec<Interval>>) -> Result<Self, Error> {
        Ok(Self {
            intervals,
            held: Vec::new(),
            next: (0, 0),
            reference: reference.reopen()?,
            bases: RefCache::default(),
        })
    }

    /// The parts of `from..=to` inside the intervals.
    fn inside(&self, tid: usize, from: i64, to: i64) -> Vec<(i64, i64)> {
        let Some(v) = &self.intervals else {
            return vec![(from, to)];
        };
        let v = &v[v.partition_point(|x| (x.0, x.2) <= (tid, from))..];
        let own = v.iter().take_while(|x| x.0 == tid && x.1 <= to);
        own.map(|x| (from.max(x.1), to.min(x.2 - 1))).collect()
    }

    /// Deal with the positions before `at` that the records held reach, or with all
    /// that are left.
    fn pass(&mut self, at: Option<(usize, i64)>, tasks: &mut Vec<Task>) -> Result<(), Error> {
        let (tid, mut from) = self.next;
        let last = at.filter(|x| x.0 == tid).map_or(i64::MAX, |x| x.1 - 1);
        while from <= last {
            self.held.retain(|r| r.end >= from);
            let Some(end) = self.held.iter().map(|r| r.end).min() else {
                break;
            };
            let to = end.min(last);
            for (a, b) in self.inside(tid, from, to) {
                self.reach(tid, a, b, tasks)?;
            }
            from = to + 1;
        }
        self.next = (tid, from);
        if at.is_none_or(|x| x.0 != tid) {
            self.held.clear();
        }
        Ok(())
    }

    fn reach(
        &mut self,
        tid: usize,
        from: i64,
        to: i64,
        tasks: &mut Vec<Task>,
    ) -> Result<(), Error> {
        // A block goes on.
        if let (Some(Task::Reach { records, to: t, .. }), [own]) = (tasks.last_mut(), &*self.held)
            && *t + 1 == from
            && own.is_block()
            && records.len() == 1
            && Arc::ptr_eq(&records[0], own)
        {
            *t = to;
            return Ok(());
        }
        let mut bases = Vec::new();
        if !self.held.iter().all(|r| r.is_block()) {
            for p in from..=to {
                bases.push(self.bases.base(&mut self.reference, tid, p)?);
            }
        }
        tasks.push(Task::Reach {
            records: self.held.clone(),
            from,
            to,
            first: None,
            bases,
        });
        Ok(())
    }

    /// The next record of a file.
    fn add(&mut self, rec: Arc<Rec>, tasks: &mut Vec<Task>) -> Result<(), Error> {
        let at = (rec.tid, rec.pos);
        self.pass(Some(at), tasks)?;
        let wanted = !self.inside(at.0, at.1, at.1).is_empty();
        let twice = |r: &Arc<Rec>| (r.tid, r.pos) == at;
        if wanted && self.held.iter().any(twice) {
            return Err(format!(
                "more than one record starts at {}:{}. GATK stops there too with all sites asked \
                 for. Merge the GVCFs with CombineGVCFs",
                self.reference.contigs[at.0].name,
                at.1 + 1
            )
            .into());
        }
        if wanted {
            tasks.push(match only_a_block(&rec) {
                true => Task::Reach {
                    records: vec![rec.clone()],
                    from: at.1,
                    to: at.1,
                    first: rec.ref_allele().first().copied(),
                    bases: Vec::new(),
                },
                false => Task::Start(rec.clone()),
            });
        }
        self.next = (at.0, at.1 + 1);
        self.held.push(rec);
        Ok(())
    }
}

/// Whether nothing but the samples of a record goes into the output.
fn only_a_block(rec: &Rec) -> bool {
    rec.is_block()
        && rec.ref_allele().len() == 1
        && rec.id() == b"."
        && rec.info_entries().all(|(k, _)| k == b"END")
}

/// Write all sites of one GVCF.
pub(super) fn run_one(
    cfg: &JointConfig,
    mut reader: GvcfReader,
    intervals: Option<Vec<Interval>>,
    mut workers: Vec<Worker>,
    reference: &Reference,
    mut out: Output,
) -> Result<(), Error> {
    let intervals = intervals
        .as_deref()
        .map(crate::calling::gvcf::merge_intervals);
    let mut loci = Loci::new(reference, intervals)?;
    let batch = super::BATCH_PER_THREAD * workers.len();
    let mut done = false;
    let read = |tasks: &mut Vec<Task>| {
        while tasks.len() < batch && !done {
            let Some(rec) = reader.next_rec()? else {
                done = true;
                return loci.pass(None, tasks);
            };
            let place = || format!("{}:{}", reference.contigs[rec.tid].name, rec.pos + 1);
            rec.check_non_ref(place)?;
            loci.add(Arc::new(rec), tasks)?;
        }
        Ok(())
    };
    let work = |w: &mut Worker, task: &Task| w.task(task, cfg);
    in_batches(&mut workers, read, work, |made| {
        made.into_iter().try_for_each(|x| out.site(x))
    })?;
    out.finish()
}

/// What comes of a line of the merged GVCF.
struct Merged {
    at: (usize, i64),
    /// The first position after it that it says nothing of.
    past: i64,
    /// The record itself, if it reaches beyond its first position.
    long: Option<Arc<Rec>>,
    made: Vec<Genotyped>,
}

/// Write all sites of several GVCFs.
pub(super) fn run_merged(
    cfg: &JointConfig,
    inputs: GvcfInputs,
    workers: Vec<Worker>,
    mut out: Output,
) -> Result<(), Error> {
    let intervals = inputs.intervals.clone();
    let loci = Loci::new(&inputs.reference, intervals)?;
    let mut own = workers[0].clone();
    let inside = |rec: &Rec, to: i64| loci.inside(rec.tid, rec.pos, to);
    let work = |w: &mut Worker, rec: &Rec| {
        let mut made = Vec::new();
        if rec.is_block() {
            for (from, to) in inside(rec, rec.end) {
                made.push(w.blocks(&[rec], from, to, None));
            }
        } else if !inside(rec, rec.pos).is_empty() {
            made.extend(w.place(rec, Kind::Start, cfg));
        }
        Ok(Some(Merged {
            at: (rec.tid, rec.pos),
            past: if rec.is_block() { rec.end } else { rec.pos } + 1,
            long: (rec.end > rec.pos).then(|| Arc::new(rec.clone())),
            made,
        }))
    };
    // Every position that a record of an input covers has a line, but a deletion
    // can reach over some that none does.
    let mut gaps = Loci::new(&inputs.reference, inputs.intervals.clone())?;
    let mut finish = |tasks: Vec<Task>, out: &mut Output| {
        let mut made = tasks.iter().flat_map(|task| own.task(task, cfg));
        made.try_for_each(|x| out.site(x))
    };
    inputs.lines(workers, work, |x: Merged| {
        let mut tasks = Vec::new();
        gaps.pass(Some(x.at), &mut tasks)?;
        let under = |r: &Arc<Rec>| r.tid == x.at.0 && r.end > x.at.1;
        let block = x.long.as_ref().filter(|r| r.is_block());
        if let Some(rec) = block
            && gaps.held.iter().any(under)
        {
            // Past its first position a block shares its places with the deletions that
            // started before it.
            gaps.held.retain(under);
            gaps.add(Arc::clone(rec), &mut tasks)?;
            return finish(tasks, &mut out);
        }
        finish(tasks, &mut out)?;
        x.made.into_iter().try_for_each(|x| out.site(x))?;
        gaps.next = (x.at.0, x.past);
        gaps.held.extend(x.long.filter(|r| !r.is_block()));
        Ok(())
    })?;
    let mut tasks = Vec::new();
    gaps.pass(None, &mut tasks)?;
    finish(tasks, &mut out)?;
    out.finish()
}

impl Worker {
    fn task(&mut self, task: &Task, cfg: &JointConfig) -> Vec<Genotyped> {
        match task {
            Task::Start(rec) => self.place(rec, Kind::Start, cfg).into_iter().collect(),
            Task::Reach {
                records,
                from,
                to,
                first,
                bases,
            } => {
                let records: Vec<&Rec> = records.iter().map(Arc::as_ref).collect();
                if bases.is_empty() {
                    return vec![self.blocks(&records, *from, *to, *first)];
                }
                let places = (*from..).zip(bases);
                places
                    .filter_map(|(pos, &base)| {
                        let rec = self.spanning(&records, pos, base);
                        self.place(&rec, Kind::Span, cfg)
                    })
                    .collect()
            }
        }
    }

    /// The position where a record starts, or one that [`Self::spanning`] made a
    /// record for.
    fn place(&mut self, rec: &Rec, kind: Kind, cfg: &JointConfig) -> Option<Genotyped> {
        let changed = self.with_star(rec);
        let rec = changed.as_ref().unwrap_or(rec);
        if rec.alts().all(|a| a == NON_REF) || site_depth(rec) <= 0 {
            return Some(Genotyped::Site {
                tid: rec.tid,
                pos: rec.pos,
                free: Some(Written {
                    deletions: Vec::new(),
                    line: Some(self.as_it_is(rec, kind)),
                    error: None,
                }),
                covered: None,
            });
        }
        if too_many_alleles(rec) {
            return self.genotype(rec, cfg);
        }
        let site = Site::evaluate(rec, cfg, self)?;
        self.versions(&site, rec, cfg)
    }

    /// Positions that these reference blocks cover.
    fn blocks(&self, records: &[&Rec], from: i64, to: i64, first: Option<u8>) -> Genotyped {
        let depth: i64 = records.iter().map(|r| site_depth(r)).sum();
        let mut columns = b"\t.\t.\t.\t".to_vec();
        if depth > 0 {
            columns.extend_from_slice(b"DP=");
            push_int(&mut columns, depth);
        } else {
            columns.push(b'.');
        }
        columns.push(b'\t');
        let own = columns.len();
        let simple = |r: &&Rec| {
            let known: &[&[u8]] = &[b"GT", b"DP", b"GQ", b"MIN_DP", b"PL", b"SB"];
            r.format().split(|&b| b == b':').all(|k| known.contains(&k))
        };
        if let [rec] = records
            && self.order.is_none()
            && simple(rec)
        {
            columns.extend_from_slice(b"GT:DP:RGQ");
            let places = Places::new(rec.format());
            let mut any = false;
            for text in rec.sample_texts() {
                let values = places.values(text);
                any |= push_reference_call(&mut columns, &values);
            }
            if !any {
                columns.drain(own + 2..own + 9);
            }
        } else {
            let mut quiet = Vec::new();
            let mut names = Names::default();
            for rec in records {
                quiet.extend(as_given(rec, &[0], &mut names));
            }
            push_quiet(&mut columns, &quiet, &names, 1);
            // The columns before FORMAT, as a whole line has them.
            let mut line = b"\t\t\t".to_vec();
            line.append(&mut columns);
            let count: usize = records.iter().map(|r| r.sample_count()).sum();
            arrange_samples(&mut line, count, self);
            columns = line.split_off(3);
        }
        columns.push(b'\n');
        Genotyped::Blocks(Blocks {
            tid: records[0].tid,
            from,
            to,
            first,
            columns,
        })
    }

    /// A record that is not genotyped: it has no ALT or no reads.
    fn as_it_is(&self, rec: &Rec, kind: Kind) -> Line {
        let full = super::alleles(rec);
        let all: Vec<usize> = (0..full.len()).filter(|&i| full[i] != NON_REF).collect();
        let alleles: Vec<&[u8]> = all.iter().map(|&i| full[i]).collect();
        let mut line = Vec::new();
        line.extend_from_slice(self.contigs[rec.tid].as_bytes());
        line.push(b'\t');
        push_int(&mut line, rec.pos + 1);
        line.push(b'\t');
        line.extend_from_slice(rec.id());
        line.push(b'\t');
        push_alleles(&mut line, &alleles, 0);
        line.extend_from_slice(b"\t.\t.\t");
        let mut info = MergedInfo::new(&self.types, 0);
        info.add(rec, kind);
        info.push(&mut line);
        line.push(b'\t');
        let mut names = Names::default();
        let quiet = as_given(rec, &all, &mut names);
        push_quiet(&mut line, &quiet, &names, all.len());
        arrange_samples(&mut line, rec.sample_count(), self);
        line.push(b'\n');
        Line {
            text: line,
            jittered_qd: None,
            ref_len: full[0].len() as i64,
        }
    }

    /// What records from upstream say of a position, as one record with the samples of
    /// all of them (GATK `ReferenceConfidenceVariantContextMerger`).
    fn spanning(&mut self, records: &[&Rec], pos: i64, base: u8) -> Rec {
        /// A record's alleles that are `*` here, and its `<NON_REF>`.
        fn places(rec: &Rec) -> (Vec<usize>, usize) {
            let len = rec.ref_allele().len();
            let gone = |a: &[u8]| a != NON_REF && (a[0] == b'<' || a.len() < len);
            let alts = || rec.alts().enumerate();
            let star = alts().filter(|x| gone(x.1)).map(|x| x.0 + 1).collect();
            let other = alts().find(|x| x.1 == NON_REF).map_or(0, |x| x.0 + 1);
            (star, other)
        }
        let star = records.iter().any(|r| !places(r).0.is_empty());
        let mut keys: Vec<&[u8]> = vec![b"GT"];
        for rec in records {
            for k in rec.format().split(|&b| b == b':') {
                if !keys.contains(&k) {
                    keys.push(k);
                }
            }
        }
        let tid = records[0].tid;
        let mut line = self.contigs[tid].as_bytes().to_vec();
        line.push(b'\t');
        push_int(&mut line, pos + 1);
        line.extend_from_slice(b"\t.\t");
        line.push(base);
        line.extend_from_slice(if star { b"\t*," } else { b"\t" });
        line.extend_from_slice(NON_REF);
        line.extend_from_slice(b"\t.\t.\t");
        let depth: i64 = records.iter().map(|r| site_depth(r)).sum();
        line.extend_from_slice(b"DP=");
        push_int(&mut line, depth);
        line.push(b'\t');
        line.extend_from_slice(&keys.join(&b':'));
        let list = |text: &[u8]| -> Option<Vec<i64>> {
            text.split(|&b| b == b',').map(parse_int).collect()
        };
        for rec in records {
            let (stars, other) = places(rec);
            let star_alts: Vec<usize> = rec
                .alts()
                .enumerate()
                .filter(|x| x.1 == b"*")
                .map(|x| x.0 + 1)
                .collect();
            let n = 1 + rec.alts().count();
            let own: Vec<&[u8]> = rec.format().split(|&b| b == b':').collect();
            for text in rec.sample_texts() {
                let values: Vec<&[u8]> = text.split(|&b| b == b':').collect();
                let value = |k: &[u8]| {
                    let v = values.get(own.iter().position(|x| *x == k)?);
                    v.copied().filter(|v| *v != b"." || k == b"GT")
                };
                let pl = value(b"PL").and_then(list);
                let ploidy = value(b"GT").map(gt_ploidy).or_else(|| {
                    let count = pl.as_ref()?.len();
                    (1..=20).find(|&p| genotype_count(p, n) == count)
                });
                let ploidy = ploidy.unwrap_or(2);
                let mut map = vec![0];
                if star {
                    let hom = |&&a: &&usize| {
                        let pl = pl
                            .as_ref()
                            .and_then(|v| v.get(genotype_count(ploidy, a + 1) - 1));
                        pl.copied().unwrap_or(i64::MAX)
                    };
                    map.push(stars.iter().min_by_key(hom).copied().unwrap_or(other));
                }
                map.push(other);
                for (i, &k) in keys.iter().enumerate() {
                    line.push(if i == 0 { b'\t' } else { b':' });
                    let start = line.len();
                    let some = match k {
                        b"GT" => {
                            push_old_call(&mut line, value(k), &star_alts, ploidy);
                            true
                        }
                        b"PL" => pl.as_ref().is_some_and(|pl| {
                            let plan = self.plans.get(&map, ploidy);
                            let over: Option<Vec<i64>> =
                                plan.iter().map(|&i| pl.get(i as usize).copied()).collect();
                            over.map(|v| push_list(&mut line, &v)).is_some()
                        }),
                        b"AD" => value(k).and_then(list).is_some_and(|ad| {
                            let of = |&a: &usize| ad.get(a).copied().unwrap_or(0);
                            push_list(&mut line, &map.iter().map(of).collect::<Vec<_>>());
                            true
                        }),
                        _ => value(k).map(|v| line.extend_from_slice(v)).is_some(),
                    };
                    if !some {
                        line.truncate(start);
                        line.push(b'.');
                    }
                }
            }
        }
        Rec::merged((tid, pos), line)
    }
}

/// The call of a sample whose record starts upstream: REF, except for `*`.
fn push_old_call(line: &mut Vec<u8>, gt: Option<&[u8]>, star: &[usize], ploidy: usize) {
    let Some(gt) = gt else {
        line.push(b'.');
        (1..ploidy).for_each(|_| line.extend_from_slice(b"/."));
        return;
    };
    let mut from = 0;
    for i in 0..=gt.len() {
        if i < gt.len() && !matches!(gt[i], b'/' | b'|') {
            continue;
        }
        let allele = parse_int(&gt[from..i]).and_then(|a| usize::try_from(a).ok());
        line.push(match allele {
            None => b'.',
            Some(a) if star.contains(&a) => b'1',
            Some(_) => b'0',
        });
        line.extend(gt.get(i));
        from = i + 1;
    }
}

fn push_list(line: &mut Vec<u8>, v: &[i64]) {
    for (i, &x) in v.iter().enumerate() {
        if i > 0 {
            line.push(b',');
        }
        push_int(line, x);
    }
}

/// Depth and confidence, if they make it a call (GATK `cleanupGenotypeAnnotations`).
fn push_reference_call(line: &mut Vec<u8>, values: &[Option<&[u8]>; 10]) -> bool {
    let &[gt, pl, _, dp, min_dp, .., gq] = values;
    let depth = min_dp.or(dp).and_then(parse_int).unwrap_or(0);
    let gq = gq.and_then(parse_gq).filter(|_| depth > 0);
    let ploidy = gt.map_or_else(|| ploidy_of(pl, 2), gt_ploidy);
    let phased = gt.is_some_and(|g| g.contains(&b'|'));
    push_call(line, ploidy, phased, gq.is_some_and(|gq| gq > 0));
    let Some(gq) = gq else { return false };
    line.push(b':');
    push_int(line, depth);
    line.push(b':');
    push_int(line, gq);
    true
}

/// The ploidy that a list of PLs over `n` alleles is for.
fn ploidy_of(pl: Option<&[u8]>, n: usize) -> usize {
    let count = pl.map(|v| v.split(|&b| b == b',').count());
    let fits = |&p: &usize| Some(genotype_count(p, n)) == count;
    (1..=20).find(fits).unwrap_or(2)
}

/// Append a sample column with all alleles REF, or with a no-call.
fn push_call(line: &mut Vec<u8>, ploidy: usize, phased: bool, called: bool) {
    for i in 0..ploidy {
        line.push(match (i, phased) {
            (0, _) => b'\t',
            (_, true) => b'|',
            (_, false) => b'/',
        });
        line.push(if called { b'0' } else { b'.' });
    }
}

/// A sample where none is called with an ALT, before its genotype is made.
#[derive(Default)]
struct Quiet<'a> {
    ploidy: usize,
    phased: bool,
    depth: i64,
    gq: Option<i64>,
    /// Depths over the alleles as written.
    ad: Option<Vec<i64>>,
    /// PGT, PID and PS.
    phase: [Option<&'a [u8]>; 3],
    /// Values of other keys, by their place in [`Names`].
    others: Vec<(usize, Vec<u8>)>,
}

/// The FORMAT keys that are not known here.
#[derive(Default)]
struct Names(Vec<Vec<u8>>);

impl Names {
    fn place(&mut self, key: &[u8]) -> usize {
        let found = self.0.iter().position(|k| k == key);
        found.unwrap_or_else(|| {
            self.0.push(key.to_vec());
            self.0.len() - 1
        })
    }
}

/// The samples of a record as they are, over its alleles `all`.
fn as_given<'a>(rec: &'a Rec, all: &[usize], names: &mut Names) -> Vec<Quiet<'a>> {
    let places = Places::new(rec.format());
    let others: Vec<(usize, usize)> = other_keys(rec.format())
        .map(|(i, k)| (i, names.place(k)))
        .collect();
    let n = 1 + rec.alts().count();
    rec.sample_texts()
        .map(|text| {
            let [gt, pl, ad, dp, min_dp, _, pgt, pid, ps, gq] = places.values(text);
            let alleles = ad.and_then(|v| {
                let v: Option<Vec<i64>> = v.split(|&b| b == b',').map(parse_int).collect();
                v
            });
            let mut called = gt.unwrap_or(b".").split(|b| matches!(b, b'/' | b'|'));
            let first = called.next().and_then(parse_int).unwrap_or(0);
            let alt = all[1..].contains(&(first as usize));
            let hom_var = alt && called.all(|a| parse_int(a) == Some(first));
            let pgt = pgt.map(|v| if hom_var { b"1|1" } else { v });
            let value = |i: usize| text.split(|&b| b == b':').nth(i).filter(|v| *v != b".");
            let ploidy = gt.map_or_else(|| ploidy_of(pl, n), gt_ploidy);
            // Nothing is left of a sample without reads and with GQ 0 that is not called
            // with an ALT, if its PLs are not all 0 (GATK `makeGenotypeCall`).
            let says = pl.is_some_and(|v| v.iter().any(|b| matches!(b, b'1'..=b'9')));
            let only = |x: u8| gt.is_none_or(|g| g.iter().all(|b| [x, b'/', b'|'].contains(b)));
            let all_ref = only(b'0') || only(b'.');
            let phased = gt.is_some_and(|g| g.contains(&b'|'));
            let nothing = gq.and_then(parse_gq) == Some(0) && dp.and_then(parse_int) == Some(0);
            if says && all_ref && nothing {
                return Quiet {
                    ploidy,
                    phased,
                    ..Quiet::default()
                };
            }
            Quiet {
                ploidy,
                phased,
                depth: min_dp.or(dp).and_then(parse_int).unwrap_or(0),
                gq: gq.and_then(parse_gq),
                ad: alleles.map(|v| {
                    let of = |&a: &usize| v.get(a).copied().unwrap_or(0);
                    all.iter().map(of).collect()
                }),
                phase: [pgt, pid, ps],
                others: others
                    .iter()
                    .filter_map(|&(i, k)| Some((k, value(i)?.to_vec())))
                    .collect(),
            }
        })
        .collect()
}

/// Append FORMAT and the sample columns, for `n` alleles.
fn push_quiet(line: &mut Vec<u8>, samples: &[Quiet], names: &Names, n: usize) {
    // The values of every key that a sample has one for, in order of the keys.
    let mut columns: BTreeMap<&[u8], Vec<Option<Vec<u8>>>> = BTreeMap::new();
    let mut set = |key, sample: usize, value: Vec<u8>| {
        let column = columns
            .entry(key)
            .or_insert_with(|| vec![None; samples.len()]);
        column[sample] = Some(value);
    };
    let number = |x: i64| {
        let mut v = Vec::new();
        push_int(&mut v, x);
        v
    };
    for (i, s) in samples.iter().enumerate() {
        // A sample with reads gets depths where there is an ALT.
        let all_ref = || {
            let mut v = vec![0; n];
            v[0] = s.depth;
            v
        };
        let ad = s.ad.clone();
        if let Some(ad) = ad.or_else(|| (n > 1 && s.depth > 0).then(all_ref)) {
            let mut v = Vec::new();
            push_list(&mut v, &ad);
            set(b"AD", i, v);
        }
        if let Some(gq) = s.gq.filter(|_| s.depth > 0) {
            set(b"DP", i, number(s.depth));
            set(b"RGQ", i, number(gq));
        }
        let phase: [&[u8]; 3] = [b"PGT", b"PID", b"PS"];
        for (key, v) in phase.into_iter().zip(s.phase) {
            if let Some(v) = v {
                set(key, i, v.to_vec());
            }
        }
        for (k, v) in &s.others {
            set(&names.0[*k], i, v.clone());
        }
    }
    line.extend_from_slice(b"GT");
    for key in columns.keys() {
        line.push(b':');
        line.extend_from_slice(key);
    }
    for (i, s) in samples.iter().enumerate() {
        let called = s.depth > 0 && s.gq.is_some_and(|gq| gq > 0);
        push_call(line, s.ploidy, s.phased, called);
        let mut end = line.len();
        for column in columns.values() {
            line.push(b':');
            match &column[i] {
                Some(v) => {
                    line.extend_from_slice(v);
                    end = line.len();
                }
                None => line.push(b'.'),
            }
        }
        line.truncate(end);
    }
}

impl Site<'_> {
    /// The line of a site where no sample is called with one of the `kept` alleles.
    pub(super) fn write_quiet(
        &self,
        rec: &Rec,
        kept: &[usize],
        calls: &[Call],
        info: Info,
        cfg: &JointConfig,
        w: &Worker,
    ) -> Line {
        let full = super::alleles(rec);
        let alleles: Vec<&[u8]> = kept.iter().map(|&a| full[self.alleles[a]]).collect();
        let n = alleles.len();
        // GATK trims only what has an ALT.
        let trim = if n > 1 { shared_tail(&alleles) } else { 0 };
        let qual = match n {
            1 => one_minus(self.af.log10_p_no_variant) * -10.0 + 0.0,
            _ => self.af.qual(),
        };
        let mut line = w.contigs[rec.tid].as_bytes().to_vec();
        line.push(b'\t');
        push_int(&mut line, rec.pos + 1);
        line.extend_from_slice(b"\t.\t");
        push_alleles(&mut line, &alleles, trim);
        line.push(b'\t');
        match qual.is_finite() {
            true => line.extend_from_slice(format_qual(qual).as_bytes()),
            false => line.extend_from_slice(b"Infinity"),
        }
        line.extend_from_slice(filter(qual, cfg));
        push_info(&mut line, &info);
        line.push(b'\t');
        let kept_of_all: Vec<usize> = kept.iter().map(|&a| self.site_alleles[a]).collect();
        let mut names = Names::default();
        let others: Vec<(usize, &[u8])> = other_keys(rec.format()).collect();
        let depths = self.depths.chunks_exact(self.all_alleles);
        let samples = self.samples.iter().zip(depths).zip(rec.sample_texts());
        let quiet: Vec<Quiet> = samples
            .map(|((s, depths), text)| {
                let number = |v: Option<&[u8]>| v.and_then(parse_int).unwrap_or(0);
                if n == 1 {
                    // Of a sample without any ALT left only these two are.
                    return Quiet {
                        ploidy: s.ploidy,
                        depth: number(s.record_dp),
                        gq: s.gq,
                        ..Quiet::default()
                    };
                }
                let call = s.likelihoods.map(|l| &calls[l]);
                let value = |i: usize| text.split(|&b| b == b':').nth(i).filter(|v| *v != b".");
                let mut own = Vec::new();
                for &(i, k) in others.iter().filter(|_| !s.dropped) {
                    if let Some(v) = value(i) {
                        own.push((names.place(k), w.formats.subset(k, v, &kept_of_all)));
                    }
                }
                Quiet {
                    ploidy: s.ploidy,
                    phased: s.phased,
                    depth: number(s.dp),
                    gq: Outcome::new(s, call, &kept_of_all).gq,
                    ad: s
                        .has_ad
                        .then(|| kept_of_all.iter().map(|&a| depths[a]).collect()),
                    phase: [s.pgt, s.pid, s.ps],
                    others: own,
                }
            })
            .collect();
        push_quiet(&mut line, &quiet, &names, n);
        arrange_samples(&mut line, rec.sample_count(), w);
        line.push(b'\n');
        Line {
            text: line,
            jittered_qd: None,
            ref_len: (alleles[0].len() - trim).max(1) as i64,
        }
    }
}

/// GATK `MathUtils.log10OneMinusPow10`.
fn one_minus(a: f64) -> f64 {
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    let b = a * std::f64::consts::LN_10;
    let ln = if b < -std::f64::consts::LN_2 {
        jmath::log1p(-jmath::exp(b))
    } else {
        jmath::ln(-jmath::expm1(b))
    };
    ln * (1.0 / std::f64::consts::LN_10)
}
