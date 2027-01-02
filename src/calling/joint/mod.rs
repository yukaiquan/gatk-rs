//! General GenotypeGVCFs: joint genotyping of a combined (or single-sample)
//! GVCF into a multi-sample VCF, following GATK 4.7's GenotypeGVCFs.
//!
//! - Only records with an ALT other than `*` and `<NON_REF>` are genotyped;
//!   reference blocks and spanning-deletion-only positions are skipped.
//! - `<NON_REF>` is removed with its genotype likelihoods. Reference-block
//!   samples get `AD` = (MIN_DP, 0, ...) and `DP` = MIN_DP.
//! - QUAL and the allele subset come from the allele frequency calculator
//!   (the same one HaplotypeCaller uses), over all samples. Sites below the
//!   calling confidence (30) are dropped, as are alleles with no support.
//! - A site with more than 50 alleles, REF included, is passed over.
//! - Genotypes are the most likely PL; GQ is the second-best PL, capped at 99.
//! - INFO: AC/AF/AN from the calls, MLEAC/MLEAF from the calculator, DP and
//!   rank sums passed through, MQ from RAW_MQandDP, FS and SOR from the summed
//!   SB tables, QD (with GATK's seeded jitter from 35 on), ExcessHet, and
//!   InbreedingCoeff from 10 samples on.

mod everywhere;
#[cfg(test)]
mod run_tests;
mod samples;
mod write;

use super::annotation::draw_qd;
use super::combine::{Inputs as GvcfInputs, read, record::depth};
use super::files::check_output;
use super::genotype::{self, AfPriors, AlleleKind, PlPlans, allele_counts, genotypes};
use super::gvcf::{GvcfReader, NON_REF, OLD_SPAN_DEL, Rec, RefCache, gt_ploidy, parse_int};
use super::info::{FormatFields, InfoTypes};
use super::io::{Contig, Error, Interval, Reference};
use super::jmath::{GATK_SEED, JavaRandom};
use super::progress::Progress;
use super::vcfout::{Shape, VcfWriter};
use samples::{Inputs, Likelihoods, Sample, hom_ref, normalize_pl};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Duration;
use write::Line;

#[derive(Default)]
pub struct JointConfig {
    pub reference: PathBuf,
    /// One GVCF, or several to be merged on the way.
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub intervals: Option<Vec<(usize, i64, i64)>>,
    /// Minimum phred-scaled site confidence to emit a site (GATK `-stand-call-conf`).
    pub call_conf: f64,
    /// Maximum alternate alleles genotyped at a site.
    pub max_alt_alleles: usize,
    pub priors: AfPriors,
    /// Worker threads; the output does not depend on it.
    pub threads: usize,
    /// Write an index beside a compressed output.
    pub index: bool,
    /// What is left out of the output.
    pub shape: Shape,
    /// Write every position that the input covers (GATK `-all-sites`).
    pub all_sites: bool,
    /// Tell on standard error how far the run is, this often.
    pub progress: Option<Duration>,
}

pub fn run(cfg: &JointConfig, command: Option<&str>) -> Result<(), Error> {
    check_output(&cfg.output, read(&cfg.reference, &cfg.inputs))?;
    match cfg.inputs.as_slice() {
        [one] => run_one(cfg, one, command),
        _ => {
            // A pipe takes the output only once.
            let again = std::fs::metadata(&cfg.output).is_ok_and(|m| !m.is_file());
            if cfg.all_sites || again || !run_merged(cfg, true, command)? {
                run_merged(cfg, false, command)?;
            }
            Ok(())
        }
    }
}

/// Genotype the sites of one GVCF.
fn run_one(cfg: &JointConfig, input: &Path, command: Option<&str>) -> Result<(), Error> {
    let mut reference = Reference::open(&cfg.reference)?;
    let mut reader = GvcfReader::open(input, cfg.threads)?;
    let inputs = std::slice::from_mut(&mut reader);
    let intervals = GvcfReader::agree(inputs, &mut reference, cfg.intervals.as_deref())?;
    let contigs = &reference.contigs;
    // GATK writes the samples in the order of their names.
    let names = &reader.samples;
    let mut order: Vec<usize> = (0..names.len()).collect();
    order.sort_by_key(|&i| &names[i]);
    let samples = order.iter().map(|&i| names[i].as_str());
    let header = super::header::genotype_gvcfs(&reader.meta, contigs, samples, command);
    let order: Option<Arc<[usize]>> = (!order.is_sorted()).then(|| order.into());
    let mut out = Output::create(cfg, &header, &reference, intervals.as_deref())?;
    // As GATK: a record is genotyped when its REF span overlaps an interval.
    if let Some(iv) = &intervals {
        reader.restrict(iv)?;
        GvcfReader::warn_unindexed(std::slice::from_ref(&reader));
    }
    if cfg.all_sites {
        let samples = reader.samples.len();
        let workers = Worker::several(cfg, &reader.meta, contigs, samples, order);
        return everywhere::run_one(cfg, reader, intervals, workers, &reference, out);
    }
    // Records without a genotyped ALT produce nothing and change nothing.
    reader.variant_sites_only();
    let mut workers = Worker::several(cfg, &reader.meta, contigs, reader.samples.len(), order);
    let batch_len = match workers.len() {
        1 => 1,
        n => BATCH_PER_THREAD * n,
    };
    let read = |batch: &mut Vec<Rec>| {
        while batch.len() < batch_len
            && let Some(rec) = reader.next_rec()?
        {
            rec.check_non_ref(|| format!("{}:{}", contigs[rec.tid].name, rec.pos + 1))?;
            batch.push(rec);
        }
        Ok(())
    };
    let genotype = |w: &mut Worker, rec: &Rec| w.genotype(rec, cfg);
    let write = |x: Option<Genotyped>| x.into_iter().try_for_each(|x| out.site(x));
    in_batches(&mut workers, read, genotype, write)?;
    out.finish()
}

/// Merge the GVCFs as CombineGVCFs does and genotype each merged record at
/// once. The merged GVCF, which has a line for nearly every position when there
/// are many samples, is never written. See [`GvcfInputs::sites`] for `fast` and
/// what is returned.
fn run_merged(cfg: &JointConfig, fast: bool, command: Option<&str>) -> Result<bool, Error> {
    let inputs = GvcfInputs::open(&cfg.reference, &cfg.inputs, cfg.intervals.as_deref())?;
    let contigs = inputs.contigs().to_vec();
    let merged = inputs.header(None)?;
    let lines = merged.lines().filter(|l| l.starts_with("##"));
    let meta: Vec<String> = lines.filter_map(super::header::as_read).collect();
    let header = super::header::genotype_gvcfs(&meta, &contigs, inputs.samples(), command);
    let intervals = inputs.intervals.clone();
    let mut out = Output::create(cfg, &header, &inputs.reference, intervals.as_deref())?;
    // The records of the merged file that GenotypeGVCFs with the same -L takes.
    let wanted = |rec: &Rec| {
        intervals.as_ref().is_none_or(|v| {
            let i = v.partition_point(|x| (x.0, x.2) <= (rec.tid, rec.pos));
            let own = |x: &(usize, i64, i64)| x.0 == rec.tid && x.1 <= rec.end;
            v.get(i).is_some_and(own)
        })
    };
    let workers = Worker::several(cfg, &meta, &contigs, inputs.samples().count(), None);
    if cfg.all_sites {
        everywhere::run_merged(cfg, inputs, workers, out)?;
        return Ok(true);
    }
    let work = |w: &mut Worker, rec: &Rec| {
        Ok(match wanted(rec) {
            true => w.genotype(rec, cfg),
            false => None,
        })
    };
    if !inputs.sites(fast, workers, work, |x| out.site(x))? {
        return Ok(false);
    }
    out.finish()?;
    Ok(true)
}

/// A site that has something to write or to warn of. What is written can depend
/// on the deletions written before it, so there are two versions then.
enum Genotyped {
    /// It has too many alleles.
    Crowded(String),
    Site {
        tid: usize,
        pos: i64,
        /// Where no deletion written before reaches the site.
        free: Option<Written>,
        /// Where one does, if that makes a difference.
        covered: Option<Option<Written>>,
    },
    /// Positions that only reference blocks cover.
    Blocks(everywhere::Blocks),
}

/// One version of a site.
struct Written {
    /// The last base that each of its deletions covers.
    deletions: Vec<i64>,
    /// `None` when no sample is called with an ALT allele after all.
    line: Option<Line>,
    /// Why GATK would stop here.
    error: Option<String>,
}

/// The output, and what goes from one site to the next.
struct Output {
    vcf: VcfWriter,
    rng: JavaRandom,
    /// The deletions written that may reach on: contig, start, last base.
    deletions: Vec<(usize, i64, i64)>,
    /// Sites with too many alleles, and the first of them.
    crowded: (usize, String),
    reference: Reference,
    bases: RefCache,
    line: Vec<u8>,
}

impl Output {
    fn create(
        cfg: &JointConfig,
        header: &str,
        reference: &Reference,
        intervals: Option<&[Interval]>,
    ) -> Result<Self, Error> {
        let progress = cfg.progress.map(|every| {
            let spans = intervals.unwrap_or_default();
            Arc::new(Progress::start(every, &reference.contigs, spans))
        });
        Ok(Self {
            vcf: VcfWriter::create(
                &cfg.output,
                header,
                &reference.contigs,
                cfg.index,
                &cfg.shape,
            )?
            .helped(cfg.threads)
            .tracked(progress),
            rng: JavaRandom::new(GATK_SEED),
            deletions: Vec::new(),
            crowded: Default::default(),
            reference: reference.reopen()?,
            bases: RefCache::default(),
            line: Vec::new(),
        })
    }

    /// Write a site, unless there is nothing to write. Sites come in order.
    fn site(&mut self, x: Genotyped) -> Result<(), Error> {
        let (tid, pos, free, covered) = match x {
            Genotyped::Crowded(at) => {
                if self.crowded.0 == 0 {
                    self.crowded.1 = at;
                }
                self.crowded.0 += 1;
                return Ok(());
            }
            Genotyped::Blocks(x) => return self.blocks(x),
            Genotyped::Site {
                tid,
                pos,
                free,
                covered,
            } => (tid, pos, free, covered),
        };
        let reaches = |&(t, s, e): &(usize, i64, i64)| t == tid && s < pos && pos <= e;
        let version = match covered {
            Some(x) if self.deletions.iter().any(reaches) => x,
            _ => free,
        };
        let Some(x) = version else { return Ok(()) };
        if let Some(e) = x.error {
            return Err(e.into());
        }
        self.deletions.retain(|&(t, _, e)| t == tid && e >= pos);
        self.deletions
            .extend(x.deletions.iter().map(|&end| (tid, pos, end)));
        let Some(mut line) = x.line else {
            return Ok(());
        };
        if let Some(at) = line.jittered_qd {
            let qd = draw_qd(&mut self.rng);
            line.text.splice(at..at, qd.into_bytes());
        }
        self.vcf.record(tid, pos, pos + line.ref_len, &line.text)
    }

    fn finish(self) -> Result<(), Error> {
        let (n, first) = &self.crowded;
        if *n > 0 {
            eprintln!(
                "warning: {n} site(s) with more than {} alleles are not in the output, as in GATK. \
                 The first is {first}.",
                genotype::MAX_ALLELES
            );
        }
        self.vcf.finish()
    }
}

/// Records given to each thread at a time.
const BATCH_PER_THREAD: usize = 256;

/// Records a thread takes at a time: enough to make taking them cheap.
const TAKE: usize = 8;

/// Buffers and tables a thread keeps from site to site.
#[derive(Clone)]
struct Worker {
    plans: PlPlans,
    types: Arc<InfoTypes>,
    formats: Arc<FormatFields>,
    /// The names of the contigs.
    contigs: Arc<[String]>,
    /// How many samples there are.
    samples: usize,
    /// The samples as they are written, unless in the order of the input.
    order: Option<Arc<[usize]>>,
}

impl Worker {
    /// One for each thread.
    fn several(
        cfg: &JointConfig,
        meta: &[String],
        contigs: &[Contig],
        samples: usize,
        order: Option<Arc<[usize]>>,
    ) -> Vec<Self> {
        let types = Arc::new(InfoTypes::read(meta.iter()));
        let formats = Arc::new(FormatFields::read(meta.iter()));
        let contigs: Arc<[String]> = contigs.iter().map(|c| c.name.clone()).collect();
        let one = |_| Self {
            plans: PlPlans::default(),
            types: types.clone(),
            formats: formats.clone(),
            contigs: contigs.clone(),
            samples,
            order: order.clone(),
        };
        (0..cfg.threads.max(1)).map(one).collect()
    }

    /// Genotype a record; `None` when nothing comes of it.
    fn genotype(&mut self, rec: &Rec, cfg: &JointConfig) -> Option<Genotyped> {
        let changed = self.with_star(rec);
        let rec = changed.as_ref().unwrap_or(rec);
        if too_many_alleles(rec) {
            let at = format!("{}:{}", self.contigs[rec.tid], rec.pos + 1);
            return Some(Genotyped::Crowded(at));
        }
        let site = Site::evaluate(rec, cfg, self)?;
        self.versions(&site, rec, cfg)
    }

    /// The record as GATK takes it where it has a `<*:DEL>`, which GATK 3 wrote for `*`:
    /// with a `*` too, or without any of the two where there is no other ALT.
    fn with_star(&mut self, rec: &Rec) -> Option<Rec> {
        let full = alleles(rec);
        if !full.contains(&OLD_SPAN_DEL) {
            return None;
        }
        // The record's allele behind each of the new ones.
        let mut map: Vec<usize> = (0..full.len()).collect();
        let mut alts = full[1..].to_vec();
        if alts.iter().all(|a| a.first() == Some(&b'<')) {
            map.retain(|&i| full[i] != OLD_SPAN_DEL);
            alts.retain(|a| *a != OLD_SPAN_DEL);
        } else if alts.contains(&&b"*"[..]) {
            return None;
        } else {
            map.push(full.iter().position(|a| *a == NON_REF).unwrap_or(0));
            alts.push(b"*");
        }
        let alt = if alts.is_empty() {
            b".".to_vec()
        } else {
            alts.join(&b',')
        };
        let keys: Vec<&[u8]> = rec.format().split(|&b| b == b':').collect();
        let mut column = 0;
        let mut line = Vec::new();
        for text in rec.line().split(|&b| b == b'\t') {
            if column > 0 {
                line.push(b'\t');
            }
            match column {
                4 => line.extend_from_slice(&alt),
                9.. => {
                    let values: Vec<&[u8]> = text.split(|&b| b == b':').collect();
                    let gt = keys.iter().position(|k| *k == b"GT");
                    let gt = gt.and_then(|i| values.get(i));
                    let ploidy = gt.map_or(2, |gt| gt_ploidy(gt));
                    for (i, value) in values.iter().enumerate() {
                        if i > 0 {
                            line.push(b':');
                        }
                        let list: Vec<&[u8]> = value.split(|&b| b == b',').collect();
                        let plan: Vec<usize> = match keys.get(i) {
                            Some(k) if *k == b"PL" && *value != b"." => {
                                let plan = self.plans.get(&map, ploidy);
                                plan.iter().map(|&i| i as usize).collect()
                            }
                            Some(k) if *k == b"AD" && *value != b"." => map.clone(),
                            _ => {
                                line.extend_from_slice(value);
                                continue;
                            }
                        };
                        let of = plan.iter().map(|&i| list.get(i).copied());
                        let new: Option<Vec<&[u8]>> = of.collect();
                        line.extend_from_slice(&new.map_or(b".".to_vec(), |x| x.join(&b',')));
                    }
                }
                _ => line.extend_from_slice(text),
            }
            column += 1;
        }
        Some(Rec::merged((rec.tid, rec.pos), line))
    }

    /// What is written of a site, with and without a deletion from before.
    fn versions(&mut self, site: &Site, rec: &Rec, cfg: &JointConfig) -> Option<Genotyped> {
        let free = site.kept_alleles(rec, cfg, false);
        let covered = site.kept_alleles(rec, cfg, true);
        if free.is_none() && covered.is_none() {
            return None;
        }
        let covered = (covered != free).then_some(covered);
        let mut write = |kept: Option<Vec<usize>>| {
            let kept = kept?;
            let wanted = cfg.all_sites || !site.only_old_star(rec, &kept);
            Some(Written {
                deletions: site.deletions(rec, &kept),
                error: wanted.then(|| self.old_mapping_quality(rec)).flatten(),
                line: wanted.then(|| site.write(rec, &kept, cfg, self)).flatten(),
            })
        };
        Some(Genotyped::Site {
            tid: rec.tid,
            pos: rec.pos,
            free: write(free),
            covered: covered.map(write),
        })
    }

    fn old_mapping_quality(&self, rec: &Rec) -> Option<String> {
        if rec.info(b"RAW_MQ").is_none() || rec.info(b"RAW_MQandDP").is_some() {
            return None;
        }
        Some(format!(
            "{}:{} has RAW_MQ in INFO and no RAW_MQandDP, as from a GATK older than 4.1. GATK \
             refuses such a GVCF too. Make it again with HaplotypeCaller.",
            self.contigs[rec.tid],
            rec.pos + 1
        ))
    }
}

/// Do `work` on what `read` gives, one batch after the other until one is empty, and
/// hand the results to `write` in order. There is one thread per worker. The first
/// reads the next batch and writes the results of the last while the others work.
fn in_batches<T: Sync, R: Send>(
    workers: &mut [Worker],
    mut read: impl FnMut(&mut Vec<T>) -> Result<(), Error>,
    work: impl Fn(&mut Worker, &T) -> R + Sync,
    mut write: impl FnMut(R) -> Result<(), Error>,
) -> Result<(), Error> {
    let (own, others) = workers.split_first_mut().unwrap();
    let mut batch = Vec::new();
    let mut failed = read(&mut batch);
    if others.is_empty() {
        loop {
            batch.iter().try_for_each(|x| write(work(own, x)))?;
            failed?;
            if batch.is_empty() {
                return Ok(());
            }
            batch.clear();
            failed = read(&mut batch);
        }
    }
    let mut next = Vec::new();
    let mut made: Vec<(usize, Vec<R>)> = Vec::new();
    loop {
        let (at, items) = (AtomicUsize::new(0), batch.as_slice());
        let some = |w: &mut Worker| {
            let mut done: Vec<(usize, Vec<R>)> = Vec::new();
            loop {
                let from = at.fetch_add(TAKE, Ordering::Relaxed);
                if from >= items.len() {
                    return done;
                }
                let to = (from + TAKE).min(items.len());
                done.push((from, items[from..to].iter().map(|x| work(w, x)).collect()));
            }
        };
        let last = std::mem::take(&mut made);
        let read_on = failed.is_ok() && !items.is_empty();
        made = std::thread::scope(|s| {
            let few = items.len().div_ceil(TAKE);
            let others = others.iter_mut().take(few);
            let running: Vec<_> = others.map(|w| s.spawn(|| some(w))).collect();
            let written = (last.into_iter().flat_map(|x| x.1)).try_for_each(&mut write);
            if written.is_ok() && read_on {
                failed = read(&mut next);
            }
            let mut parts = some(own);
            for r in running {
                match r.join() {
                    Ok(p) => parts.extend(p),
                    Err(e) => std::panic::resume_unwind(e),
                }
            }
            written.map(|()| parts)
        })?;
        made.sort_unstable_by_key(|p| p.0);
        if items.is_empty() {
            return failed;
        }
        batch.clear();
        std::mem::swap(&mut batch, &mut next);
    }
}

/// A site whose QUAL passes the calling confidence.
struct Site<'a> {
    samples: Vec<Sample<'a>>,
    likelihoods: Vec<Likelihoods>,
    /// Allelic depths, sample after sample. They and the likelihoods are over
    /// the record's alleles without `<NON_REF>`, `all_alleles` of them.
    depths: Vec<i64>,
    all_alleles: usize,
    /// The genotyped alleles, as indices into the record's alleles.
    alleles: Vec<usize>,
    /// The same alleles, as indices into those without `<NON_REF>`.
    site_alleles: Vec<usize>,
    kinds: Vec<AlleleKind>,
    af: genotype::AfResult,
}

/// The record's alleles, REF first.
fn alleles(rec: &Rec) -> Vec<&[u8]> {
    std::iter::once(rec.ref_allele())
        .chain(rec.alts())
        .collect()
}

/// INFO DP of the merged record: the record's own, else what its samples add up to.
fn site_depth(rec: &Rec) -> i64 {
    match rec.info(b"DP") {
        Some(v) => parse_int(v).unwrap_or(0),
        None => depth(rec.format(), rec.sample_texts()),
    }
}

/// Whether GATK passes over the site for its number of alleles, which it
/// counts without `<NON_REF>`.
fn too_many_alleles(rec: &Rec) -> bool {
    1 + rec.alts().filter(|a| *a != NON_REF).count() > genotype::MAX_ALLELES
}

impl<'a> Site<'a> {
    /// Genotype likelihoods, allele frequencies and QUAL of a record, or
    /// `None` when it has nothing to call.
    fn evaluate(rec: &'a Rec, cfg: &JointConfig, w: &mut Worker) -> Option<Self> {
        let full = alleles(rec);
        // Per-sample inputs, restricted to the alleles without <NON_REF>.
        let nr = full.iter().position(|a| *a == NON_REF);
        let all: Vec<usize> = (0..full.len()).filter(|&i| Some(i) != nr).collect();
        if !cfg.all_sites && !all[1..].iter().any(|&i| full[i] != b"*") {
            return None;
        }
        // GATK regenotypeVC passes over sites without reads.
        if site_depth(rec) <= 0 {
            return None;
        }
        let Inputs {
            mut samples,
            likelihoods,
            depths,
        } = Inputs::read(rec, full.len(), &all, &mut w.plans);
        if cannot_be_genotyped(&samples) {
            return None;
        }
        let places =
            |v: &[Sample]| -> Vec<usize> { v.iter().filter_map(|s| s.likelihoods).collect() };
        let mut of = places(&samples);
        let mut site_alleles: Vec<usize> = (0..all.len()).collect();
        // Past the most alleles allowed, only the likeliest go into the
        // calculation, without the samples that turn out empty and with
        // normalized PLs. The calls are made from the PLs as they were.
        let mut fewer: Vec<Likelihoods> = Vec::new();
        if all.len() - 1 > cfg.max_alt_alleles {
            site_alleles = most_likely_alleles(&likelihoods, &of, all.len(), cfg.max_alt_alleles);
            for l in &likelihoods {
                let mut l = l.over(&site_alleles, &mut w.plans);
                normalize_pl(&mut l.pl);
                fewer.push(l);
            }
            samples.iter_mut().for_each(Sample::drop_if_empty);
            of = places(&samples);
        }
        let used = if fewer.is_empty() {
            &likelihoods
        } else {
            &fewer
        };
        let alleles: Vec<usize> = site_alleles.iter().map(|&a| all[a]).collect();
        let ref_len = full[0].len();
        let kinds = allele_kinds(alleles.iter().map(|&a| full[a]), ref_len);
        let gls: Vec<Vec<f64>> = used
            .iter()
            .map(|l| l.pl.iter().map(|&p| p as f64 / -10.0).collect())
            .collect();
        let mut distinct: Vec<(usize, &[f64])> = used
            .iter()
            .zip(&gls)
            .map(|(l, g)| (l.ploidy, g.as_slice()))
            .collect();
        // Hom-ref calls without PLs take part with what their GQ stands for.
        let mut from_gq: Vec<Vec<f64>> = Vec::new();
        if samples.iter().any(|s| s.ref_quality().is_some()) {
            let qualities = samples.iter().filter_map(Sample::ref_quality);
            from_gq.extend(qualities.map(|gq| ref_call_likelihoods(gq, kinds.len())));
            let mut next = distinct.len()..;
            of.clear();
            for s in &samples {
                let own = s.ref_quality().and_then(|_| next.next());
                of.extend(own.or(s.likelihoods));
            }
            distinct.extend(from_gq.iter().map(|g| (2, g.as_slice())));
        }
        let af = genotype::allele_frequency_grouped(&kinds, ref_len, &distinct, &of, cfg.priors);
        if !cfg.all_sites && af.qual() < cfg.call_conf {
            return None;
        }
        samples.iter_mut().for_each(Sample::drop_if_empty);
        Some(Self {
            samples,
            likelihoods,
            depths,
            all_alleles: all.len(),
            alleles,
            site_alleles,
            kinds,
            af,
        })
    }

    /// GATK calculateOutputAlleleSubset: an alt allele is kept when its own
    /// posterior passes -stand-call-conf; a spanning deletion only where an
    /// emitted upstream deletion covers this position. `None` when no alt
    /// allele is left, unless all sites are wanted; otherwise the site is written.
    fn kept_alleles(&self, rec: &Rec, cfg: &JointConfig, covered: bool) -> Option<Vec<usize>> {
        let allele_floor = -cfg.call_conf / 10.0;
        let full = alleles(rec);
        let spans = |a: usize| matches!(full[self.alleles[a]], b"*" | OLD_SPAN_DEL);
        let mut kept: Vec<usize> = vec![0];
        for a in 1..self.kinds.len() {
            if self.af.log10_p_ref_by_allele[a] + 1e-10 < allele_floor && (!spans(a) || covered) {
                kept.push(a);
            }
        }
        // `*` alone is nothing. A lone `<*:DEL>` is not written either, but still counts as
        // a deletion for what follows.
        let nothing = match kept[1..] {
            [] => true,
            [a] => full[self.alleles[a]] == b"*",
            _ => false,
        };
        (cfg.all_sites || !nothing).then_some(kept)
    }

    fn only_old_star(&self, rec: &Rec, kept: &[usize]) -> bool {
        matches!(kept[1..], [a] if alleles(rec)[self.alleles[a]] == OLD_SPAN_DEL)
    }

    /// The last base that each deletion among the `kept` alleles covers.
    fn deletions(&self, rec: &Rec, kept: &[usize]) -> Vec<i64> {
        let full = alleles(rec);
        let ref_len = full[0].len();
        // As GATK, a kept `*` counts as an allele one base long.
        let lengths = (kept[1..].iter()).map(|&a| allele_len(full[self.alleles[a]]));
        let shorter = lengths.filter(|&n| n < ref_len);
        shorter.map(|n| rec.pos + (ref_len - n) as i64).collect()
    }
}

/// GATK `cannotBeGenotyped`: no sample has likelihoods, or one is called with
/// an alt allele but has none.
fn cannot_be_genotyped(samples: &[Sample]) -> bool {
    let lacks = |s: &Sample| {
        let called = s.called.as_deref().is_some_and(|c| !hom_ref(c));
        called && s.likelihoods.is_none()
    };
    samples.iter().all(|s| s.likelihoods.is_none()) || samples.iter().any(lacks)
}

/// GATK `makeApproximateDiploidLog10LikelihoodsFromGQ`: the likelihoods over
/// `n` alleles of a diploid sample called hom-ref with this GQ.
fn ref_call_likelihoods(gq: i64, n: usize) -> Vec<f64> {
    let pl = |g: &Vec<usize>| match g.iter().filter(|&&a| a == 0).count() {
        2 => 0,
        1 => gq,
        _ => 10 * gq,
    };
    let all = genotypes(2, n);
    all.iter().map(|g| pl(g) as f64 / -10.0).collect()
}

/// The length of an allele as htsjdk sees it: a symbolic one has none.
fn allele_len(allele: &[u8]) -> usize {
    match allele.first() {
        Some(b'<') => 0,
        _ => allele.len(),
    }
}

/// The kinds of a site's alleles, REF first.
fn allele_kinds<'a>(alleles: impl Iterator<Item = &'a [u8]>, ref_len: usize) -> Vec<AlleleKind> {
    alleles
        .enumerate()
        .map(|(i, allele)| {
            if i == 0 {
                AlleleKind::Ref
            } else if allele == b"*" {
                AlleleKind::SpanDel
            } else if allele_len(allele) == ref_len {
                AlleleKind::Snp
            } else {
                AlleleKind::Indel
            }
        })
        .collect()
}

/// Keep the reference and the `max` alternate alleles with the most
/// likelihood support (GATK AlleleSubsettingUtils.calculateMostLikelyAlleles).
/// `of` gives each sample's entry in `likelihoods`.
fn most_likely_alleles(
    likelihoods: &[Likelihoods],
    of: &[usize],
    n: usize,
    max: usize,
) -> Vec<usize> {
    let mut sums = vec![0f64; n];
    for &l in of {
        let Likelihoods { ploidy, pl, .. } = &likelihoods[l];
        let gts = genotypes(*ploidy, n);
        // The first of equally likely genotypes.
        let best = (0..pl.len()).min_by_key(|&i| pl[i]).unwrap_or(0);
        let diff = (pl[best] as f64 / -10.0 - pl[0] as f64 / -10.0).abs();
        for (a, _) in allele_counts(&gts[best]) {
            if a != 0 {
                sums[a] += diff;
            }
        }
    }
    let mut order: Vec<usize> = (1..n).collect();
    order.sort_by(|&a, &b| sums[b].partial_cmp(&sums[a]).unwrap().then(a.cmp(&b)));
    let mut keep: Vec<usize> = order[..max].to_vec();
    keep.sort_unstable();
    keep.insert(0, 0);
    keep
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_tied_best_genotype_still_supports_its_alleles() {
        // Diploid over 4 alleles; 0/3 and 1/3 are equally likely, and GATK
        // takes the first. The other sample supports 0/2, but less.
        let mut tied = vec![50; 10];
        (tied[6], tied[7]) = (0, 0);
        let mut other = vec![20; 10];
        other[3] = 0;
        let l = [tied, other].map(|pl| Likelihoods { ploidy: 2, pl });
        assert_eq!(most_likely_alleles(&l, &[0, 1], 4, 1), [0, 3]);
        assert_eq!(most_likely_alleles(&l, &[0, 1], 4, 2), [0, 2, 3]);
    }
}
