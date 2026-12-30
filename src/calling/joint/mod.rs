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

#[cfg(test)]
mod run_tests;
mod samples;
mod strand;
mod write;

use super::combine::record::depth;
use super::genotype::{self, AfPriors, AlleleKind, PlPlans, allele_counts, genotypes};
use super::gvcf::{GvcfReader, NON_REF, OLD_SPAN_DEL, Rec, parse_int};
use super::info::{FormatFields, InfoTypes};
use super::io::{Error, Reference};
use super::jmath::{GATK_SEED, JavaRandom};
use super::vcfout::VcfWriter;
use samples::{Inputs, Likelihoods, Sample, hom_ref, normalize_pl};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

pub struct JointConfig {
    pub reference: PathBuf,
    pub input: PathBuf,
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
}

pub fn run(cfg: &JointConfig, command: Option<&str>) -> Result<(), Error> {
    let mut reference = Reference::open(&cfg.reference)?;
    let mut reader = GvcfReader::open(&cfg.input, cfg.threads)?;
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
    let mut out = VcfWriter::create(&cfg.output, &header, contigs, cfg.index)?;
    // As GATK: a record is genotyped when its REF span overlaps an interval.
    if let Some(iv) = &intervals {
        reader.restrict(iv)?;
    }
    // Records without a genotyped ALT produce nothing and change nothing.
    reader.variant_sites_only();
    let threads = cfg.threads.max(1);
    let types = Arc::new(InfoTypes::read(reader.meta.iter()));
    let formats = Arc::new(FormatFields::read(reader.meta.iter()));
    let worker = |_| Worker {
        plans: PlPlans::default(),
        types: types.clone(),
        formats: formats.clone(),
        order: order.clone(),
    };
    let mut workers: Vec<Worker> = (0..threads).map(worker).collect();
    let batch_len = if threads == 1 {
        1
    } else {
        BATCH_PER_THREAD * threads
    };
    let mut rng = JavaRandom::new(GATK_SEED);
    let mut dels: Vec<(usize, i64, i64)> = Vec::new();
    let mut batch: Vec<Rec> = Vec::with_capacity(batch_len);
    // Sites with too many alleles, and the first of them.
    let mut crowded: (usize, String) = Default::default();
    loop {
        batch.clear();
        while batch.len() < batch_len
            && let Some(rec) = reader.next_rec()?
        {
            rec.check_non_ref(|| format!("{}:{}", contigs[rec.tid].name, rec.pos + 1))?;
            batch.push(rec);
        }
        if batch.is_empty() {
            if crowded.0 > 0 {
                eprintln!(
                    "warning: {} site(s) with more than {} alleles are not in the output, as in \
                     GATK. The first is {}.",
                    crowded.0,
                    genotype::MAX_ALLELES,
                    crowded.1
                );
            }
            return out.finish();
        }
        for rec in batch.iter().filter(|r| too_many_alleles(r)) {
            if crowded.0 == 0 {
                crowded.1 = format!("{}:{}", contigs[rec.tid].name, rec.pos + 1);
            }
            crowded.0 += 1;
        }
        let sites = parallel(&mut workers, &batch, |w, rec| Site::evaluate(rec, cfg, w));
        // Whether `*` is kept depends on the deletions written before it.
        let mut called: Vec<(&Rec, Site, Vec<usize>)> = Vec::new();
        for (rec, site) in batch.iter().zip(sites) {
            if let Some(site) = site
                && let Some(kept) = site.kept_alleles(rec, cfg, &mut dels)
            {
                if rec.info(b"RAW_MQ").is_some() && rec.info(b"RAW_MQandDP").is_none() {
                    let at = format!("{}:{}", contigs[rec.tid].name, rec.pos + 1);
                    return Err(format!(
                        "{at} has RAW_MQ in INFO and no RAW_MQandDP, as from a GATK older than 4.1. \
                         GATK refuses such a GVCF too. Make it again with HaplotypeCaller."
                    )
                    .into());
                }
                called.push((rec, site, kept));
            }
        }
        let lines = parallel(&mut workers, &called, |w, (rec, site, kept)| {
            site.write(rec, &contigs[rec.tid].name, kept, w)
        });
        for ((rec, ..), mut line) in called.iter().zip(lines) {
            let Some(line) = &mut line else { continue };
            if let Some(at) = line.jittered_qd {
                let qd = rng.next_gaussian() * write::QD_JITTER_SD + write::QD_JITTER_MEAN;
                line.text.splice(at..at, write::format_qd(qd).into_bytes());
            }
            out.record(rec.tid, rec.pos, rec.pos + line.ref_len, &line.text)?;
        }
    }
}

/// Records given to each thread at a time.
const BATCH_PER_THREAD: usize = 256;

/// Buffers and tables a thread keeps from site to site.
struct Worker {
    plans: PlPlans,
    types: Arc<InfoTypes>,
    formats: Arc<FormatFields>,
    /// The samples as they are written, unless in the order of the input.
    order: Option<Arc<[usize]>>,
}

/// `f` of every item, in order, computed on one thread per worker.
fn parallel<'a, T: Sync, R: Send>(
    workers: &mut [Worker],
    items: &'a [T],
    f: impl Fn(&mut Worker, &'a T) -> R + Sync,
) -> Vec<R> {
    // Items taken at a time: enough to make taking them cheap.
    const TAKE: usize = 8;
    if workers.len() == 1 || items.len() <= TAKE {
        return items.iter().map(|x| f(&mut workers[0], x)).collect();
    }
    let next = AtomicUsize::new(0);
    let work = |w: &mut Worker| {
        let mut done: Vec<(usize, Vec<R>)> = Vec::new();
        loop {
            let from = next.fetch_add(TAKE, Ordering::Relaxed);
            if from >= items.len() {
                return done;
            }
            let to = (from + TAKE).min(items.len());
            done.push((from, items[from..to].iter().map(|x| f(w, x)).collect()));
        }
    };
    let (first, others) = workers.split_first_mut().unwrap();
    let mut parts = std::thread::scope(|s| {
        let running: Vec<_> = others.iter_mut().map(|w| s.spawn(|| work(w))).collect();
        let mut parts = work(first);
        for r in running {
            match r.join() {
                Ok(p) => parts.extend(p),
                Err(e) => std::panic::resume_unwind(e),
            }
        }
        parts
    });
    parts.sort_unstable_by_key(|p| p.0);
    parts.into_iter().flat_map(|p| p.1).collect()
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
        if !all[1..].iter().any(|&i| full[i] != b"*") {
            return None;
        }
        if too_many_alleles(rec) {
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
        if af.qual() < cfg.call_conf {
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
    /// allele is left; otherwise the site is written, and its deletions are
    /// added to `dels` (contig, start, last base covered).
    fn kept_alleles(
        &self,
        rec: &Rec,
        cfg: &JointConfig,
        dels: &mut Vec<(usize, i64, i64)>,
    ) -> Option<Vec<usize>> {
        let allele_floor = -cfg.call_conf / 10.0;
        let covered = dels
            .iter()
            .any(|&(t, s, e)| t == rec.tid && s < rec.pos && rec.pos <= e);
        let full = alleles(rec);
        let spans = |a: usize| matches!(full[self.alleles[a]], b"*" | OLD_SPAN_DEL);
        let mut kept: Vec<usize> = vec![0];
        for a in 1..self.kinds.len() {
            if self.af.log10_p_ref_by_allele[a] + 1e-10 < allele_floor && (!spans(a) || covered) {
                kept.push(a);
            }
        }
        if kept[1..].iter().all(|&a| spans(a)) {
            return None;
        }
        dels.retain(|&(t, _, e)| t == rec.tid && e >= rec.pos);
        let ref_len = full[0].len();
        for &a in &kept[1..] {
            // As GATK, a kept `*` counts as an allele one base long.
            let alt_len = full[self.alleles[a]].len();
            if ref_len > alt_len {
                dels.push((rec.tid, rec.pos, rec.pos + (ref_len - alt_len) as i64));
            }
        }
        Some(kept)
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

/// The kinds of a site's alleles, REF first.
fn allele_kinds<'a>(alleles: impl Iterator<Item = &'a [u8]>, ref_len: usize) -> Vec<AlleleKind> {
    alleles
        .enumerate()
        .map(|(i, allele)| {
            if i == 0 {
                AlleleKind::Ref
            } else if allele == b"*" {
                AlleleKind::SpanDel
            } else if allele.len() == ref_len {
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
