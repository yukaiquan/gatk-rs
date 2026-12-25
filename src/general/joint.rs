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
//! - Genotypes are the most likely PL; GQ is the second-best PL, capped at 99.
//! - INFO: AC/AF/AN from the calls, MLEAC/MLEAF from the calculator, DP and
//!   rank sums passed through, MQ from RAW_MQandDP, FS and SOR from the summed
//!   SB tables, QD (with GATK's seeded jitter above 35), ExcessHet, and
//!   InbreedingCoeff from 10 samples on.

use super::caller::{format_vcf_double, java_fixed};
use super::cmath;
use super::genotype::{
    self, AfPriors, AlleleKind, PlPlans, allele_counts, excess_het, genotype_index, genotypes,
};
use super::gvcf::{Contigs, GvcfReader, NON_REF, Rec, gt_ploidy, parse_float, parse_int, push_int};
use super::io::{Error, Reference};
use super::jmath;
use super::vcfout::{VcfWriter, format_qual};
use std::collections::{BTreeSet, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::path::PathBuf;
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
}

/// INFO keys from the input that are recomputed or dropped.
const RECOMPUTED_INFO: &[&str] = &[
    "AC",
    "AF",
    "AN",
    "MLEAC",
    "MLEAF",
    "END",
    "RAW_MQandDP",
    "MQ",
    "QD",
    "FS",
    "SOR",
    "ExcessHet",
    "InbreedingCoeff",
];

pub fn run(cfg: &JointConfig, command: &str) -> Result<(), Error> {
    let reference = Reference::open(&cfg.reference)?;
    let mut reader = GvcfReader::open(&cfg.input, Contigs::new(&reference), cfg.threads)?;
    let contigs: Vec<(String, i64)> = reference
        .contigs
        .iter()
        .map(|c| (c.name.clone(), c.len))
        .collect();
    let header = build_header(&reader, &contigs, command);
    let mut out = VcfWriter::create(&cfg.output, &header, &contigs)?;
    // As GATK: a record is genotyped when its REF span overlaps an interval.
    if let Some(iv) = &cfg.intervals {
        reader.restrict(iv)?;
    }
    // Records without a genotyped ALT produce nothing and change nothing.
    reader.variant_sites_only();
    let threads = cfg.threads.max(1);
    let mut workers: Vec<Worker> = (0..threads).map(|_| Worker::default()).collect();
    let batch_len = if threads == 1 {
        1
    } else {
        BATCH_PER_THREAD * threads
    };
    let mut rng = JavaRandom::new(QD_SEED);
    let mut dels: Vec<(usize, i64, i64)> = Vec::new();
    let mut batch: Vec<Rec> = Vec::with_capacity(batch_len);
    loop {
        batch.clear();
        while batch.len() < batch_len
            && let Some(rec) = reader.next_rec()?
        {
            batch.push(rec);
        }
        if batch.is_empty() {
            return out.finish();
        }
        let sites = parallel(&mut workers, &batch, |w, rec| Site::evaluate(rec, cfg, w));
        // Whether `*` is kept depends on the deletions written before it.
        let mut called: Vec<(&Rec, Site, Vec<usize>)> = Vec::new();
        for (rec, site) in batch.iter().zip(sites) {
            if let Some(site) = site
                && let Some(kept) = site.kept_alleles(rec, cfg, &mut dels)
            {
                called.push((rec, site, kept));
            }
        }
        let lines = parallel(&mut workers, &called, |w, (rec, site, kept)| {
            site.write(rec, &contigs[rec.tid].0, kept, w)
        });
        for ((rec, ..), mut line) in called.iter().zip(lines) {
            let Some(line) = &mut line else { continue };
            if let Some(at) = line.jittered_qd {
                let qd = rng.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
                line.text.splice(at..at, format_qd(qd).into_bytes());
            }
            out.record(rec.tid, rec.pos, rec.pos + line.ref_len, &line.text)?;
        }
    }
}

/// Records given to each thread at a time.
const BATCH_PER_THREAD: usize = 256;

/// Buffers and tables a thread keeps from site to site.
#[derive(Default)]
struct Worker {
    plans: PlPlans,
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

/// One sample's values at a site.
struct Sample<'a> {
    ploidy: usize,
    phased: bool,
    /// Its likelihoods in `Site::likelihoods`, if it has any.
    likelihoods: Option<usize>,
    /// Whether its record gives AD. Otherwise the depth all supports REF.
    has_ad: bool,
    dp: Option<&'a [u8]>,
    /// FORMAT DP of the record, which for a reference block is not `dp`.
    record_dp: Option<&'a [u8]>,
    sb: Option<[i64; 4]>,
    pgt: Option<&'a [u8]>,
    pid: Option<&'a [u8]>,
    ps: Option<&'a [u8]>,
}

/// PLs that one or more samples of a site share, over the site's alleles.
/// Their minimum need not be 0: like GATK, dropping alleles leaves the other
/// PLs as they are, and what is computed from them rounds accordingly.
#[derive(Clone)]
struct Likelihoods {
    ploidy: usize,
    pl: Vec<i64>,
}

impl Likelihoods {
    /// The PLs over the alleles `keep` (indices into the current alleles).
    fn over(&self, keep: &[usize], plans: &mut PlPlans) -> Self {
        let plan = plans.get(keep, self.ploidy);
        Self {
            ploidy: self.ploidy,
            pl: plan.iter().map(|&i| self.pl[i as usize]).collect(),
        }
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

impl Sample<'_> {
    /// GATK `makeGenotypeCall` leaves nothing but a no-call of a sample
    /// without reads: not called non-ref in its record, GQ 0 and DP 0.
    fn drop_if_empty(&mut self, gq: Option<i64>) {
        if gq == Some(0) && self.record_dp.and_then(parse_int) == Some(0) {
            *self = Sample {
                likelihoods: None,
                has_ad: false,
                dp: None,
                record_dp: None,
                sb: None,
                pgt: None,
                pid: None,
                ps: None,
                ..*self
            };
        }
    }
}

/// Where the FORMAT values a site needs are in a sample's column.
struct Places {
    /// For each place, the index into `KEYS`.
    key_at: Vec<Option<usize>>,
}

const KEYS: [&[u8]; 10] = [
    b"GT", b"PL", b"AD", b"DP", b"MIN_DP", b"SB", b"PGT", b"PID", b"PS", b"GQ",
];

impl Places {
    fn new(format: &[u8]) -> Self {
        let mut key_at: Vec<Option<usize>> = Vec::new();
        for k in format.split(|&b| b == b':') {
            let i = KEYS.iter().position(|x| *x == k);
            key_at.push(i.filter(|_| !key_at.contains(&i)));
        }
        Self { key_at }
    }

    /// The values of `KEYS` in `text`, leaving out missing ones.
    fn values<'a>(&self, text: &'a [u8]) -> [Option<&'a [u8]>; 10] {
        let mut v = [None; 10];
        for (x, k) in text.split(|&b| b == b':').zip(&self.key_at) {
            if let Some(k) = k
                && x != b"."
            {
                v[*k] = Some(x);
            }
        }
        v
    }
}

/// The record's alleles, REF first.
fn alleles(rec: &Rec) -> Vec<&[u8]> {
    std::iter::once(rec.ref_allele())
        .chain(rec.alts())
        .collect()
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
        // GATK regenotypeVC passes over sites without INFO DP.
        if rec.info(b"DP").and_then(parse_int).unwrap_or(0) <= 0 {
            return None;
        }
        let places = Places::new(rec.format());
        let mut samples: Vec<Sample> = Vec::with_capacity(rec.sample_count());
        let mut depths: Vec<i64> = Vec::with_capacity(rec.sample_count() * all.len());
        let mut likelihoods: Vec<Likelihoods> = Vec::new();
        // GQ of the samples their records do not call non-ref.
        let mut gqs: Vec<Option<i64>> = Vec::with_capacity(rec.sample_count());
        // Samples with the same PL text and ploidy share their likelihoods.
        let mut known: HashMap<(&[u8], usize), Option<usize>, BuildHasherDefault<TextHasher>> =
            HashMap::default();
        for text in rec.sample_texts() {
            let [gt, pl, ad, dp, min_dp, sb, pgt, pid, ps, gq] = places.values(text);
            let ploidy = gt
                .map(gt_ploidy)
                .or_else(|| {
                    let n = pl?.split(|&b| b == b',').filter_map(parse_int).count();
                    (1..=20).find(|&p| genotype::genotype_count(p, full.len()) == n)
                })
                .unwrap_or(2);
            let shared = pl.and_then(|text| {
                *known.entry((text, ploidy)).or_insert_with(|| {
                    let pl: Vec<i64> = text.split(|&b| b == b',').filter_map(parse_int).collect();
                    let pl: Option<Vec<i64>> = w
                        .plans
                        .get(&all, ploidy)
                        .iter()
                        .map(|&i| pl.get(i as usize).copied())
                        .collect();
                    likelihoods.push(Likelihoods { ploidy, pl: pl? });
                    Some(likelihoods.len() - 1)
                })
            });
            let start = depths.len();
            depths.resize(start + all.len(), 0);
            let depths = &mut depths[start..];
            let record_dp = dp;
            // GATK cleanupGenotypeAnnotations: MIN_DP becomes DP.
            let dp = min_dp.or(dp);
            match ad {
                Some(ad) => {
                    let mut wanted = all.iter().zip(depths).peekable();
                    for (i, x) in ad.split(|&b| b == b',').enumerate() {
                        if let Some((_, d)) = wanted.next_if(|(a, _)| **a == i) {
                            *d = parse_int(x).unwrap_or(0);
                        }
                    }
                }
                // Reference block: the block's minimum depth all supports REF.
                None => depths[0] = dp.and_then(parse_int).unwrap_or(0),
            }
            let uncalled = gt.is_none_or(|g| {
                g.split(|&b| b == b'/' || b == b'|')
                    .all(|a| a == b"." || a == b"0")
            });
            samples.push(Sample {
                ploidy,
                phased: gt.is_some_and(|g| g.contains(&b'|')),
                likelihoods: shared,
                has_ad: ad.is_some(),
                dp,
                record_dp,
                sb: sb.and_then(|v| {
                    let mut x = v.split(|&b| b == b',').filter_map(parse_int);
                    let t = [x.next()?, x.next()?, x.next()?, x.next()?];
                    x.next().is_none().then_some(t)
                }),
                pgt,
                pid,
                ps,
            });
            gqs.push(gq.filter(|_| uncalled).and_then(parse_int));
        }
        if likelihoods.is_empty() {
            return None;
        }

        let mut of: Vec<usize> = samples.iter().filter_map(|s| s.likelihoods).collect();
        let mut site_alleles: Vec<usize> = (0..all.len()).collect();
        for (s, gq) in samples.iter_mut().zip(gqs) {
            s.drop_if_empty(gq);
        }
        // Past the most alleles allowed, only the likeliest go into the
        // calculation, without the samples dropped above and with normalized
        // PLs. The calls are made from the PLs as they were.
        let mut fewer: Vec<Likelihoods> = Vec::new();
        if all.len() - 1 > cfg.max_alt_alleles {
            site_alleles = most_likely_alleles(&likelihoods, &of, all.len(), cfg.max_alt_alleles);
            for l in &likelihoods {
                let mut l = l.over(&site_alleles, &mut w.plans);
                normalize_pl(&mut l.pl);
                fewer.push(l);
            }
            of = samples.iter().filter_map(|s| s.likelihoods).collect();
        }
        let used = if fewer.is_empty() {
            &likelihoods
        } else {
            &fewer
        };
        let alleles: Vec<usize> = site_alleles.iter().map(|&a| all[a]).collect();
        let ref_len = full[0].len();
        let kinds: Vec<AlleleKind> = alleles
            .iter()
            .enumerate()
            .map(|(i, &a)| {
                if i == 0 {
                    AlleleKind::Ref
                } else if full[a] == b"*" {
                    AlleleKind::SpanDel
                } else if full[a].len() == ref_len {
                    AlleleKind::Snp
                } else {
                    AlleleKind::Indel
                }
            })
            .collect();
        let gls: Vec<Vec<f64>> = used
            .iter()
            .map(|l| l.pl.iter().map(|&p| p as f64 / -10.0).collect())
            .collect();
        let distinct: Vec<(usize, &[f64])> = used
            .iter()
            .zip(&gls)
            .map(|(l, g)| (l.ploidy, g.as_slice()))
            .collect();
        let af = genotype::allele_frequency_grouped(&kinds, ref_len, &distinct, &of, cfg.priors);
        if af.qual() < cfg.call_conf {
            return None;
        }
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
        let mut kept: Vec<usize> = vec![0];
        for (a, kind) in self.kinds.iter().enumerate().skip(1) {
            if self.af.log10_p_ref_by_allele[a] + 1e-10 < allele_floor
                && (*kind != AlleleKind::SpanDel || covered)
            {
                kept.push(a);
            }
        }
        if !kept[1..]
            .iter()
            .any(|&a| self.kinds[a] != AlleleKind::SpanDel)
        {
            return None;
        }
        dels.retain(|&(t, _, e)| t == rec.tid && e >= rec.pos);
        let full = alleles(rec);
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

    /// The output line over the `kept` alleles, or `None` when no sample is
    /// called with an alt allele.
    fn write(&self, rec: &Rec, chrom: &str, kept: &[usize], w: &mut Worker) -> Option<Line> {
        let n = kept.len();
        let kept_of_all: Vec<usize> = kept.iter().map(|&a| self.site_alleles[a]).collect();
        let calls: Vec<Call> = self
            .likelihoods
            .iter()
            .map(|l| {
                if n < self.all_alleles {
                    Call::new(l.over(&kept_of_all, &mut w.plans), n)
                } else {
                    Call::new(l.clone(), n)
                }
            })
            .collect();

        // Genotypes.
        let mut ac = vec![0usize; n];
        let mut an = 0usize;
        // GATK getTableFromSamples: FS adds a sample's table only when its total
        // is above 2, SOR when it is above 0.
        let mut sb_fs = [0i64; 4];
        let mut sb_sor = [0i64; 4];
        let mut have_sb = false;
        let (mut qd_depth, mut qd_restricted) = (0i64, 0i64);
        let mut rounded = [0usize; 3];
        let mut soft = [0f64; 3];
        let mut n_diploid = 0usize;
        let mut diploid_calls = false;
        let any_phase = self.samples.iter().any(|s| s.pgt.is_some());
        let mut columns: Vec<u8> = Vec::with_capacity(self.samples.len() * 32);
        for (s, depths) in self
            .samples
            .iter()
            .zip(self.depths.chunks_exact(self.all_alleles))
        {
            if let Some(sb) = s.sb {
                have_sb = true;
                let total: i64 = sb.iter().sum();
                if total > 2 {
                    for (a, b) in sb_fs.iter_mut().zip(sb) {
                        *a += b;
                    }
                }
                if total > 0 {
                    for (a, b) in sb_sor.iter_mut().zip(sb) {
                        *a += b;
                    }
                }
            }
            let call = s.likelihoods.map(|l| &calls[l]);
            let gt = call.and_then(|c| c.genotype.as_deref());
            if let Some(g) = gt {
                an += g.len();
                for &a in g {
                    ac[a] += 1;
                }
                if g.iter().any(|&a| a != 0) {
                    let depth: i64 = kept_of_all.iter().map(|&a| depths[a]).sum();
                    if s.has_ad && depth > 0 {
                        qd_depth += depth;
                        if depth - depths[kept_of_all[0]] > 1 {
                            qd_restricted += depth;
                        }
                    } else if let Some(dp) = s.record_dp.and_then(parse_int) {
                        qd_depth += dp;
                    }
                }
            }
            if let Some(classes) = call.and_then(|c| c.classes.as_ref()) {
                n_diploid += 1;
                diploid_calls |= gt.is_some();
                match classes {
                    None => {
                        rounded[2] += 1;
                        soft[2] += 1.0;
                    }
                    Some(p) => {
                        // GATK skips a class whose probability equals the het one
                        // when rounding (GenotypeUtils.computeDiploidGenotypeCounts).
                        rounded[0] += (p[0] + 0.5).floor() as usize;
                        if p[0] != p[1] {
                            rounded[1] += (p[1] + 0.5).floor() as usize;
                        }
                        if p[2] != p[1] {
                            rounded[2] += (p[2] + 0.5).floor() as usize;
                        }
                        for k in 0..3 {
                            soft[k] += p[k];
                        }
                    }
                }
            }

            // GT with phasing carried over from the input, then the values
            // without trailing missing ones.
            let out = &mut columns;
            out.push(b'\t');
            push_gt(out, gt, s);
            let mut keep = out.len();
            // GATK gives a sample without AD one only when it has reads.
            if s.has_ad || s.dp.and_then(parse_int).unwrap_or(0) > 0 {
                for (i, &a) in kept_of_all.iter().enumerate() {
                    out.push(if i == 0 { b':' } else { b',' });
                    push_int(out, depths[a]);
                }
                keep = out.len();
            } else {
                out.extend_from_slice(b":.");
            }
            let mut value = |out: &mut Vec<u8>, v: Option<&[u8]>| {
                out.push(b':');
                match v {
                    Some(v) => {
                        out.extend_from_slice(v);
                        keep = out.len();
                    }
                    None => out.push(b'.'),
                }
            };
            value(out, s.dp);
            value(out, call.map(|c| c.gq.as_slice()));
            if any_phase {
                value(out, pgt(gt, s));
                value(out, s.pid);
            }
            value(out, call.map(|c| c.pl.as_slice()));
            if any_phase {
                value(out, s.ps);
            }
            out.truncate(keep);
        }

        if ac[1..].iter().all(|&c| c == 0) {
            return None;
        }

        // INFO.
        let mut info: Vec<(&[u8], Option<Vec<u8>>)> = Vec::new();
        let mut push = |k: &'static str, v: String| info.push((k.as_bytes(), Some(v.into_bytes())));
        push("AC", join(ac[1..].iter().map(usize::to_string)));
        push(
            "AF",
            join(
                ac[1..]
                    .iter()
                    .map(|&c| format_vcf_double(c as f64 / an as f64)),
            ),
        );
        push("AN", an.to_string());
        let mle: Vec<usize> = kept[1..]
            .iter()
            .map(|&a| self.af.mle_counts[a - 1])
            .collect();
        push("MLEAC", join(mle.iter().map(usize::to_string)));
        push(
            "MLEAF",
            join(
                mle.iter()
                    .map(|&c| format_vcf_double((c as f64 / an as f64).min(1.0))),
            ),
        );
        if let Some(v) = rec.info(b"RAW_MQandDP") {
            let x: Vec<f64> = v.split(|&b| b == b',').filter_map(parse_float).collect();
            if x.len() == 2 && x[1] > 0.0 {
                push("MQ", java_fixed((x[0] / x[1]).sqrt(), 2));
            }
        }
        if have_sb {
            push("FS", java_fixed(fisher_strand(sb_fs), 3));
            push("SOR", java_fixed(strand_odds_ratio(sb_sor), 3));
        }
        let depth = if qd_restricted > 0 {
            qd_restricted
        } else {
            qd_depth
        };
        let qual = self.af.qual();
        let mut jittered = false;
        if depth > 0 {
            let qd = qual / depth as f64;
            // The random value is drawn when the lines are put in order.
            jittered = qd > MAX_QD;
            push(
                "QD",
                if jittered {
                    String::new()
                } else {
                    format_qd(qd)
                },
            );
        }
        // GATK counts only called samples for this one.
        if diploid_calls {
            let eh = excess_het(rounded[1], rounded[0], rounded[2]);
            push("ExcessHet", java_fixed(eh, 4));
        }
        if n_diploid >= 10 {
            // GATK InbreedingCoeff.calculateIC, including NaN at a fixed site.
            let (r, h, v) = (soft[0], soft[1], soft[2]);
            let p = (2.0 * r + h) / (2.0 * (r + h + v));
            let q = 1.0 - p;
            let f = 1.0 - h / (2.0 * p * q * n_diploid as f64);
            push("InbreedingCoeff", java_signed_fixed(f, 4));
        }
        for (k, v) in rec.info_entries() {
            if !RECOMPUTED_INFO.iter().any(|r| r.as_bytes() == k) {
                info.push((k, v.map(info_value)));
            }
        }
        info.sort_by_key(|x| x.0);

        let full = alleles(rec);
        let out_alleles: Vec<&[u8]> = kept.iter().map(|&a| full[self.alleles[a]]).collect();
        let trim = shared_tail(&out_alleles);
        let mut line: Vec<u8> = Vec::with_capacity(columns.len() + 512);
        line.extend_from_slice(chrom.as_bytes());
        line.push(b'\t');
        push_int(&mut line, rec.pos + 1);
        line.push(b'\t');
        line.extend_from_slice(rec.id());
        line.push(b'\t');
        for (i, a) in out_alleles.iter().enumerate() {
            match i {
                0 => {}
                1 => line.push(b'\t'),
                _ => line.push(b','),
            }
            let trim = if is_bases(a) { trim } else { 0 };
            line.extend_from_slice(&a[..a.len() - trim]);
        }
        line.push(b'\t');
        line.extend_from_slice(format_qual(qual).as_bytes());
        line.extend_from_slice(b"\t.\t");
        if info.is_empty() {
            line.push(b'.');
        }
        let mut jittered_qd = None;
        for (i, (k, v)) in info.iter().enumerate() {
            if i > 0 {
                line.push(b';');
            }
            line.extend_from_slice(k);
            if let Some(v) = v {
                line.push(b'=');
                line.extend_from_slice(v);
            }
            if jittered && *k == b"QD" {
                jittered_qd = Some(line.len());
            }
        }
        line.extend_from_slice(if any_phase {
            b"\tGT:AD:DP:GQ:PGT:PID:PL:PS"
        } else {
            b"\tGT:AD:DP:GQ:PL"
        });
        line.extend_from_slice(&columns);
        line.push(b'\n');
        Some(Line {
            text: line,
            jittered_qd,
            ref_len: (out_alleles[0].len() - trim).max(1) as i64,
        })
    }
}

/// An output line. `jittered_qd` is where a random QD still has to be filled in.
struct Line {
    text: Vec<u8>,
    jittered_qd: Option<usize>,
    /// Length of REF as written.
    ref_len: i64,
}

fn is_bases(allele: &[u8]) -> bool {
    allele != b"*" && allele.first() != Some(&b'<')
}

/// How many last bases all alleles share and can lose, keeping one base each
/// (GATK `reverseTrimAlleles`): an allele that was dropped may have been the
/// reason for them.
fn shared_tail(alleles: &[&[u8]]) -> usize {
    let mut bases = alleles.iter().filter(|a| is_bases(a));
    let Some(first) = bases.next() else { return 0 };
    bases.fold(first.len().saturating_sub(1), |n, a| {
        first
            .iter()
            .rev()
            .zip(a.iter().rev().take(a.len().saturating_sub(1)))
            .take(n)
            .take_while(|(x, y)| x == y)
            .count()
    })
}

/// An INFO value as GATK writes it back: a float is read and formatted anew.
fn info_value(v: &[u8]) -> Vec<u8> {
    match parse_float(v) {
        Some(x) if parse_int(v).is_none() => format_vcf_double(x).into_bytes(),
        _ => v.to_vec(),
    }
}

/// GATK QualByDepth writes String.format("%.2f", QD), not a VCF double.
fn format_qd(qd: f64) -> String {
    java_fixed(qd, 2)
}

/// Hashes PL texts and ploidies (FxHash steps over 8 bytes at a time).
#[derive(Default)]
struct TextHasher(u64);

impl Hasher for TextHasher {
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }
    fn write(&mut self, bytes: &[u8]) {
        for c in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..c.len()].copy_from_slice(c);
            self.write_u64(u64::from_le_bytes(b));
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn write_usize(&mut self, v: usize) {
        self.write_u64(v as u64);
    }
}

fn join(it: impl Iterator<Item = String>) -> String {
    it.collect::<Vec<_>>().join(",")
}

fn normalize_pl(pl: &mut [i64]) {
    let min = pl.iter().copied().min().unwrap_or(0);
    for x in pl {
        *x -= min;
    }
}

/// What a sample's likelihoods say about it, over the output alleles.
struct Call {
    /// `None` for a no-call.
    genotype: Option<Vec<usize>>,
    /// GQ and PL as written.
    gq: Vec<u8>,
    pl: Vec<u8>,
    /// For a diploid sample, its [`het_classes`].
    classes: Option<Option<[f64; 3]>>,
}

impl Call {
    fn new(mut l: Likelihoods, n: usize) -> Self {
        let (genotype, gq) = call_genotype(&l.pl, l.ploidy, n);
        normalize_pl(&mut l.pl);
        let mut text = Vec::with_capacity(l.pl.len() * 4);
        for (i, &x) in l.pl.iter().enumerate() {
            if i > 0 {
                text.push(b',');
            }
            push_int(&mut text, x);
        }
        Self {
            genotype,
            gq: gq.to_string().into_bytes(),
            pl: text,
            classes: (l.ploidy == 2).then(|| het_classes(&l.pl, n)),
        }
    }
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
        let Likelihoods { ploidy, pl } = &likelihoods[l];
        let gts = genotypes(*ploidy, n);
        let best = (0..pl.len()).min_by_key(|&i| pl[i]).unwrap_or(0);
        let mut sorted = pl.clone();
        sorted.sort_unstable();
        if sorted.len() < 2 || sorted[1] == sorted[0] {
            continue;
        }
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

/// Most likely genotype (`None` for a no-call) and its GQ. GATK
/// `makeGenotypeCall` with `USE_PLS_TO_ASSIGN`: the first most likely
/// genotype, with two exceptions that leave a no-call. One is a hom-ref call
/// whose log10 error is above -0.1: GQ 0 (tied with another genotype), and
/// GQ 1 where the subtraction rounds that way, as with PLs 5 and 6 but not 0
/// and 1. The other is likelihoods GATK calls uninformative, whose log10
/// values add up to -0.1 or more: a haploid 1,0 or a diploid 1,0,0. GQ is
/// reported either way.
fn call_genotype(pl: &[i64], ploidy: usize, n: usize) -> (Option<Vec<usize>>, i64) {
    let (mut best, mut second) = (0, i64::MAX);
    for (i, &x) in pl.iter().enumerate().skip(1) {
        if x < pl[best] {
            second = pl[best];
            best = i;
        } else {
            second = second.min(x);
        }
    }
    if second == i64::MAX {
        second = pl[best];
    }
    let gq = (second - pl[best]).min(99);
    let gl = |pl: i64| pl as f64 / -10.0;
    let max = gl(pl[best]);
    let informative = pl.iter().map(|&x| gl(x) - max).sum::<f64>() < -0.1;
    if !informative || (best == 0 && gl(second) - max > -0.1) {
        return (None, gq);
    }
    (Some(genotypes(ploidy, n)[best].clone()), gq)
}

/// GATK GenotypeGVCFs: the new genotype keeps the input's phased flag
/// (GenotypeBuilder copies it) with its alleles in ascending order.
fn push_gt(out: &mut Vec<u8>, gt: Option<&[usize]>, s: &Sample) {
    let sep = if s.phased { b'|' } else { b'/' };
    for i in 0..gt.map_or(s.ploidy, <[usize]>::len) {
        if i > 0 {
            out.push(sep);
        }
        match gt {
            Some(g) => push_int(out, g[i] as i64),
            None => out.push(b'.'),
        }
    }
}

/// PGT, PID and PS pass through unchanged, except that a hom-var call gets
/// PGT "1|1" (cleanupGenotypeAnnotations).
fn pgt<'a>(gt: Option<&[usize]>, s: &Sample<'a>) -> Option<&'a [u8]> {
    let hom_var = gt.is_some_and(|g| g[0] != 0 && g.iter().all(|&a| a == g[0]));
    match s.pgt {
        Some(_) if hom_var => Some(b"1|1"),
        p => p,
    }
}

/// Java `String.format("%.Nf")`: NaN prints as `NaN` and a negative value
/// that rounds to zero keeps its sign.
fn java_signed_fixed(v: f64, prec: usize) -> String {
    if v.is_nan() {
        return "NaN".to_string();
    }
    let s = java_fixed(v.abs(), prec);
    if v.is_sign_negative() {
        format!("-{s}")
    } else {
        s
    }
}

/// Diploid hom-ref / het / hom-var probabilities, as GATK's
/// `computeDiploidGenotypeCounts`. With several alt alleles, `None` means the
/// most likely genotype carries two alt alleles (counted as one hom-var);
/// otherwise the site collapses to the alt allele with the most likely het.
fn het_classes(pl: &[i64], n: usize) -> Option<[f64; 3]> {
    let m = *pl.iter().min()?;
    let w: Vec<f64> = pl
        .iter()
        .map(|&x| jmath::pow(10.0, -((x - m) as f64) / 10.0))
        .collect();
    let s: f64 = w.iter().sum();
    let lik: Vec<f64> = w.iter().map(|x| x / s).collect();
    if n <= 2 {
        return Some([lik[0], lik[1], lik[2]]);
    }
    let mut best = 0;
    for (i, &x) in lik.iter().enumerate() {
        if x > lik[best] {
            best = i;
        }
    }
    let g = &genotypes(2, n)[best];
    if g[0] != 0 && g[1] != 0 {
        return None;
    }
    let (mut het, mut hom) = (1, 2);
    for a in 1..n {
        let h = genotype_index(&[0, a]);
        if lik[h] > lik[het] {
            het = h;
            hom = genotype_index(&[a, a]);
        }
    }
    let t = lik[0] + lik[het] + lik[hom];
    Some([lik[0] / t, lik[het] / t, lik[hom] / t])
}

// ---------------------------------------------------------------------------
// Strand bias.

const MIN_PVALUE: f64 = 1e-320;
const TARGET_TABLE_SIZE: f64 = 200.0;

/// GATK FisherStrand on a (ref fwd, ref rev, alt fwd, alt rev) table.
pub fn fisher_strand(t: [i64; 4]) -> f64 {
    // FisherStrand.normalizeContingencyTable
    let sum: i64 = t.iter().sum();
    let t = if sum as f64 > 2.0 * TARGET_TABLE_SIZE {
        let f = sum as f64 / TARGET_TABLE_SIZE;
        t.map(|x| (x as f64 / f) as i64)
    } else {
        t
    };
    // QualityUtils.phredScaleErrorRate(max(p, MIN_PVALUE))
    let p = fisher_two_sided(t.map(|x| x as i32)).max(MIN_PVALUE);
    let min_log10 = jmath::log10(f64::from_bits(1));
    (-10.0 * jmath::log10(p).max(min_log10)).abs()
}

/// GATK `FisherExactTest.twoSidedPValue` (the R algorithm on commons-math's
/// hypergeometric log probabilities).
fn fisher_two_sided(t: [i32; 4]) -> f64 {
    let [x00, x01, x10, x11] = t;
    let m = x00 + x01;
    let n = x10 + x11;
    let k = x00 + x10;
    let lo = 0.max(k - n);
    let hi = k.min(m);
    if hi + 1 - lo <= 1 {
        return 1.0;
    }
    let logds: Vec<f64> = (lo..=hi)
        .map(|x| cmath::hypergeometric_log_probability(m + n, m, k, x))
        .collect();
    // REL_ERR = 1 - 10e-7
    let threshold = logds[(x00 - lo) as usize] * (1.0 - 10e-7);
    let log10_e = jmath::log10(std::f64::consts::E);
    let log10ds: Vec<f64> = logds
        .iter()
        .filter(|&&d| d <= threshold)
        .map(|&d| d * log10_e)
        .collect();
    let p = jmath::pow(10.0, genotype::log10_sum_log10(&log10ds));
    p.min(1.0)
}

/// GATK StrandOddsRatio.
pub fn strand_odds_ratio(t: [i64; 4]) -> f64 {
    let [a, b, c, d] = t.map(|x| x as f64 + 1.0);
    let ratio = (a * d) / (b * c);
    let sym = ratio + 1.0 / ratio;
    let ref_ratio = a.min(b) / a.max(b);
    let alt_ratio = c.min(d) / c.max(d);
    jmath::ln(sym) + jmath::ln(ref_ratio) - jmath::ln(alt_ratio)
}

// ---------------------------------------------------------------------------
// QD jitter: GATK replaces QD above 35 with a draw from N(30, 3) taken from
// its tool-wide random generator, seeded with 47382911.

const MAX_QD: f64 = 35.0;
const QD_JITTER_MEAN: f64 = 30.0;
const QD_JITTER_SD: f64 = 3.0;
const QD_SEED: i64 = 47382911;

/// `java.util.Random`, enough for `nextGaussian`.
pub struct JavaRandom {
    seed: u64,
    next_next: Option<f64>,
}

impl JavaRandom {
    const MULT: u64 = 0x5DEECE66D;
    const MASK: u64 = (1 << 48) - 1;

    pub fn new(seed: i64) -> Self {
        Self {
            seed: (seed as u64 ^ Self::MULT) & Self::MASK,
            next_next: None,
        }
    }

    fn next(&mut self, bits: u32) -> u64 {
        self.seed = (self.seed.wrapping_mul(Self::MULT).wrapping_add(0xB)) & Self::MASK;
        self.seed >> (48 - bits)
    }

    fn next_double(&mut self) -> f64 {
        let hi = self.next(26);
        let lo = self.next(27);
        ((hi << 27) + lo) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    pub fn next_gaussian(&mut self) -> f64 {
        if let Some(v) = self.next_next.take() {
            return v;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let m = (-2.0 * jmath::strict_log(s) / s).sqrt();
                self.next_next = Some(v2 * m);
                return v1 * m;
            }
        }
    }
}

// ---------------------------------------------------------------------------

fn build_header(reader: &GvcfReader, contigs: &[(String, i64)], command: &str) -> String {
    let mut lines: BTreeSet<String> = BTreeSet::new();
    let mut ids: BTreeSet<String> = BTreeSet::new();
    for m in &reader.meta {
        if m.starts_with("##fileformat")
            || m.starts_with("##contig")
            || m.starts_with("##GVCFBlock")
            || m.starts_with("##source=GenotypeGVCFs")
            || m.starts_with("##gatkrsCommandLine=<ID=GenotypeGVCFs,")
        {
            continue;
        }
        if let Some(rest) = ["##INFO=<", "##FORMAT=<", "##FILTER=<", "##ALT=<"]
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
    let mut ensure = |prefix: &str, line: &str| {
        if ids.insert(prefix.to_string()) {
            lines.insert(line.to_string());
        }
    };
    for (id, line) in [
        (
            "##FILTER=<ID=LowQual",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">",
        ),
        (
            "##FORMAT=<ID=AD",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">",
        ),
        (
            "##FORMAT=<ID=DP",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">",
        ),
        (
            "##FORMAT=<ID=GQ",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
        ),
        (
            "##FORMAT=<ID=GT",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        ),
        (
            "##FORMAT=<ID=RGQ",
            "##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)\">",
        ),
        (
            "##FORMAT=<ID=PL",
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">",
        ),
        (
            "##INFO=<ID=AC",
            "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
        ),
        (
            "##INFO=<ID=AF",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
        ),
        (
            "##INFO=<ID=AN",
            "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
        ),
        (
            "##INFO=<ID=DP",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
        ),
        (
            "##INFO=<ID=ExcessHet",
            "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">",
        ),
        (
            "##INFO=<ID=FS",
            "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
        ),
        (
            "##INFO=<ID=InbreedingCoeff",
            "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">",
        ),
        (
            "##INFO=<ID=MLEAC",
            "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">",
        ),
        (
            "##INFO=<ID=MLEAF",
            "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">",
        ),
        (
            "##INFO=<ID=MQ",
            "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
        ),
        (
            "##INFO=<ID=QD",
            "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
        ),
        (
            "##INFO=<ID=SOR",
            "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
        ),
    ] {
        ensure(id, line);
    }
    lines.insert(format!(
        "##gatkrsCommandLine=<ID=GenotypeGVCFs,CommandLine=\"{}\">",
        command.replace('"', "'")
    ));
    lines.insert("##source=GenotypeGVCFs".to_string());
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
    for s in &reader.samples {
        h.push('\t');
        h.push_str(s);
    }
    h.push('\n');
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_random_matches_gatk_qd_draws() {
        // The first two QD values GATK 4.7 wrote for high-QD sites in the
        // simulated cohort: 25.36 and 28.73.
        let mut r = JavaRandom::new(QD_SEED);
        let a = r.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
        let b = r.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
        assert_eq!(format_vcf_double(a), "25.36");
        assert_eq!(format_vcf_double(b), "28.73");
    }

    #[test]
    fn strand_bias_tables() {
        assert_eq!(java_fixed(fisher_strand([0, 0, 15, 16]), 3), "0.000");
        // GATK 4.7 at a simulated site: FS from the tables with more than two
        // reads ([11,16,22,19]), SOR from every non-empty one ([11,16,24,19]).
        assert_eq!(java_fixed(fisher_strand([11, 16, 22, 19]), 3), "4.805");
        assert_eq!(java_fixed(strand_odds_ratio([11, 16, 24, 19]), 3), "0.723");
        // Balanced table: no evidence of bias.
        assert_eq!(java_fixed(fisher_strand([10, 10, 10, 10]), 3), "0.000");
    }

    #[test]
    fn shared_tails_leave_one_base() {
        let n = |v: &[&str]| shared_tail(&v.iter().map(|a| a.as_bytes()).collect::<Vec<_>>());
        assert_eq!(n(&["TTGGCTA", "TGTAGATCTGGCTA"]), 6);
        assert_eq!(n(&["TTGGCTA", "T", "TGTAGATCTGGCTA"]), 0);
        assert_eq!(n(&["ACC", "CCC", "*"]), 2);
        assert_eq!(n(&["AC", "AG"]), 0);
        assert_eq!(n(&["A", "*"]), 0);
    }

    #[test]
    fn genotype_calls_and_no_calls() {
        assert_eq!(call_genotype(&[0, 0, 0], 2, 2), (None, 0));
        // -0.6 + 0.5 is just above -0.1 in floating point.
        assert_eq!(call_genotype(&[0, 1, 20], 2, 2), (Some(vec![0, 0]), 1));
        assert_eq!(call_genotype(&[5, 6, 25], 2, 2), (None, 1));
        // What GATK 4.7 wrote for these PLs.
        assert_eq!(call_genotype(&[1, 0], 1, 2), (None, 1));
        assert_eq!(call_genotype(&[2, 0], 1, 2), (Some(vec![1]), 2));
        assert_eq!(call_genotype(&[1, 0, 0], 2, 2), (None, 0));
        assert_eq!(call_genotype(&[1, 0, 1], 2, 2), (Some(vec![0, 1]), 1));
        assert_eq!(
            call_genotype(&[0, 0, 19, 59, 115, 214, 1236], 6, 2),
            (None, 0)
        );
        assert_eq!(
            call_genotype(&[379, 22, 0, 0, 15, 57, 631], 6, 2),
            (Some(vec![0, 0, 0, 0, 1, 1]), 0)
        );
        assert_eq!(call_genotype(&[30, 0, 200], 2, 2), (Some(vec![0, 1]), 30));
        assert_eq!(call_genotype(&[1000, 200, 0], 2, 2), (Some(vec![1, 1]), 99));
    }
}

/// Whole runs on small inputs, against what GATK 4.7 wrote for them.
#[cfg(test)]
mod run_tests {
    use super::super::combine::{self, CombineConfig};
    use super::*;

    const HEAD: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n";

    struct Dir(PathBuf);

    impl Dir {
        fn new(name: &str) -> Self {
            let d = std::env::temp_dir().join(format!("gatkrs-{}-{name}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            let bases = "ACGT".repeat(500);
            std::fs::write(d.join("ref.fa"), format!(">c1\n{bases}\n>c2\n{bases}\n")).unwrap();
            std::fs::write(
                d.join("ref.fa.fai"),
                "c1\t2000\t4\t2000\t2001\nc2\t2000\t2009\t2000\t2001\n",
            )
            .unwrap();
            Self(d)
        }
        fn write(&self, name: &str, samples: &str, records: &str) -> PathBuf {
            let p = self.0.join(name);
            let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
            std::fs::write(&p, format!("{HEAD}{columns}\t{samples}\n{records}")).unwrap();
            p
        }
        /// The records of a written file.
        fn records(&self, name: &str) -> Vec<String> {
            let f = std::fs::File::open(self.0.join(name)).unwrap();
            let mut text = String::new();
            let read: &mut dyn std::io::Read = if name.ends_with(".gz") {
                &mut flate2::read::MultiGzDecoder::new(f)
            } else {
                &mut { f }
            };
            read.read_to_string(&mut text).unwrap();
            let records = text.lines().filter(|l| !l.starts_with('#'));
            records.map(str::to_string).collect()
        }
        fn combine(
            &self,
            inputs: &[PathBuf],
            output: &str,
            threads: usize,
            intervals: Option<Vec<(usize, i64, i64)>>,
        ) -> Vec<String> {
            let cfg = CombineConfig {
                reference: self.0.join("ref.fa"),
                inputs: inputs.to_vec(),
                output: self.0.join(output),
                intervals,
                threads,
            };
            combine::run(&cfg, "CombineGVCFs").unwrap();
            self.records(output)
        }
        fn genotype(&self, input: PathBuf, call_conf: f64, threads: usize) -> Vec<String> {
            let cfg = JointConfig {
                reference: self.0.join("ref.fa"),
                input,
                output: self.0.join("joint.vcf"),
                intervals: None,
                call_conf,
                max_alt_alleles: 6,
                priors: AfPriors::default(),
                threads,
            };
            run(&cfg, "GenotypeGVCFs").unwrap();
            self.records("joint.vcf")
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn samples_without_reads_keep_only_a_no_call() {
        let d = Dir::new("empty");
        let format = "GT:AD:DP:GQ:MIN_DP:PL:SB";
        // A caller, a sample without reads, a block that reaches depth 0, a block with reads.
        let samples = [
            "./.:0,20,0:20:60:.:700,60,0,700,60,700:0,0,10,10",
            "./.:.:0:0:0:0,0,0,0,0,0",
            "./.:.:1:0:0:0,0,0,0,0,0",
            "./.:.:12:36:11:0,36,451,36,451,451",
        ]
        .join("\t");
        let site = |pos: usize, info: &str| {
            format!("c1\t{pos}\t.\tA\tC,<NON_REF>\t.\t.\t{info}\t{format}\t{samples}\n")
        };
        // The second site has no INFO DP, which GATK passes over.
        let records = site(101, "DP=33") + &site(105, ".");
        let p = d.write("in.g.vcf", "S1\tS2\tS3\tS4", &records);
        let out = d.genotype(p, 30.0, 1);
        assert_eq!(out.len(), 1);
        let f: Vec<&str> = out[0].split('\t').collect();
        assert_eq!(f[1], "101");
        assert_eq!(
            f[8..],
            [
                "GT:AD:DP:GQ:PL",
                "1/1:0,20:20:60:700,60,0",
                "./.",
                "./.:.:0:0:0,0,0",
                "0/0:11,0:11:36:0,36,451"
            ]
        );
        assert!(!f[7].contains("InbreedingCoeff"));
    }

    #[test]
    #[should_panic(expected = "END before POS")]
    fn a_block_that_ends_before_it_starts_is_an_error() {
        // CombineGVCFs can write one, as GATK does, and GATK stops at it here.
        let d = Dir::new("end");
        let p = d.write(
            "in.g.vcf",
            "S1",
            "c1\t101\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:DP\t./.:9\n",
        );
        d.genotype(p, 30.0, 1);
    }

    #[test]
    fn dropping_an_allele_trims_the_rest() {
        let d = Dir::new("trim");
        // Nobody carries the deletion, so REF no longer needs its bases.
        let p = d.write(
            "in.g.vcf",
            "S1",
            "c1\t101\t.\tACGT\tA,CCGT,<NON_REF>\t.\t.\tDP=20;ReadPosRankSum=-0.545\t\
             GT:AD:DP:GQ:PL:SB\t./.:0,0,20,0:20:60:\
             700,690,680,60,60,0,700,690,60,700:0,0,10,10\n",
        );
        let out = d.genotype(p, 30.0, 1);
        let f: Vec<&str> = out[0].split('\t').collect();
        assert_eq!((f[1], f[3], f[4]), ("101", "A", "C"));
        // GATK formats the float anew.
        assert!(f[7].contains("ReadPosRankSum=-5.450e-01"), "{}", f[7]);
    }

    /// Three overlapping samples, one of them covering only a part.
    fn cohort(d: &Dir) -> Vec<PathBuf> {
        let mut inputs = Vec::new();
        for (s, first, ploidy) in [(0usize, 1usize, "0/0"), (1, 301, "0/0"), (2, 1, "0/0/0/0")] {
            let pls = |v: usize| {
                let n = if s == 2 { 5 } else { 3 };
                let pl: Vec<String> = (0..n).map(|i| (i * v).to_string()).collect();
                pl.join(",")
            };
            let mut records = String::new();
            for c in ["c1", "c2"] {
                let mut p = first;
                while p < 1900 {
                    let end = p + 6 + (p * (s + 3)) % 17;
                    let b = b"ACGT"[(p - 1) % 4] as char;
                    records.push_str(&format!(
                        "{c}\t{p}\t.\t{b}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t\
                         {ploidy}:9:{}:8:{}\n",
                        9 + s,
                        pls(9 + s)
                    ));
                    p = end + 1;
                }
            }
            inputs.push(d.write(&format!("S{s}.g.vcf"), &format!("S{s}"), &records));
        }
        inputs
    }

    #[test]
    fn threads_and_intervals_do_not_change_the_merge() {
        let d = Dir::new("threads");
        let inputs = cohort(&d);
        let one = d.combine(&inputs, "one.g.vcf.gz", 1, None);
        assert_eq!(one, d.combine(&inputs, "four.g.vcf.gz", 4, None));
        assert_eq!(one, d.combine(&inputs, "plain.g.vcf", 3, None));
        // A sample without a record takes the highest ploidy at the site.
        assert!(one[0].contains("\t./././.\t"), "{}", one[0]);

        // From an indexed file, an interval gives the same records as from
        // the start of the file. As in GATK, the first is not cut at the interval.
        let whole = vec![d.0.join("one.g.vcf.gz")];
        let at = |r: &String| -> (String, i64) {
            let f: Vec<&str> = r.split('\t').take(2).collect();
            (f[0].to_string(), f[1].parse().unwrap())
        };
        let iv = vec![(0, 501, 700), (1, 99, 150), (1, 140, 160)];
        let part = d.combine(&whole, "part.g.vcf", 1, Some(iv.clone()));
        let plain = d.combine(&[d.0.join("plain.g.vcf")], "part2.g.vcf", 1, Some(iv));
        assert_eq!(part, plain);
        let first = one.iter().rfind(|r| at(r) <= ("c1".to_string(), 502));
        assert_eq!(Some(&part[0]), first);
        assert_ne!(at(&part[0]).1, 502);
        let inside: Vec<&String> = one
            .iter()
            .filter(|r| {
                let (c, p) = at(r);
                (c == "c1" && (502..=680).contains(&p)) || (c == "c2" && (100..=140).contains(&p))
            })
            .collect();
        assert!(inside.len() > 10 && inside.iter().skip(1).all(|r| part.contains(r)));
    }
}
