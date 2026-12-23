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
    self, AfPriors, AlleleKind, allele_counts, excess_het, genotype_index, genotypes,
};
use super::gvcf::{GvcfReader, NON_REF, Rec, gt_ploidy};
use super::io::{Error, Reference};
use super::jmath;
use super::vcfout::{VcfWriter, format_qual};
use std::collections::BTreeSet;
use std::path::PathBuf;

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
    let mut reader = GvcfReader::open(&cfg.input, &reference)?;
    let contigs: Vec<(String, i64)> = reference
        .contigs
        .iter()
        .map(|c| (c.name.clone(), c.len))
        .collect();
    let header = build_header(&reader, &contigs, command);
    let mut out = VcfWriter::create(&cfg.output, &header, &contigs)?;
    let mut rng = JavaRandom::new(QD_SEED);
    let mut dels: Vec<(usize, i64, i64)> = Vec::new();
    while let Some(rec) = reader.next_rec()? {
        // As GATK: a record is genotyped when its REF span overlaps an interval.
        let rec_end = rec.pos + rec.ref_allele.len().max(1) as i64;
        if let Some(iv) = &cfg.intervals
            && !iv
                .iter()
                .any(|&(t, s, e)| t == rec.tid && rec.pos < e && rec_end > s)
        {
            continue;
        }
        if let Some(line) = genotype_record(&rec, &contigs[rec.tid].0, cfg, &mut rng, &mut dels) {
            let len = rec.ref_allele.len().max(1) as i64;
            out.record(rec.tid, rec.pos, rec.pos + len, &line)?;
        }
    }
    out.finish()
}

/// One sample's values at a site, over the site's alleles (no `<NON_REF>`).
struct SampleIn {
    ploidy: usize,
    phased: bool,
    /// PLs over the site's alleles, if the sample has them.
    pl: Option<Vec<i64>>,
    ad: Vec<i64>,
    dp: Option<String>,
    sb: Option<[i64; 4]>,
    pgt: Option<String>,
    pid: Option<String>,
    ps: Option<String>,
}

fn genotype_record(
    rec: &Rec,
    chrom: &str,
    cfg: &JointConfig,
    rng: &mut JavaRandom,
    dels: &mut Vec<(usize, i64, i64)>,
) -> Option<String> {
    let full = rec.alleles();
    let nr = full.iter().position(|a| a.as_slice() == NON_REF);
    let site: Vec<usize> = (0..full.len()).filter(|&i| Some(i) != nr).collect();
    if !site.iter().skip(1).any(|&i| full[i].as_slice() != b"*") {
        return None;
    }
    // Per-sample inputs restricted to the site alleles.
    let samples: Vec<SampleIn> = (0..rec.samples.len())
        .map(|s| sample_in(rec, s, &full, &site))
        .collect();

    let mut alleles: Vec<usize> = (0..site.len()).collect();
    if alleles.len() - 1 > cfg.max_alt_alleles {
        alleles = most_likely_alleles(&samples, site.len(), cfg.max_alt_alleles);
    }
    let samples: Vec<SampleIn> = if alleles.len() < site.len() {
        samples
            .into_iter()
            .map(|s| subset_sample(s, site.len(), &alleles))
            .collect()
    } else {
        samples
    };
    let site: Vec<usize> = alleles.iter().map(|&a| site[a]).collect();
    let ref_len = full[0].len();
    let kinds: Vec<AlleleKind> = site
        .iter()
        .enumerate()
        .map(|(i, &a)| {
            if i == 0 {
                AlleleKind::Ref
            } else if full[a].as_slice() == b"*" {
                AlleleKind::SpanDel
            } else if full[a].len() == ref_len {
                AlleleKind::Snp
            } else {
                AlleleKind::Indel
            }
        })
        .collect();
    let gls: Vec<(usize, Vec<f64>)> = samples
        .iter()
        .filter_map(|s| {
            s.pl.as_ref()
                .map(|pl| (s.ploidy, pl.iter().map(|&p| p as f64 / -10.0).collect()))
        })
        .collect();
    if gls.is_empty() {
        return None;
    }
    let refs: Vec<(usize, &[f64])> = gls.iter().map(|(p, g)| (*p, g.as_slice())).collect();
    let af = genotype::allele_frequency(&kinds, ref_len, &refs, cfg.priors);
    let qual = af.qual();
    if qual < cfg.call_conf {
        return None;
    }
    // GATK calculateOutputAlleleSubset: an alt allele is kept when its own
    // posterior passes -stand-call-conf; a spanning deletion only where an
    // emitted upstream deletion covers this position.
    let allele_floor = -cfg.call_conf / 10.0;
    let covered = dels
        .iter()
        .any(|&(t, s, e)| t == rec.tid && s < rec.pos && rec.pos <= e);
    let mut kept: Vec<usize> = vec![0];
    for (a, kind) in kinds.iter().enumerate().skip(1) {
        if af.log10_p_ref_by_allele[a] + 1e-10 < allele_floor
            && (*kind != AlleleKind::SpanDel || covered)
        {
            kept.push(a);
        }
    }
    if !kept
        .iter()
        .skip(1)
        .any(|&a| kinds[a] != AlleleKind::SpanDel)
    {
        return None;
    }
    dels.retain(|&(t, _, e)| t == rec.tid && e >= rec.pos);
    for &a in &kept[1..] {
        let alt_len = full[site[a]].len();
        if kinds[a] != AlleleKind::SpanDel && ref_len > alt_len {
            dels.push((rec.tid, rec.pos, rec.pos + (ref_len - alt_len) as i64));
        }
    }
    let samples: Vec<SampleIn> = if kept.len() < site.len() {
        samples
            .into_iter()
            .map(|s| subset_sample(s, site.len(), &kept))
            .collect()
    } else {
        samples
    };
    let out_alleles: Vec<&[u8]> = kept.iter().map(|&a| full[site[a]].as_slice()).collect();
    let n = out_alleles.len();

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
    let any_phase = samples.iter().any(|s| s.pgt.is_some());
    let mut cols: Vec<String> = Vec::with_capacity(samples.len());
    for s in &samples {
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
        let call = s.pl.as_ref().and_then(|pl| call_genotype(pl, s.ploidy, n));
        let (gt, gq) = match &call {
            Some((g, q)) => (g.clone(), Some(*q)),
            None => (None, None),
        };
        if let Some(g) = &gt {
            an += g.len();
            for &a in g {
                ac[a] += 1;
            }
            if g.iter().any(|&a| a != 0) {
                let depth: i64 = s.ad.iter().sum();
                if depth > 0 {
                    qd_depth += depth;
                    if depth - s.ad[0] > 1 {
                        qd_restricted += depth;
                    }
                } else if let Some(dp) = s.dp.as_deref().and_then(|d| d.parse::<i64>().ok()) {
                    qd_depth += dp;
                }
            }
        }
        if s.ploidy == 2
            && let Some(pl) = &s.pl
        {
            n_diploid += 1;
            match het_classes(pl, n) {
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
        // GT with phasing carried over from the input.
        let (gt_s, pgt) = format_gt(gt.as_deref(), s);
        let mut vals: Vec<String> = vec![
            gt_s,
            s.ad.iter()
                .map(i64::to_string)
                .collect::<Vec<_>>()
                .join(","),
            s.dp.clone().unwrap_or_else(|| ".".into()),
            gq.map_or_else(|| ".".into(), |q| q.to_string()),
        ];
        if any_phase {
            vals.push(pgt.unwrap_or_else(|| ".".into()));
            vals.push(s.pid.clone().unwrap_or_else(|| ".".into()));
        }
        vals.push(match &s.pl {
            Some(pl) => pl.iter().map(i64::to_string).collect::<Vec<_>>().join(","),
            None => ".".into(),
        });
        if any_phase {
            vals.push(s.ps.clone().unwrap_or_else(|| ".".into()));
        }
        while vals.len() > 1 && vals.last().is_some_and(|v| v == ".") {
            vals.pop();
        }
        cols.push(vals.join(":"));
    }

    // INFO.
    let mut info: Vec<(String, String)> = Vec::new();
    let mut push = |k: &str, v: String| info.push((k.to_string(), format!("{k}={v}")));
    if an > 0 {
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
        let mle: Vec<usize> = kept[1..].iter().map(|&a| af.mle_counts[a - 1]).collect();
        push("MLEAC", join(mle.iter().map(usize::to_string)));
        push(
            "MLEAF",
            join(
                mle.iter()
                    .map(|&c| format_vcf_double((c as f64 / an as f64).min(1.0))),
            ),
        );
    }
    if let Some(v) = rec.info("RAW_MQandDP") {
        let x: Vec<f64> = v.split(',').filter_map(|t| t.parse().ok()).collect();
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
    if depth > 0 {
        let mut qd = qual / depth as f64;
        if qd > MAX_QD {
            qd = rng.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
        }
        // GATK QualByDepth writes String.format("%.2f", QD), not a VCF double.
        push("QD", java_fixed(qd, 2));
    }
    if n_diploid > 0 {
        let eh = excess_het(rounded[1], rounded[0], rounded[2]);
        push("ExcessHet", java_fixed(eh, 4));
    }
    if samples.len() >= 10 && n_diploid > 0 {
        // GATK InbreedingCoeff.calculateIC, including NaN at a fixed site.
        let (r, h, v) = (soft[0], soft[1], soft[2]);
        let p = (2.0 * r + h) / (2.0 * (r + h + v));
        let q = 1.0 - p;
        let f = 1.0 - h / (2.0 * p * q * n_diploid as f64);
        push("InbreedingCoeff", java_signed_fixed(f, 4));
    }
    for (k, v) in &rec.info {
        if RECOMPUTED_INFO.contains(&k.as_str()) {
            continue;
        }
        let s = match v {
            Some(v) => format!("{k}={v}"),
            None => k.clone(),
        };
        info.push((k.clone(), s));
    }
    info.sort_by(|a, b| a.0.cmp(&b.0));
    let info_s = if info.is_empty() {
        ".".into()
    } else {
        info.into_iter().map(|x| x.1).collect::<Vec<_>>().join(";")
    };
    let fmt = if any_phase {
        "GT:AD:DP:GQ:PGT:PID:PL:PS"
    } else {
        "GT:AD:DP:GQ:PL"
    };
    let alt: Vec<String> = out_alleles[1..]
        .iter()
        .map(|a| String::from_utf8_lossy(a).into_owned())
        .collect();
    let mut line = format!(
        "{chrom}\t{}\t{}\t{}\t{}\t{}\t.\t{info_s}\t{fmt}",
        rec.pos + 1,
        rec.id,
        String::from_utf8_lossy(out_alleles[0]),
        alt.join(","),
        format_qual(qual),
    );
    for c in cols {
        line.push('\t');
        line.push_str(&c);
    }
    line.push('\n');
    Some(line)
}

fn join(it: impl Iterator<Item = String>) -> String {
    it.collect::<Vec<_>>().join(",")
}

fn sample_in(rec: &Rec, s: usize, full: &[Vec<u8>], site: &[usize]) -> SampleIn {
    let gt = rec.fmt(s, "GT");
    let pl_full: Option<Vec<i64>> = rec
        .fmt(s, "PL")
        .map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect());
    let ploidy = gt
        .map(gt_ploidy)
        .or_else(|| {
            pl_full.as_ref().and_then(|pl| {
                (1..=20).find(|&p| genotype::genotype_count(p, full.len()) == pl.len())
            })
        })
        .unwrap_or(2);
    let pl = pl_full.and_then(|pl| {
        let out: Option<Vec<i64>> = genotypes(ploidy, site.len())
            .iter()
            .map(|g| {
                let mut f: Vec<usize> = g.iter().map(|&a| site[a]).collect();
                f.sort_unstable();
                pl.get(genotype_index(&f)).copied()
            })
            .collect();
        out.map(normalize_pl)
    });
    let ad_full: Option<Vec<i64>> = rec
        .fmt(s, "AD")
        .filter(|v| *v != ".")
        .map(|v| v.split(',').map(|x| x.parse().unwrap_or(0)).collect());
    let (ad, dp) = match ad_full {
        Some(ad) => (
            site.iter()
                .map(|&a| ad.get(a).copied().unwrap_or(0))
                .collect(),
            rec.fmt(s, "DP").filter(|v| *v != ".").map(str::to_string),
        ),
        None => {
            // Reference block: the block's minimum depth all supports REF.
            let dp = rec
                .fmt(s, "MIN_DP")
                .filter(|v| *v != ".")
                .or_else(|| rec.fmt(s, "DP").filter(|v| *v != "."));
            let d = dp.and_then(|v| v.parse::<i64>().ok()).unwrap_or(0);
            let mut ad = vec![0; site.len()];
            ad[0] = d;
            (ad, dp.map(str::to_string))
        }
    };
    let sb = rec.fmt(s, "SB").and_then(|v| {
        let x: Vec<i64> = v.split(',').filter_map(|t| t.parse().ok()).collect();
        (x.len() == 4).then(|| [x[0], x[1], x[2], x[3]])
    });
    let get = |k: &str| rec.fmt(s, k).filter(|v| *v != ".").map(str::to_string);
    SampleIn {
        ploidy,
        phased: gt.is_some_and(|g| g.contains('|')),
        pl,
        ad,
        dp,
        sb,
        pgt: get("PGT"),
        pid: get("PID"),
        ps: get("PS"),
    }
}

fn normalize_pl(mut pl: Vec<i64>) -> Vec<i64> {
    if let Some(&m) = pl.iter().min() {
        for x in &mut pl {
            *x -= m;
        }
    }
    pl
}

/// Restrict a sample to the alleles `keep` (indices into `n` current alleles).
fn subset_sample(mut s: SampleIn, n: usize, keep: &[usize]) -> SampleIn {
    if let Some(pl) = &s.pl {
        let out: Vec<i64> = genotypes(s.ploidy, keep.len())
            .iter()
            .map(|g| {
                let mut f: Vec<usize> = g.iter().map(|&a| keep[a]).collect();
                f.sort_unstable();
                pl[genotype_index(&f)]
            })
            .collect();
        debug_assert!(genotype::genotype_count(s.ploidy, n) == pl.len());
        s.pl = Some(normalize_pl(out));
    }
    s.ad = keep.iter().map(|&a| s.ad[a]).collect();
    s
}

/// Keep the reference and the `max` alternate alleles with the most
/// likelihood support (GATK AlleleSubsettingUtils.calculateMostLikelyAlleles).
fn most_likely_alleles(samples: &[SampleIn], n: usize, max: usize) -> Vec<usize> {
    let mut sums = vec![0f64; n];
    for s in samples {
        let Some(pl) = &s.pl else { continue };
        let gts = genotypes(s.ploidy, n);
        let best = (0..pl.len()).min_by_key(|&i| pl[i]).unwrap_or(0);
        let mut sorted = pl.clone();
        sorted.sort_unstable();
        if sorted.len() < 2 || sorted[1] == sorted[0] {
            continue;
        }
        let diff = (pl[0] - pl[best]) as f64 / 10.0;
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

/// Most likely genotype and its GQ, or None for a no-call (all PLs equal).
/// GATK `makeGenotypeCall` with `USE_PLS_TO_ASSIGN`: the first most likely
/// genotype, except that a hom-ref call with GQ 0 (tied with another
/// genotype) is left as a no-call. GQ is reported either way.
fn call_genotype(pl: &[i64], ploidy: usize, n: usize) -> Option<(Option<Vec<usize>>, i64)> {
    let best = (0..pl.len()).min_by_key(|&i| pl[i])?;
    let second = pl
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != best)
        .map(|(_, &x)| x)
        .min()
        .unwrap_or(pl[best]);
    let gq = (second - pl[best]).min(99);
    if best == 0 && gq == 0 {
        return Some((None, 0));
    }
    Some((Some(genotypes(ploidy, n)[best].clone()), gq))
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

/// GATK GenotypeGVCFs: the new genotype keeps the input's phased flag
/// (GenotypeBuilder copies it) with its alleles in ascending order; PGT,
/// PID and PS pass through unchanged, except that a hom-var call gets PGT
/// "1|1" (cleanupGenotypeAnnotations).
fn format_gt(gt: Option<&[usize]>, s: &SampleIn) -> (String, Option<String>) {
    let sep = if s.phased { "|" } else { "/" };
    let Some(g) = gt else {
        return (vec!["."; s.ploidy].join(sep), s.pgt.clone());
    };
    let mut g = g.to_vec();
    g.sort_unstable();
    let call = g.iter().map(usize::to_string).collect::<Vec<_>>().join(sep);
    let hom_var = g[0] != 0 && g.iter().all(|&a| a == g[0]);
    let pgt = if hom_var && s.pgt.is_some() {
        Some("1|1".to_string())
    } else {
        s.pgt.clone()
    };
    (call, pgt)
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
    fn genotype_calls_and_no_calls() {
        assert_eq!(call_genotype(&[0, 0, 0], 2, 2), Some((None, 0)));
        assert_eq!(
            call_genotype(&[0, 0, 19, 59, 115, 214, 1236], 6, 2),
            Some((None, 0))
        );
        assert_eq!(
            call_genotype(&[379, 22, 0, 0, 15, 57, 631], 6, 2),
            Some((Some(vec![0, 0, 0, 0, 1, 1]), 0))
        );
        assert_eq!(
            call_genotype(&[30, 0, 200], 2, 2),
            Some((Some(vec![0, 1]), 30))
        );
        assert_eq!(
            call_genotype(&[1000, 200, 0], 2, 2),
            Some((Some(vec![1, 1]), 99))
        );
    }
}
