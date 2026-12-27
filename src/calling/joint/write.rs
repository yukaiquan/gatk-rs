//! The output line of a site: genotypes, INFO and trimmed alleles.
use super::samples::{Likelihoods, Sample, normalize_pl};
use super::strand::{fisher_strand, strand_odds_ratio};
use super::{Site, Worker};
use crate::calling::genotype::{excess_het, genotype_index, genotypes};
use crate::calling::gvcf::{Rec, parse_float, parse_int, push_int};
use crate::calling::jmath;
use crate::calling::number::{format_vcf_double, java_fixed};
use crate::calling::vcfout::format_qual;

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

// QD jitter: GATK replaces a QD of 35 or more with a draw from N(30, 3) taken from
// its tool-wide random generator, seeded with 47382911.

pub(super) const MAX_QD: f64 = 35.0;

/// GATK `QualByDepth.fixTooHighQD` keeps a QD only below the limit.
fn needs_jitter(qd: f64) -> bool {
    qd >= MAX_QD
}

pub(super) const QD_JITTER_MEAN: f64 = 30.0;

pub(super) const QD_JITTER_SD: f64 = 3.0;

impl Site<'_> {
    /// The output line over the `kept` alleles, or `None` when no sample is
    /// called with an alt allele.
    pub(super) fn write(
        &self,
        rec: &Rec,
        chrom: &str,
        kept: &[usize],
        w: &mut Worker,
    ) -> Option<Line> {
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
        let mut tally = Tally::new(n);
        let any_phase = self.samples.iter().any(|s| s.pgt.is_some());
        let mut columns: Vec<u8> = Vec::with_capacity(self.samples.len() * 32);
        let depths = self.depths.chunks_exact(self.all_alleles);
        for (s, depths) in self.samples.iter().zip(depths) {
            let call = s.likelihoods.map(|l| &calls[l]);
            tally.add(s, call, depths, &kept_of_all);
            push_sample(&mut columns, s, call, depths, &kept_of_all, any_phase);
        }
        if tally.ac[1..].iter().all(|&c| c == 0) {
            return None;
        }
        let mle: Vec<usize> = kept[1..]
            .iter()
            .map(|&a| self.af.mle_counts[a - 1])
            .collect();
        let qual = self.af.qual();
        let (info, jittered) = tally.info(rec, &mle, qual);

        let full = super::alleles(rec);
        let alleles: Vec<&[u8]> = kept.iter().map(|&a| full[self.alleles[a]]).collect();
        let trim = shared_tail(&alleles);
        let mut line: Vec<u8> = Vec::with_capacity(columns.len() + 512);
        line.extend_from_slice(chrom.as_bytes());
        line.push(b'\t');
        push_int(&mut line, rec.pos + 1);
        line.push(b'\t');
        line.extend_from_slice(rec.id());
        line.push(b'\t');
        for (i, a) in alleles.iter().enumerate() {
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
        let qd_end = push_info(&mut line, &info);
        line.extend_from_slice(if any_phase {
            b"\tGT:AD:DP:GQ:PGT:PID:PL:PS"
        } else {
            b"\tGT:AD:DP:GQ:PL"
        });
        line.extend_from_slice(&columns);
        line.push(b'\n');
        Some(Line {
            text: line,
            jittered_qd: qd_end.filter(|_| jittered),
            ref_len: (alleles[0].len() - trim).max(1) as i64,
        })
    }
}

type Info<'a> = Vec<(&'a [u8], Option<Vec<u8>>)>;

/// Append the INFO column and return where the value of QD ends.
fn push_info(line: &mut Vec<u8>, info: &Info) -> Option<usize> {
    let mut qd_end = None;
    for (i, (k, v)) in info.iter().enumerate() {
        if i > 0 {
            line.push(b';');
        }
        line.extend_from_slice(k);
        if let Some(v) = v {
            line.push(b'=');
            line.extend_from_slice(v);
        }
        if *k == b"QD" {
            qd_end = Some(line.len());
        }
    }
    qd_end
}

/// Append a sample's column: GT with phasing carried over from the input, then the
/// values without trailing missing ones.
fn push_sample(
    out: &mut Vec<u8>,
    s: &Sample,
    call: Option<&Call>,
    depths: &[i64],
    kept: &[usize],
    any_phase: bool,
) {
    let gt = call.and_then(|c| c.genotype.as_deref());
    out.push(b'\t');
    push_gt(out, gt, s);
    let mut keep = out.len();
    // GATK gives a sample without AD one only when it has reads.
    if s.has_ad || s.dp.and_then(parse_int).unwrap_or(0) > 0 {
        for (i, &a) in kept.iter().enumerate() {
            out.push(if i == 0 { b':' } else { b',' });
            push_int(out, depths[a]);
        }
        keep = out.len();
    } else {
        out.extend_from_slice(b":.");
    }
    let mut value = |v: Option<&[u8]>| {
        out.push(b':');
        match v {
            Some(v) => {
                out.extend_from_slice(v);
                keep = out.len();
            }
            None => out.push(b'.'),
        }
    };
    value(s.dp);
    value(call.map(|c| c.gq.as_slice()));
    if any_phase {
        value(pgt(gt, s));
        value(s.pid);
    }
    value(call.map(|c| c.pl.as_slice()));
    if any_phase {
        value(s.ps);
    }
    out.truncate(keep);
}

/// What the samples of a site add up to for the INFO column.
struct Tally {
    /// Called alleles, REF included.
    ac: Vec<usize>,
    an: usize,
    /// GATK getTableFromSamples: FS adds a sample's table only when its total
    /// is above 2, SOR when it is above 0. `None` without any SB.
    strand: Option<[[i64; 4]; 2]>,
    /// Depth of the samples called with an alt allele: all of them, and those
    /// with more than one read that is not REF.
    alt_depth: i64,
    supported_depth: i64,
    /// Hom-ref, het and hom-var counts of the diploid samples, from their
    /// likelihoods: rounded per sample, and as they are.
    rounded: [usize; 3],
    soft: [f64; 3],
    diploid: usize,
    diploid_calls: bool,
}

impl Tally {
    fn new(alleles: usize) -> Self {
        Self {
            ac: vec![0; alleles],
            an: 0,
            strand: None,
            alt_depth: 0,
            supported_depth: 0,
            rounded: [0; 3],
            soft: [0.0; 3],
            diploid: 0,
            diploid_calls: false,
        }
    }

    fn add(&mut self, s: &Sample, call: Option<&Call>, depths: &[i64], kept: &[usize]) {
        if let Some(sb) = s.sb {
            let total: i64 = sb.iter().sum();
            let tables = self.strand.get_or_insert_default();
            for (table, least) in tables.iter_mut().zip([2, 0]) {
                if total > least {
                    for (a, b) in table.iter_mut().zip(sb) {
                        *a += b;
                    }
                }
            }
        }
        let gt = call.and_then(|c| c.genotype.as_deref());
        if let Some(g) = gt {
            self.an += g.len();
            for &a in g {
                self.ac[a] += 1;
            }
            if g.iter().any(|&a| a != 0) {
                let depth: i64 = kept.iter().map(|&a| depths[a]).sum();
                if s.has_ad && depth > 0 {
                    self.alt_depth += depth;
                    if depth - depths[kept[0]] > 1 {
                        self.supported_depth += depth;
                    }
                } else if let Some(dp) = s.record_dp.and_then(parse_int) {
                    self.alt_depth += dp;
                }
            }
        }
        if let Some(classes) = call.and_then(|c| c.classes.as_ref()) {
            self.diploid += 1;
            self.diploid_calls |= gt.is_some();
            self.add_classes(classes.as_ref());
        }
    }

    /// Add the [`het_classes`] of a diploid sample.
    fn add_classes(&mut self, classes: Option<&[f64; 3]>) {
        let Some(&[hom_ref, het, hom_var]) = classes else {
            self.rounded[2] += 1;
            self.soft[2] += 1.0;
            return;
        };
        let round = |p: f64| (p + 0.5).floor() as usize;
        self.rounded[0] += round(hom_ref);
        // GATK skips a class whose probability equals the het one
        // when rounding (GenotypeUtils.computeDiploidGenotypeCounts).
        if hom_ref != het {
            self.rounded[1] += round(het);
        }
        if hom_var != het {
            self.rounded[2] += round(hom_var);
        }
        for (sum, p) in self.soft.iter_mut().zip([hom_ref, het, hom_var]) {
            *sum += p;
        }
    }

    /// The INFO entries in order of their keys, and whether QD is still to be drawn.
    /// `mle` has the most likely count of each alt allele.
    fn info<'a>(&self, rec: &'a Rec, mle: &[usize], qual: f64) -> (Info<'a>, bool) {
        let mut info: Info = Vec::new();
        let mut push = |k: &'static str, v: String| info.push((k.as_bytes(), Some(v.into_bytes())));
        let ac = &self.ac[1..];
        let share = |&c: &usize| c as f64 / self.an as f64;
        push("AC", join(ac.iter().map(usize::to_string)));
        push("AF", join(ac.iter().map(share).map(format_vcf_double)));
        push("AN", self.an.to_string());
        push("MLEAC", join(mle.iter().map(usize::to_string)));
        let mleaf = mle.iter().map(|c| share(c).min(1.0));
        push("MLEAF", join(mleaf.map(format_vcf_double)));
        if let Some(v) = rec.info(b"RAW_MQandDP") {
            let x: Vec<f64> = v.split(|&b| b == b',').filter_map(parse_float).collect();
            if x.len() == 2 && x[1] > 0.0 {
                push("MQ", java_fixed((x[0] / x[1]).sqrt(), 2));
            }
        }
        if let Some([fs, sor]) = self.strand {
            push("FS", java_fixed(fisher_strand(fs), 3));
            push("SOR", java_fixed(strand_odds_ratio(sor), 3));
        }
        let depth = if self.supported_depth > 0 {
            self.supported_depth
        } else {
            self.alt_depth
        };
        let mut jittered = false;
        if depth > 0 {
            let qd = qual / depth as f64;
            // The random value is drawn when the lines are put in order.
            jittered = needs_jitter(qd);
            let text = if jittered {
                String::new()
            } else {
                format_qd(qd)
            };
            push("QD", text);
        }
        // GATK counts only called samples for this one.
        if self.diploid_calls {
            let [hom_ref, het, hom_var] = self.rounded;
            let eh = excess_het(het, hom_ref, hom_var);
            push("ExcessHet", java_fixed(eh, 4));
        }
        if self.diploid >= 10 {
            // GATK InbreedingCoeff.calculateIC, including NaN at a fixed site.
            let [r, h, v] = self.soft;
            let p = (2.0 * r + h) / (2.0 * (r + h + v));
            let q = 1.0 - p;
            let f = 1.0 - h / (2.0 * p * q * self.diploid as f64);
            push("InbreedingCoeff", java_signed_fixed(f, 4));
        }
        for (k, v) in rec.info_entries() {
            if !RECOMPUTED_INFO.iter().any(|r| r.as_bytes() == k) {
                info.push((k, v.map(info_value)));
            }
        }
        info.sort_by_key(|x| x.0);
        (info, jittered)
    }
}

/// An output line. `jittered_qd` is where a random QD still has to be filled in.
pub(super) struct Line {
    pub text: Vec<u8>,
    pub jittered_qd: Option<usize>,
    /// Length of REF as written.
    pub ref_len: i64,
}

fn is_bases(allele: &[u8]) -> bool {
    allele != b"*" && allele.first() != Some(&b'<')
}

/// How many last bases all alleles share and can lose, keeping one base each
/// (GATK `reverseTrimAlleles`): an allele that was dropped may have been the
/// reason for them.
pub(super) fn shared_tail(alleles: &[&[u8]]) -> usize {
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
pub(super) fn format_qd(qd: f64) -> String {
    java_fixed(qd, 2)
}

fn join(it: impl Iterator<Item = String>) -> String {
    it.collect::<Vec<_>>().join(",")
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

/// Most likely genotype (`None` for a no-call) and its GQ. GATK
/// `makeGenotypeCall` with `USE_PLS_TO_ASSIGN`: the first most likely
/// genotype, with two exceptions that leave a no-call. One is a hom-ref call
/// whose log10 error is above -0.1: GQ 0 (tied with another genotype), and
/// GQ 1 where the subtraction rounds that way, as with PLs 5 and 6 but not 0
/// and 1. The other is likelihoods GATK calls uninformative, whose log10
/// values add up to -0.1 or more: a haploid 1,0 or a diploid 1,0,0. GQ is
/// reported either way.
pub(super) fn call_genotype(pl: &[i64], ploidy: usize, n: usize) -> (Option<Vec<usize>>, i64) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::jmath::{GATK_SEED, JavaRandom};

    #[test]
    fn java_random_matches_gatk_qd_draws() {
        // The first two QD values GATK 4.7 wrote for high-QD sites in the
        // simulated cohort: 25.36 and 28.73.
        let mut r = JavaRandom::new(GATK_SEED);
        let a = r.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
        let b = r.next_gaussian() * QD_JITTER_SD + QD_JITTER_MEAN;
        assert_eq!(format_vcf_double(a), "25.36");
        assert_eq!(format_vcf_double(b), "28.73");
    }

    #[test]
    fn a_qd_of_35_is_replaced() {
        assert!(!needs_jitter(35f64.next_down()));
        assert!(needs_jitter(1050.0 / 30.0));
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
