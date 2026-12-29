//! The output line of a site: genotypes, INFO and trimmed alleles.
use super::samples::{Alleles, Likelihoods, Sample, hom_ref, normalize_pl, other_keys};
use super::strand::{fisher_strand, strand_odds_ratio};
use super::{Site, Worker};
use crate::calling::genotype::{excess_het, genotype_index, genotypes};
use crate::calling::gvcf::{MAX_GQ, Rec, drop_empty_format, parse_float, parse_int, push_int};
use crate::calling::info::{FormatFields, InfoTypes, Numbers};
use crate::calling::jmath;
use crate::calling::number::{format_vcf_double, java_fixed};
use crate::calling::vcfout::format_qual;
use std::borrow::Cow;

/// INFO keys that the output does not take over from the input: GATK leaves
/// them out when it merges records or when it finishes the annotations.
const DROPPED_INFO: &[&str] = &[
    "AC",
    "AF",
    "AN",
    "MLEAC",
    "MLEAF",
    "END",
    "ECNT",
    "ECNTH",
    "DP",
    "RAW_MQandDP",
    "AS_QUAL",
    "QUALapprox",
    "VarDP",
    "RAW_GT_COUNT",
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
        let phase = |s: &Sample| [s.pgt, s.pid, s.ps].iter().any(Option::is_some);
        let any_phase = self.samples.iter().any(phase);
        let mut seen = Seen::default();
        let mut columns: Vec<u8> = Vec::with_capacity(self.samples.len() * 32);
        let depths = self.depths.chunks_exact(self.all_alleles);
        for (s, depths) in self.samples.iter().zip(depths) {
            let call = s.likelihoods.map(|l| &calls[l]);
            let mut result = Outcome::new(s, call, &kept_of_all);
            tally.add(s, call, &mut result, depths, &kept_of_all);
            seen |= push_sample(
                &mut columns,
                s,
                call,
                &result,
                depths,
                &kept_of_all,
                any_phase,
            );
        }
        if tally.ac[1..].iter().all(|&c| c == 0) {
            return None;
        }
        let mle: Vec<usize> = kept[1..]
            .iter()
            .map(|&a| self.af.mle_counts[a - 1])
            .collect();
        let qual = self.af.qual();
        let (info, jittered) = tally.info(rec, &mle, qual, &w.types);

        let full = super::alleles(rec);
        let alleles: Vec<&[u8]> = kept.iter().map(|&a| full[self.alleles[a]]).collect();
        let trim = shared_tail(&alleles);
        let mut line: Vec<u8> = Vec::with_capacity(columns.len() + 512);
        line.extend_from_slice(chrom.as_bytes());
        line.push(b'\t');
        push_int(&mut line, rec.pos + 1);
        line.push(b'\t');
        // GATK does not carry the ID over to the new record.
        line.extend_from_slice(b".\t");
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
        if seen != ALL_SEEN >> if any_phase { 0 } else { 3 } {
            drop_empty_format(&mut line);
        }
        if other_keys(rec.format()).next().is_some() {
            self.add_other_keys(&mut line, rec, &kept_of_all, &w.formats);
        }
        if let Some(order) = &w.order {
            sort_samples(&mut line, order);
        }
        line.push(b'\n');
        Some(Line {
            text: line,
            jittered_qd: qd_end.filter(|_| jittered),
            ref_len: (alleles[0].len() - trim).max(1) as i64,
        })
    }
}

/// Put the sample columns, which end the line, in this order.
fn sort_samples(line: &mut [u8], order: &[usize]) {
    let mut tabs = line.iter().enumerate().filter(|x| *x.1 == b'\t');
    let Some((start, _)) = tabs.nth(8) else {
        return;
    };
    let columns: Vec<&[u8]> = line[start + 1..].split(|&b| b == b'\t').collect();
    let sorted: Vec<&[u8]> = order.iter().map(|&i| columns[i]).collect();
    let sorted = sorted.join(&b'\t');
    line[start + 1..].copy_from_slice(&sorted);
}

impl Site<'_> {
    /// Write the FORMAT values that genotyping knows nothing of, as those of
    /// annotations asked for beyond the default ones. GATK carries them over.
    fn add_other_keys(&self, line: &mut Vec<u8>, rec: &Rec, kept: &[usize], f: &FormatFields) {
        let value = |text: &[u8], i: usize| -> Option<Vec<u8>> {
            let v = text.split(|&b| b == b':').nth(i)?;
            (v != b".").then(|| v.to_vec())
        };
        let mut others: Vec<(usize, &[u8])> = other_keys(rec.format()).collect();
        others.retain(|&(i, _)| {
            let mut texts = self.samples.iter().zip(rec.sample_texts());
            texts.any(|(s, text)| !s.dropped && value(text, i).is_some())
        });
        let mut columns = line.split(|&b| b == b'\t').skip(8);
        let format = columns.next().expect("a FORMAT column");
        let start = format.as_ptr() as usize - line.as_ptr() as usize;
        // Every key with where its values are: GT, then the others sorted.
        let mut keys: Vec<(&[u8], Result<usize, usize>)> = Vec::new();
        keys.extend(
            format
                .split(|&b| b == b':')
                .enumerate()
                .map(|(i, k)| (k, Ok(i))),
        );
        keys.extend(others.iter().map(|&(i, k)| (k, Err(i))));
        keys[1..].sort_by_key(|k| k.0);
        let names: Vec<&[u8]> = keys.iter().map(|k| k.0).collect();
        let mut rest = names.join(&b':');
        for ((column, s), text) in columns.zip(&self.samples).zip(rec.sample_texts()) {
            rest.push(b'\t');
            let mut end = rest.len();
            for (i, &(key, place)) in keys.iter().enumerate() {
                let v = match place {
                    // GT, which can be `.`.
                    Ok(0) => column.split(|&b| b == b':').next().map(<[u8]>::to_vec),
                    Ok(i) => value(column, i),
                    Err(_) if s.dropped => None,
                    Err(i) => value(text, i).map(|v| f.subset(key, &v, kept)),
                };
                if i > 0 {
                    rest.push(b':');
                }
                match v {
                    Some(v) => {
                        rest.extend_from_slice(&v);
                        if i == 0 || v != b"." {
                            end = rest.len();
                        }
                    }
                    None => rest.push(b'.'),
                }
            }
            rest.truncate(end);
        }
        line.truncate(start);
        line.extend_from_slice(&rest);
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

/// Which of the values after GT a sample has, one bit each.
type Seen = u8;

/// All seven. Without phasing three of them are not written.
const ALL_SEEN: Seen = 0b111_1111;

/// Append a sample's column: GT with phasing carried over from the input, then the
/// values without trailing missing ones.
fn push_sample(
    out: &mut Vec<u8>,
    s: &Sample,
    call: Option<&Call>,
    result: &Outcome,
    depths: &[i64],
    kept: &[usize],
    any_phase: bool,
) -> Seen {
    let gt = result.called.as_deref();
    out.push(b'\t');
    push_gt(out, gt, s);
    let mut keep = out.len();
    let mut seen: Seen = 0;
    let mut bit = 1;
    // GATK gives a sample without AD one only when it has reads.
    if s.has_ad || s.dp.and_then(parse_int).unwrap_or(0) > 0 {
        for (i, &a) in kept.iter().enumerate() {
            out.push(if i == 0 { b':' } else { b',' });
            push_int(out, depths[a]);
        }
        keep = out.len();
        seen |= 1;
    } else {
        out.extend_from_slice(b":.");
    }
    let mut value = |v: Option<&[u8]>| {
        out.push(b':');
        bit <<= 1;
        match v {
            Some(v) => {
                out.extend_from_slice(v);
                keep = out.len();
                seen |= bit;
            }
            None => out.push(b'.'),
        }
    };
    value(s.dp);
    let gq = result.gq.map(|gq| gq.min(MAX_GQ).to_string());
    value(gq.as_deref().map(str::as_bytes));
    if any_phase {
        value(pgt(gt, s));
        value(s.pid);
    }
    value(call.map(|c| c.pl.as_slice()));
    if any_phase {
        value(s.ps);
    }
    out.truncate(keep);
    seen
}

/// The genotype of a sample in the output (GATK `makeGenotypeCall` with
/// `PREFER_PLS`).
struct Outcome<'a> {
    /// Over the kept alleles; `None` for a no-call.
    called: Option<Cow<'a, [Option<usize>]>>,
    gq: Option<i64>,
}

impl<'a> Outcome<'a> {
    /// The likelihoods decide if they say something. Otherwise the sample
    /// keeps its call, with REF for an allele that is gone.
    fn new(s: &Sample, call: Option<&'a Call>, kept: &[usize]) -> Self {
        match call {
            Some(c) if !c.uninformative => Self {
                called: c.genotype.as_deref().map(Cow::Borrowed),
                gq: Some(c.gq),
            },
            _ => {
                let place = |a: usize| kept.iter().position(|&k| k == a).unwrap_or(0);
                let called = s.called.as_deref();
                let called = called.map(|g| g.iter().map(|a| a.map(place)).collect::<Alleles>());
                Self {
                    called: called.map(Cow::Owned),
                    gq: s.gq.map(|gq| call.map_or(gq, |c| c.gq)),
                }
            }
        }
    }
}

/// What the samples of a site add up to for the INFO column.
struct Tally {
    /// Called alleles, REF included.
    ac: Vec<usize>,
    an: usize,
    /// `an` with the calls that [`Tally::add`] takes back.
    an_before: usize,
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
            an_before: 0,
            strand: None,
            alt_depth: 0,
            supported_depth: 0,
            rounded: [0; 3],
            soft: [0.0; 3],
            diploid: 0,
            diploid_calls: false,
        }
    }

    fn add(
        &mut self,
        s: &Sample,
        call: Option<&Call>,
        result: &mut Outcome,
        depths: &[i64],
        kept: &[usize],
    ) {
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
        let count = |g: &[Option<usize>]| g.iter().flatten().count();
        self.an_before += result.called.as_deref().map_or(0, count);
        // GATK `excludeFromAnnotations`: a hom-ref call without reads and
        // confidence is none.
        let reads = s.record_dp.and_then(parse_int).unwrap_or(0) != 0;
        if !reads && result.gq == Some(0) && result.called.as_deref().is_some_and(hom_ref) {
            result.called = None;
        }
        let gt = result.called.as_deref();
        if let Some(g) = gt {
            self.an += count(g);
            for &a in g.iter().flatten() {
                self.ac[a] += 1;
            }
            if !hom_ref(g) && !g.contains(&None) {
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
        } else if let Some(gq) = s.ref_quality() {
            self.diploid += 1;
            self.diploid_calls = true;
            self.rounded[0] += 1;
            let error = jmath::pow(10.0, gq as f64 / -10.0);
            self.soft[0] += 1.0 - error;
            self.soft[1] += 1.0 - (1.0 - error);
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
    fn info<'a>(
        &self,
        rec: &'a Rec,
        mle: &[usize],
        qual: f64,
        types: &InfoTypes,
    ) -> (Info<'a>, bool) {
        let mut info: Info = Vec::new();
        let mut push = |k: &'static str, v: String| info.push((k.as_bytes(), Some(v.into_bytes())));
        let ac = &self.ac[1..];
        let share = |&c: &usize| c as f64 / self.an as f64;
        push("AC", join(ac.iter().map(usize::to_string)));
        push("AF", join(ac.iter().map(share).map(format_vcf_double)));
        push("AN", self.an.to_string());
        push("MLEAC", join(mle.iter().map(usize::to_string)));
        let before = |&c: &usize| (c as f64 / self.an_before as f64).min(1.0);
        let mleaf = mle.iter().map(before);
        push("MLEAF", join(mleaf.map(format_vcf_double)));
        if let Some(v) = rec.info(b"RAW_MQandDP") {
            let x: Vec<f64> = v.split(|&b| b == b',').filter_map(parse_float).collect();
            if x.len() == 2 {
                let mq = (x[0] / x[1]).sqrt();
                let infinite = mq.is_infinite().then(|| "Infinity".to_owned());
                push("MQ", infinite.unwrap_or_else(|| java_signed_fixed(mq, 2)));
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
        info.push((b"DP", Some(super::site_depth(rec).to_string().into_bytes())));
        for (k, v) in rec.info_entries() {
            let dropped = DROPPED_INFO.iter().any(|r| r.as_bytes() == k);
            if dropped || info.iter().any(|(own, _)| *own == k) {
                continue;
            }
            if let Some(v) = v {
                let mut numbers = Numbers::default();
                numbers.add(types, k, v);
                info.extend(numbers.text().map(|text| (k, Some(text))));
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
    genotype: Option<Alleles>,
    gq: i64,
    /// PL as written.
    pl: Vec<u8>,
    /// Whether the PLs say next to nothing (GATK `isInformative`).
    uninformative: bool,
    /// For a diploid sample, its [`het_classes`].
    classes: Option<Option<[f64; 3]>>,
}

impl Call {
    fn new(mut l: Likelihoods, n: usize) -> Self {
        let (genotype, gq) = call_genotype(&l.pl, l.ploidy, n);
        let uninformative = !informative(&l.pl);
        normalize_pl(&mut l.pl);
        let mut text = Vec::with_capacity(l.pl.len() * 4);
        for (i, &x) in l.pl.iter().enumerate() {
            if i > 0 {
                text.push(b',');
            }
            push_int(&mut text, x);
        }
        Self {
            genotype: genotype.map(|g| g.into_iter().map(Some).collect()),
            gq,
            pl: text,
            uninformative,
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
    let gq = second - pl[best];
    let gl = |pl: i64| pl as f64 / -10.0;
    if !informative(pl) || (best == 0 && gl(second) - gl(pl[best]) > -0.1) {
        return (None, gq);
    }
    (Some(genotypes(ploidy, n)[best].clone()), gq)
}

/// Whether the log10 likelihoods add up to less than -0.1. The PLs must be as
/// they were before their minimum is made 0: it changes the rounding.
fn informative(pl: &[i64]) -> bool {
    let gl = |pl: i64| pl as f64 / -10.0;
    let max = gl(pl.iter().copied().min().unwrap_or(0));
    pl.iter().map(|&x| gl(x) - max).sum::<f64>() < -0.1
}

/// GATK GenotypeGVCFs: the new genotype keeps the input's phased flag
/// (GenotypeBuilder copies it) with its alleles in ascending order.
fn push_gt(out: &mut Vec<u8>, gt: Option<&[Option<usize>]>, s: &Sample) {
    let sep = if s.phased { b'|' } else { b'/' };
    for i in 0..gt.map_or(s.ploidy, <[_]>::len) {
        if i > 0 {
            out.push(sep);
        }
        match gt.and_then(|g| g[i]) {
            Some(a) => push_int(out, a as i64),
            None => out.push(b'.'),
        }
    }
}

/// PGT, PID and PS pass through unchanged, except that a hom-var call gets
/// PGT "1|1" (cleanupGenotypeAnnotations).
fn pgt<'a>(gt: Option<&[Option<usize>]>, s: &Sample<'a>) -> Option<&'a [u8]> {
    let hom_var = gt.is_some_and(|g| g[0].is_some_and(|a| a != 0) && g.iter().all(|a| *a == g[0]));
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
        assert_eq!(
            call_genotype(&[1000, 200, 0], 2, 2),
            (Some(vec![1, 1]), 200)
        );
    }
}
