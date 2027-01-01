//! Genotype enumeration in VCF order, genotype likelihood helpers and the
//! GATK-style Dirichlet allele-frequency calculator used for QUAL.

use super::jmath;
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// All genotypes (allele-index multisets, ascending) for `ploidy`/`alleles`
/// in VCF Number=G order.
pub fn genotypes(ploidy: usize, alleles: usize) -> std::sync::Arc<Vec<Vec<usize>>> {
    type Genotypes = std::sync::Arc<Vec<Vec<usize>>>;
    static CACHE: OnceLock<Mutex<HashMap<(usize, usize), Genotypes>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(v) = cache.lock().unwrap().get(&(ploidy, alleles)) {
        return v.clone();
    }
    let mut out = Vec::new();
    let mut cur = vec![0usize; ploidy];
    fn rec(i: usize, min: usize, n: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if i == cur.len() {
            out.push(cur.clone());
            return;
        }
        for a in min..n {
            cur[i] = a;
            rec(i + 1, a, n, cur, out);
        }
    }
    if ploidy == 0 {
        out.push(Vec::new());
    } else {
        rec(0, 0, alleles, &mut cur, &mut out);
    }
    out.sort_by_key(|g| genotype_index(g));
    let arc = std::sync::Arc::new(out);
    cache.lock().unwrap().insert((ploidy, alleles), arc.clone());
    arc
}

fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut r: usize = 1;
    for i in 0..k {
        r = r * (n - i) / (i + 1);
    }
    r
}

/// VCF index of a sorted genotype.
pub fn genotype_index(sorted: &[usize]) -> usize {
    sorted
        .iter()
        .enumerate()
        .map(|(i, &a)| binom(a + i, i + 1))
        .sum()
}

pub fn genotype_count(ploidy: usize, alleles: usize) -> usize {
    binom(ploidy + alleles - 1, alleles - 1)
}

/// For each (ploidy, allele map) met so far, which source genotype stands
/// behind each target genotype when target allele `a` is source allele `map[a]`.
#[derive(Clone, Default)]
pub struct PlPlans {
    known: HashMap<Vec<u8>, Vec<u32>>,
    key: Vec<u8>,
}

impl PlPlans {
    /// Forget the plans when there are more than this many.
    const MAX: usize = 4096;

    pub fn get(&mut self, map: &[usize], ploidy: usize) -> &[u32] {
        self.key.clear();
        for &x in std::iter::once(&ploidy).chain(map) {
            self.key.extend_from_slice(&(x as u16).to_le_bytes());
        }
        if !self.known.contains_key(&self.key) {
            if self.known.len() >= Self::MAX {
                self.known.clear();
            }
            let mut g2 = vec![0usize; ploidy];
            let plan = genotypes(ploidy, map.len())
                .iter()
                .map(|g| {
                    for (k, &a) in g.iter().enumerate() {
                        g2[k] = map[a];
                    }
                    g2.sort_unstable();
                    genotype_index(&g2) as u32
                })
                .collect();
            self.known.insert(self.key.clone(), plan);
        }
        &self.known[&self.key]
    }
}

/// Allele counts (index, count) of a genotype.
pub fn allele_counts(g: &[usize]) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    for &a in g {
        match out.last_mut() {
            Some((x, c)) if *x == a => *c += 1,
            _ => out.push((a, 1)),
        }
    }
    out
}

/// Below this log10 ratio, adding the smaller number to one that is at least
/// 1 changes nothing: 1e-16 is less than half the spacing of doubles there.
const NEGLIGIBLE: f64 = -16.0;

/// GATK `MathUtils.log10SumLog10(double[])`: starts from 1.0 for the first
/// maximum and adds the others in order, so the rounding matches Java.
pub fn log10_sum_log10(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut mi = 0;
    for (i, &v) in values.iter().enumerate() {
        if v > values[mi] {
            mi = i;
        }
    }
    let max = values[mi];
    if max == f64::NEG_INFINITY {
        return max;
    }
    let mut sum = 1.0;
    for (i, &v) in values.iter().enumerate() {
        if i == mi || v == f64::NEG_INFINITY || v - max < NEGLIGIBLE {
            continue;
        }
        sum += jmath::pow10(v - max);
    }
    max + if sum != 1.0 { jmath::log10(sum) } else { 0.0 }
}

/// GATK `MathUtils.approximateLog10SumLog10` (JacobianLogTable, 1e-4 steps).
pub fn approx_log10_sum_log10(a: f64, b: f64) -> f64 {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    if a == f64::NEG_INFINITY {
        return b;
    }
    let diff = b - a;
    if diff < 8.0 {
        let t = TABLE.get_or_init(|| {
            (0..=(8.0f64 / 0.0001) as usize)
                .map(|k| jmath::log10(1.0 + jmath::pow10(-(k as f64) * 0.0001)))
                .collect()
        });
        let d = diff * (1.0 / 0.0001);
        let idx = if d > 0.0 {
            (d + 0.5) as i64
        } else {
            (d - 0.5) as i64
        };
        b + t[idx as usize]
    } else {
        b
    }
}

pub fn log10_sum2(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a > b { (a, b) } else { (b, a) };
    if lo - hi < NEGLIGIBLE {
        // 1 + 10^(lo - hi) rounds to 1.
        return hi + 0.0;
    }
    hi + jmath::log10(1.0 + jmath::pow10(lo - hi))
}

pub fn normalize_log10(v: &mut [f64]) {
    let s = log10_sum_log10(v);
    for x in v.iter_mut() {
        *x -= s;
    }
}

/// Phred-scaled likelihoods normalized to the best genotype (GATK rounding).
pub fn to_pls(gl: &[f64]) -> Vec<i32> {
    let mut out = Vec::with_capacity(gl.len());
    to_pls_into(gl, &mut out);
    out
}

/// `to_pls`, in the place of what `out` held.
pub fn to_pls_into(gl: &[f64], out: &mut Vec<i32>) {
    let max = gl.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    out.clear();
    out.extend(gl.iter().map(|&g| phred(g, max)));
}

/// `to_pls` for three genotypes.
#[inline]
pub fn diploid_pls(gl: &[f64; 3]) -> [i32; 3] {
    let max = gl[0].max(gl[1]).max(gl[2]);
    gl.map(|g| phred(g, max))
}

#[inline]
fn phred(gl: f64, max: f64) -> i32 {
    let v = -10.0 * (gl - max);
    if (0.0..1e9).contains(&v) {
        // The usual case, without a call to `round`.
        let whole = v as i32;
        return whole + i32::from(v - f64::from(whole) >= 0.5);
    }
    let v = v.round();
    if v.is_finite() {
        v.min(i32::MAX as f64) as i32
    } else {
        i32::MAX
    }
}

/// htsjdk `GenotypeLikelihoods.getGQLog10FromLikelihoods`.
pub fn gq_log10_from_likelihoods(chosen: usize, gl: &[f64]) -> f64 {
    let mut qual = f64::NEG_INFINITY;
    for (i, &l) in gl.iter().enumerate() {
        if i != chosen && l >= qual {
            qual = l;
        }
    }
    qual = gl[chosen] - qual;
    if qual < 0.0 {
        // htsjdk GeneralUtils.normalizeFromLog10 (linear space)
        let m = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let lin: Vec<f64> = gl.iter().map(|&x| jmath::pow10(x - m)).collect();
        let sum: f64 = lin.iter().sum();
        jmath::log10(1.0 - lin[chosen] / sum)
    } else {
        -qual
    }
}

/// htsjdk `GenotypeBuilder.log10PError`: GQ = round(-10 * log10 error).
pub fn gq_from_log10(p_log10_error: f64) -> i32 {
    java_round(p_log10_error * -10.0) as i32
}

/// Java `Math.round(double)`: floor(x + 0.5) computed exactly.
pub fn java_round(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    let f = x.floor();
    if x - f >= 0.5 { f as i64 + 1 } else { f as i64 }
}

/// `GATKVariantContextUtils.calculateGQFromPLs`: second smallest PL minus
/// the smallest, uncapped.
#[inline]
pub fn calculate_gq_from_pls(pls: &[i32]) -> i32 {
    let mut first = pls[0];
    let mut second = pls[1];
    if first > second {
        second = first;
        first = pls[1];
    }
    for &c in &pls[2..] {
        if c >= second {
            continue;
        }
        if c <= first {
            second = first;
            first = c;
        } else {
            second = c;
        }
    }
    second - first
}

/// commons-math 3.5 `CombinatoricsUtils.factorialLog` (natural log).
fn factorial_log(n: usize) -> f64 {
    if n < 21 {
        let f: u64 = (2..=n as u64).product();
        return super::cmath::fast_log(f as f64);
    }
    (2..=n).map(|i| super::cmath::fast_log(i as f64)).sum()
}

/// GATK `GenotypeAlleleCounts.log10CombinationCount`: log10 of the
/// multinomial coefficient, computed as
/// `logToLog10(factorialLog(ploidy) - sum(factorialLog(count)))`.
pub fn log10_combination_count(g: &[usize]) -> f64 {
    let mut sum = 0.0;
    for (_, c) in allele_counts(g) {
        sum += factorial_log(c);
    }
    (factorial_log(g.len()) - sum) * jmath::log10(std::f64::consts::E)
}

#[derive(Clone, Copy, Debug)]
pub struct AfPriors {
    pub snp_heterozygosity: f64,
    pub indel_heterozygosity: f64,
    pub heterozygosity_sd: f64,
}

impl Default for AfPriors {
    fn default() -> Self {
        Self {
            snp_heterozygosity: 0.001,
            indel_heterozygosity: 1.25e-4,
            heterozygosity_sd: 0.01,
        }
    }
}

impl AfPriors {
    /// Pseudocounts of the reference, a SNP and an indel allele (GATK
    /// `AlleleFrequencyCalculator.makeCalculator`).
    pub fn pseudocounts(&self) -> (f64, f64, f64) {
        let ref_pc = self.snp_heterozygosity / self.heterozygosity_sd.powi(2);
        (
            ref_pc,
            self.snp_heterozygosity * ref_pc,
            self.indel_heterozygosity * ref_pc,
        )
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum AlleleKind {
    Ref,
    Snp,
    Indel,
    SpanDel,
    NonRef,
}

pub struct AfResult {
    /// Integer MLE allele counts, alleles excluding ref.
    pub mle_counts: Vec<usize>,
    pub log10_p_no_variant: f64,
    /// log10 probability that each allele (index >= 1) is absent.
    pub log10_p_ref_by_allele: Vec<f64>,
}

impl AfResult {
    pub fn qual(&self) -> f64 {
        let q = -10.0 * self.log10_p_no_variant;
        if q == 0.0 { 0.0 } else { q }
    }
}

/// Most alleles, REF included, of a site that is genotyped. GATK passes over
/// sites with more (`GenotypingEngine.cannotBeGenotyped`, htsjdk
/// `MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED`), at any ploidy.
pub const MAX_ALLELES: usize = 50;

/// What the allele-frequency calculator needs of every genotype of a ploidy
/// and allele count, computed once.
struct GenotypeTable {
    genotypes: std::sync::Arc<Vec<Vec<usize>>>,
    /// [`log10_combination_count`] of each genotype.
    combinations: Vec<f64>,
    /// (allele, count, log10 count) of each genotype, one after the other.
    counts: Vec<(usize, f64, f64)>,
    /// End of each genotype's entries in `counts`.
    ends: Vec<usize>,
}

impl GenotypeTable {
    fn get(ploidy: usize, alleles: usize) -> std::sync::Arc<Self> {
        type Cache = Mutex<HashMap<(usize, usize), std::sync::Arc<GenotypeTable>>>;
        static CACHE: OnceLock<Cache> = OnceLock::new();
        let cache = CACHE.get_or_init(Default::default);
        if let Some(t) = cache.lock().unwrap().get(&(ploidy, alleles)) {
            return t.clone();
        }
        let genotypes = genotypes(ploidy, alleles);
        let mut counts = Vec::new();
        let mut ends = Vec::with_capacity(genotypes.len());
        for g in genotypes.iter() {
            for (a, c) in allele_counts(g) {
                counts.push((a, c as f64, jmath::log10(c as f64)));
            }
            ends.push(counts.len());
        }
        let t = std::sync::Arc::new(Self {
            combinations: genotypes
                .iter()
                .map(|g| log10_combination_count(g))
                .collect(),
            genotypes,
            counts,
            ends,
        });
        cache.lock().unwrap().insert((ploidy, alleles), t.clone());
        t
    }

    /// Normalized log10 posteriors of one sample's genotypes.
    fn posteriors(&self, log10_af: &[f64], gl: &[f64], post: &mut Vec<f64>) {
        post.clear();
        let mut start = 0;
        for (i, &end) in self.ends.iter().enumerate() {
            let af = self.counts[start..end]
                .iter()
                .map(|&(a, c, _)| c * log10_af[a])
                .sum::<f64>();
            post.push(self.combinations[i] + gl[i] + af);
            start = end;
        }
        normalize_log10(post);
    }
}

/// Port of the GATK AlleleFrequencyCalculator (new QUAL model).
/// `samples` holds (ploidy, log10 genotype likelihoods).
///
/// `ref_len` is the reference allele length: like GATK, an allele gets the SNP
/// pseudocount when its length equals it. htsjdk gives "*" length 1 and the
/// symbolic "<NON_REF>" length 0, so "<NON_REF>" always gets the indel one.
pub fn allele_frequency(
    kinds: &[AlleleKind],
    ref_len: usize,
    samples: &[(usize, &[f64])],
    priors: AfPriors,
) -> AfResult {
    let each: Vec<usize> = (0..samples.len()).collect();
    allele_frequency_grouped(kinds, ref_len, samples, &each, priors)
}

/// [`allele_frequency`] for samples that share likelihoods: `distinct` holds
/// the different ones and `samples` each sample's place in it. A sample's
/// posteriors depend only on its likelihoods, so they are computed once per
/// distinct entry; the sums still run over the samples in order, because
/// their rounding depends on it.
pub fn allele_frequency_grouped(
    kinds: &[AlleleKind],
    ref_len: usize,
    distinct: &[(usize, &[f64])],
    samples: &[usize],
    priors: AfPriors,
) -> AfResult {
    let n = kinds.len();
    let (ref_pc, snp_pc, indel_pc) = priors.pseudocounts();
    let prior: Vec<f64> = kinds
        .iter()
        .map(|k| match k {
            AlleleKind::Ref => ref_pc,
            AlleleKind::Snp => snp_pc,
            AlleleKind::SpanDel if ref_len == 1 => snp_pc,
            _ => indel_pc,
        })
        .collect();
    let mut cohort = Cohort::new(n, distinct, samples);
    let mut log10_af = vec![-jmath::log10(n as f64); n];
    let mut counts = vec![0.0; n];
    for _ in 0..=1000 {
        cohort.update(&log10_af);
        let new_counts = cohort.allele_counts();
        let diff = counts
            .iter()
            .zip(&new_counts)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        counts = new_counts;
        let alpha: Vec<f64> = prior.iter().zip(&counts).map(|(p, c)| p + c).collect();
        let sum: f64 = alpha.iter().sum();
        // GATK uses the Dirichlet mean weights (not the effective digamma weights).
        log10_af = alpha.iter().map(|a| jmath::log10(a / sum)).collect();
        if diff <= 0.1 {
            break;
        }
    }
    cohort.update(&log10_af);
    let span_del = |a: usize| kinds[a] == AlleleKind::SpanDel;
    let any_span_del = kinds.contains(&AlleleKind::SpanDel);
    let log10_p_no_variant = if any_span_del {
        cohort.log10_p_all(|g| g.iter().all(|&a| a == 0 || span_del(a)))
    } else {
        cohort.log10_p_all_hom_ref()
    };
    let log10_p_ref_by_allele = if n == 2 && !any_span_del {
        vec![0.0, log10_p_no_variant]
    } else {
        (0..n)
            .map(|a| cohort.log10_p_all(|g| !g.contains(&a)))
            .collect()
    };
    AfResult {
        mle_counts: counts[1..].iter().map(|x| x.round() as usize).collect(),
        log10_p_no_variant,
        log10_p_ref_by_allele,
    }
}

/// The samples of a site with their genotype posteriors; see
/// [`allele_frequency_grouped`].
struct Cohort<'a> {
    alleles: usize,
    distinct: &'a [(usize, &'a [f64])],
    samples: &'a [usize],
    /// The genotypes of each distinct entry, and their posteriors.
    tables: Vec<std::sync::Arc<GenotypeTable>>,
    post: Vec<Vec<f64>>,
}

impl<'a> Cohort<'a> {
    fn new(alleles: usize, distinct: &'a [(usize, &'a [f64])], samples: &'a [usize]) -> Self {
        let mut tables: Vec<std::sync::Arc<GenotypeTable>> = Vec::with_capacity(distinct.len());
        for (i, &(ploidy, _)) in distinct.iter().enumerate() {
            tables.push(match i.checked_sub(1) {
                Some(j) if distinct[j].0 == ploidy => tables[j].clone(),
                _ => GenotypeTable::get(ploidy, alleles),
            });
        }
        Self {
            alleles,
            distinct,
            samples,
            tables,
            post: vec![Vec::new(); distinct.len()],
        }
    }

    /// Compute the posteriors for these allele frequencies.
    fn update(&mut self, log10_af: &[f64]) {
        for ((t, &(_, gl)), post) in self.tables.iter().zip(self.distinct).zip(&mut self.post) {
            t.posteriors(log10_af, gl, post);
        }
    }

    /// How many copies of each allele the posteriors expect.
    fn allele_counts(&self) -> Vec<f64> {
        let mut log10_counts = vec![f64::NEG_INFINITY; self.alleles];
        for &s in self.samples {
            let t = &self.tables[s];
            let mut start = 0;
            for (&p, &end) in self.post[s].iter().zip(&t.ends) {
                for &(a, _, log10_c) in &t.counts[start..end] {
                    log10_counts[a] = log10_sum2(log10_counts[a], p + log10_c);
                }
                start = end;
            }
        }
        log10_counts.iter().map(|x| jmath::pow10(*x)).collect()
    }

    /// log10 probability that every sample is homozygous for REF.
    fn log10_p_all_hom_ref(&self) -> f64 {
        self.samples
            .iter()
            .fold(0.0, |sum, &s| sum + self.post[s][0])
    }

    /// log10 probability that every sample has a genotype for which `keep` holds.
    fn log10_p_all(&self, keep: impl Fn(&[usize]) -> bool) -> f64 {
        let mut some: Vec<f64> = Vec::new();
        let each: Vec<f64> = self
            .tables
            .iter()
            .zip(&self.post)
            .map(|(t, post)| {
                let kept = t.genotypes.iter().zip(post).filter(|(g, _)| keep(g));
                some.clear();
                some.extend(kept.map(|(_, &p)| p));
                log10_sum_log10(&some).min(0.0)
            })
            .collect();
        self.samples.iter().fold(0.0, |sum, &s| sum + each[s])
    }
}

/// Phred-scaled p-value of the exact test for too many heterozygotes (diploid
/// only), GATK `ExcessHet.calculateEH` (Wigginton et al.).
pub fn excess_het(het: usize, hom_ref: usize, hom_var: usize) -> f64 {
    let p = excess_het_p(het, hom_ref, hom_var);
    if p < 1e-59 {
        // GATK gives every p-value this small the same score.
        return -10.0 * jmath::log10(LEAST_HET_PROBABILITY);
    }
    -10.0 * jmath::log10(p) + 0.0
}

/// GATK leaves out numbers of heterozygotes that are less likely than this,
/// compared with the likeliest one, and all beyond them.
const LEAST_HET_PROBABILITY: f64 = 1e-16;

/// GATK `ExcessHet.exactTest`: the probability of at least `het` heterozygotes.
fn excess_het_p(het: usize, hom_ref: usize, hom_var: usize) -> f64 {
    let rare = 2 * hom_ref.min(hom_var) + het;
    let n = hom_ref + het + hom_var;
    // Close to the likeliest number of heterozygotes.
    let (copies, total) = (rare as f64, n as f64);
    let mut mid = (copies * (2.0 * total - copies) / (2.0 * total - 1.0)).floor() as usize;
    if mid % 2 != rare % 2 {
        mid += 1;
    }
    // Probabilities relative to that of `mid`.
    let mut probs = vec![0.0f64; rare + 1];
    probs[mid] = 1.0;
    let mut sum = 1.0;
    let homs = |hets: usize| {
        let rare_homs = (rare - hets) / 2;
        (rare_homs as f64, (n - hets - rare_homs) as f64)
    };
    let mut hets = mid;
    while hets >= 2 {
        let (rare_homs, common_homs) = homs(hets);
        let h = hets as f64;
        let p = probs[hets] * h * (h - 1.0) / (4.0 * (rare_homs + 1.0) * (common_homs + 1.0));
        if p < LEAST_HET_PROBABILITY {
            break;
        }
        hets -= 2;
        probs[hets] = p;
        sum += p;
    }
    hets = mid;
    while hets + 2 <= rare {
        let (rare_homs, common_homs) = homs(hets);
        let h = hets as f64;
        let p = probs[hets] * 4.0 * rare_homs * common_homs / ((h + 2.0) * (h + 1.0));
        if p < LEAST_HET_PROBABILITY {
            break;
        }
        hets += 2;
        probs[hets] = p;
        sum += p;
    }
    let more: f64 = probs[het + 1..].iter().sum();
    let p = probs[het] / sum;
    if het == rare { p } else { p + more / sum }.clamp(0.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn negligible_terms_change_nothing() {
        // The shortcuts must give exactly what the full arithmetic gives.
        assert_eq!(jmath::log10(1.0).to_bits(), 0.0f64.to_bits());
        for hi in [-1234.5678, -3.25, -1e-9, 0.0, 2.0] {
            for d in [16.0000001, 16.5, 17.0, 40.0, 400.0, 5000.0] {
                let full: f64 = hi + jmath::log10(1.0 + jmath::pow10((hi - d) - hi));
                assert_eq!(log10_sum2(hi, hi - d).to_bits(), full.to_bits());
                assert_eq!(log10_sum2(hi - d, hi).to_bits(), full.to_bits());
                assert_eq!(log10_sum_log10(&[hi - d, hi, hi - d]), hi);
            }
        }
    }
    #[test]
    fn grouped_samples_match_one_by_one() {
        let kinds = [AlleleKind::Ref, AlleleKind::Snp, AlleleKind::SpanDel];
        let gls = [
            [0.0, -3.0, -45.0, -3.0, -45.0, -45.0],
            [-20.1, 0.0, -31.7, -22.4, -4.2, -60.0],
            [-41.3, -6.1, 0.0, -41.3, -6.1, -41.3],
        ];
        let distinct: Vec<(usize, &[f64])> = gls.iter().map(|g| (2, g.as_slice())).collect();
        let of = [0, 1, 0, 2, 2, 0, 1, 0];
        let each: Vec<(usize, &[f64])> = of.iter().map(|&i| distinct[i]).collect();
        let a = allele_frequency(&kinds, 1, &each, AfPriors::default());
        let b = allele_frequency_grouped(&kinds, 1, &distinct, &of, AfPriors::default());
        assert_eq!(
            a.log10_p_no_variant.to_bits(),
            b.log10_p_no_variant.to_bits()
        );
        assert_eq!(a.log10_p_ref_by_allele, b.log10_p_ref_by_allele);
        assert_eq!(a.mle_counts, b.mle_counts);
    }
    #[test]
    fn excess_het_as_in_gatk() {
        // het, hom-ref and hom-var samples, and what GATK 4.7.0.0's
        // `ExcessHet.calculateEH` returns for them.
        for (het, hom_ref, hom_var, want) in [
            (1634, 1040, 326, 0x4065b1546cb24730u64),
            (1144, 1795, 61, 0x4065315de20bb1f4u64),
            (1118, 1827, 55, 0x40653475bc61ba30u64),
            (2144, 428, 428, 0x4064000000000000u64),
            (2735, 192, 73, 0x4064000000000000u64),
            (2157, 777, 66, 0x4064000000000000u64),
            (1020, 1927, 53, 0x405b06a6df60b3f6u64),
            (101, 7, 16, 0x405f2f2727ac1444u64),
            (98, 25, 1, 0x4061464b7b7a1fb0u64),
            (103, 19, 2, 0x40636ed707a2195eu64),
            (28, 1, 9, 0x403de6bbab4c081eu64),
            (29, 1, 9, 0x403fc4491acb31ddu64),
            (2, 2, 9, 0x3f761c8b781e7a27u64),
            (3, 2, 9, 0x3f9e2e000482d36eu64),
            (4, 2, 9, 0x3fb751cf9fe27db0u64),
            (5, 2, 9, 0x3fcae655715aaf92u64),
        ] {
            assert_eq!(excess_het(het, hom_ref, hom_var).to_bits(), want);
        }
        assert_eq!(excess_het(0, 0, 0).to_bits(), 0);
    }
    #[test]
    fn diploid_order() {
        let g = genotypes(2, 3);
        assert_eq!(
            *g,
            vec![
                vec![0, 0],
                vec![0, 1],
                vec![1, 1],
                vec![0, 2],
                vec![1, 2],
                vec![2, 2]
            ]
        );
        assert_eq!(genotype_count(6, 3), g6(6, 3));
    }
    fn g6(p: usize, a: usize) -> usize {
        genotypes(p, a).len()
    }
    #[test]
    fn single_hom_var_qual() {
        let gl = [-108.1, -8.7, 0.0];
        let r = allele_frequency(
            &[AlleleKind::Ref, AlleleKind::Snp],
            1,
            &[(2, &gl)],
            AfPriors::default(),
        );
        assert!(r.qual() > 1000.0 && r.qual() < 1081.0, "{}", r.qual());
    }
}
