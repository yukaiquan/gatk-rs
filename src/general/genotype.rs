//! Genotype enumeration in VCF order, genotype likelihood helpers and the
//! GATK-style Dirichlet allele-frequency calculator used for QUAL.

use super::jmath;
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// All genotypes (allele-index multisets, ascending) for `ploidy`/`alleles`
/// in VCF Number=G order.
pub fn genotypes(ploidy: usize, alleles: usize) -> std::sync::Arc<Vec<Vec<usize>>> {
    static CACHE: OnceLock<Mutex<HashMap<(usize, usize), std::sync::Arc<Vec<Vec<usize>>>>>> =
        OnceLock::new();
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
        if i == mi || v == f64::NEG_INFINITY {
            continue;
        }
        sum += jmath::pow(10.0, v - max);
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
                .map(|k| jmath::log10(1.0 + jmath::pow(10.0, -(k as f64) * 0.0001)))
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
    hi + jmath::log10(1.0 + jmath::pow(10.0, lo - hi))
}

pub fn normalize_log10(v: &mut [f64]) {
    let s = log10_sum_log10(v);
    for x in v.iter_mut() {
        *x -= s;
    }
}

/// Phred-scaled likelihoods normalized to the best genotype (GATK rounding).
pub fn to_pls(gl: &[f64]) -> Vec<i32> {
    let max = gl.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    gl.iter()
        .map(|&g| {
            let v = (-10.0 * (g - max)).round();
            if v.is_finite() {
                v.min(i32::MAX as f64) as i32
            } else {
                i32::MAX
            }
        })
        .collect()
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
        let lin: Vec<f64> = gl.iter().map(|&x| jmath::pow(10.0, x - m)).collect();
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

/// GQ: second smallest PL capped at 99.
pub fn gq_from_pls(pls: &[i32]) -> i32 {
    let mut a = i32::MAX;
    let mut b = i32::MAX;
    for &p in pls {
        if p < a {
            b = a;
            a = p;
        } else if p < b {
            b = p;
        }
    }
    if b == i32::MAX { 0 } else { b.min(99) }
}

pub fn argmin(pls: &[i32]) -> usize {
    let mut best = 0;
    for (i, &p) in pls.iter().enumerate() {
        if p < pls[best] {
            best = i;
        }
    }
    best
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
    pub fn allele_qual(&self, allele: usize) -> f64 {
        -10.0 * self.log10_p_ref_by_allele[allele]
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
    let n = kinds.len();
    let ref_pc = priors.snp_heterozygosity / priors.heterozygosity_sd.powi(2);
    let snp_pc = priors.snp_heterozygosity * ref_pc;
    let indel_pc = priors.indel_heterozygosity * ref_pc;
    let prior: Vec<f64> = kinds
        .iter()
        .map(|k| match k {
            AlleleKind::Ref => ref_pc,
            AlleleKind::Snp => snp_pc,
            AlleleKind::SpanDel if ref_len == 1 => snp_pc,
            _ => indel_pc,
        })
        .collect();
    let mut log10_af = vec![-jmath::log10(n as f64); n];
    let mut counts = vec![0.0; n];
    let posteriors = |log10_af: &[f64], ploidy: usize, gl: &[f64]| -> Vec<f64> {
        let gts = genotypes(ploidy, n);
        let mut post: Vec<f64> = gts
            .iter()
            .enumerate()
            .map(|(i, g)| {
                log10_combination_count(g)
                    + gl[i]
                    + allele_counts(g)
                        .iter()
                        .map(|&(a, c)| c as f64 * log10_af[a])
                        .sum::<f64>()
            })
            .collect();
        normalize_log10(&mut post);
        post
    };
    let mut iterations = 0;
    loop {
        iterations += 1;
        let mut log10_res = vec![f64::NEG_INFINITY; n];
        for &(ploidy, gl) in samples {
            let gts = genotypes(ploidy, n);
            let post = posteriors(&log10_af, ploidy, gl);
            for (i, g) in gts.iter().enumerate() {
                for (a, c) in allele_counts(g) {
                    log10_res[a] = log10_sum2(log10_res[a], post[i] + jmath::log10(c as f64));
                }
            }
        }
        let new_counts: Vec<f64> = log10_res.iter().map(|x| jmath::pow(10.0, *x)).collect();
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
        if diff <= 0.1 || iterations > 1000 {
            break;
        }
    }
    let span_del = kinds.contains(&AlleleKind::SpanDel);
    let mut log10_p_no_variant = 0.0;
    let mut zero_by_allele = vec![0.0; n];
    for &(ploidy, gl) in samples {
        let gts = genotypes(ploidy, n);
        let post = posteriors(&log10_af, ploidy, gl);
        if !span_del {
            log10_p_no_variant += post[0];
        } else {
            let nv: Vec<f64> = gts
                .iter()
                .enumerate()
                .filter(|(_, g)| g.iter().all(|&a| a == 0 || kinds[a] == AlleleKind::SpanDel))
                .map(|(i, _)| post[i])
                .collect();
            log10_p_no_variant += log10_sum_log10(&nv).min(0.0);
        }
        if n == 2 && !span_del {
            continue;
        }
        for a in 0..n {
            let absent: Vec<f64> = gts
                .iter()
                .enumerate()
                .filter(|(_, g)| !g.contains(&a))
                .map(|(i, _)| post[i])
                .collect();
            zero_by_allele[a] += log10_sum_log10(&absent).min(0.0);
        }
    }
    if n == 2 && !span_del {
        zero_by_allele[1] = log10_p_no_variant;
    }
    AfResult {
        mle_counts: counts[1..].iter().map(|x| x.round() as usize).collect(),
        log10_p_no_variant,
        log10_p_ref_by_allele: zero_by_allele,
    }
}

/// Phred-scaled p-value of the exact excess heterozygosity test (diploid only),
/// following GATK ExcessHet (Wigginton et al. HWE exact test).
pub fn excess_het(het: usize, hom_ref: usize, hom_var: usize) -> f64 {
    let n = het + hom_ref + hom_var;
    if n == 0 {
        return 0.0;
    }
    let p = excess_het_p(het, hom_ref, hom_var);
    let phred = -10.0 * jmath::log10(p);
    if phred.is_finite() && phred > 0.0 {
        phred.min(3000.0)
    } else {
        0.0
    }
}

fn excess_het_p(het: usize, hom_ref: usize, hom_var: usize) -> f64 {
    // Rare allele count
    let n_ref = 2 * hom_ref + het;
    let n_var = 2 * hom_var + het;
    let rare = n_ref.min(n_var);
    let n = hom_ref + het + hom_var;
    if rare == 0 {
        return 1.0;
    }
    let mut probs = vec![0.0f64; rare + 1];
    // start at the mid point
    let mut mid = rare * (2 * n - rare) / (2 * n);
    if (mid % 2) != (rare % 2) {
        mid += 1;
    }
    let mut curr_hets = mid;
    let mut curr_homr = (rare - mid) / 2;
    let mut curr_homc = n - curr_hets - curr_homr;
    probs[mid] = 1.0;
    let mut sum = 1.0;
    while curr_hets >= 2 {
        let p = probs[curr_hets] * (curr_hets as f64) * ((curr_hets - 1) as f64)
            / (4.0 * ((curr_homr + 1) as f64) * ((curr_homc + 1) as f64));
        probs[curr_hets - 2] = p;
        sum += p;
        curr_hets -= 2;
        curr_homr += 1;
        curr_homc += 1;
    }
    curr_hets = mid;
    curr_homr = (rare - mid) / 2;
    curr_homc = n - curr_hets - curr_homr;
    while curr_hets + 2 <= rare {
        let p = probs[curr_hets] * 4.0 * (curr_homr as f64) * (curr_homc as f64)
            / (((curr_hets + 2) as f64) * ((curr_hets + 1) as f64));
        probs[curr_hets + 2] = p;
        sum += p;
        curr_hets += 2;
        if curr_homr == 0 || curr_homc == 0 {
            break;
        }
        curr_homr -= 1;
        curr_homc -= 1;
    }
    for p in probs.iter_mut() {
        *p /= sum;
    }
    if het > rare {
        return 0.0;
    }
    // p-value: probability of observing at least `het` heterozygotes (GATK ExcessHet)
    let mut pval: f64 = 0.0;
    for i in het..=rare {
        pval += probs[i];
    }
    pval.min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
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
