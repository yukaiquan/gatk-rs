//! Logless PairHMM (GATK LoglessPairHMM recurrence, double precision).

const INITIAL_CONDITION: f64 = 1.123_558_209_288_947_4e307; // 2^1020, as in GATK
const SCALE_LOG10: f64 = 307.050_595_577_260_8; // log10(2^1020)
/// First-row seed: GATK's initial condition times 2^-10 (exact), so the
/// haplotype-length factor can be applied at the end without overflow for
/// haplotypes up to about 1000 bases.
const SEED: f64 = INITIAL_CONDITION / 1024.0;
const SEED_SHIFT_LOG10: f64 = 3.010_299_956_639_812; // log10(1024)

fn q_prob(q: u8) -> f64 {
    1.0 - 10f64.powf(-(q as f64) / 10.0)
}
fn q_err(q: u8) -> f64 {
    10f64.powf(-(q as f64) / 10.0)
}

/// Per-read quality arrays after caller-specific adjustment.
pub struct HmmRead<'a> {
    pub bases: &'a [u8],
    pub base_quals: &'a [u8],
    pub ins_gop: &'a [u8],
    pub del_gop: &'a [u8],
    pub gcp: &'a [u8],
}

/// PairHMM for one read against many haplotypes. The matrices are filled one
/// haplotype column at a time and kept, so a haplotype that shares a prefix
/// with the previous one (call in sorted order) only recomputes the columns
/// after the shared prefix. The first row is seeded with GATK's initial
/// condition (scaled by an exact power of two) and the `1/len` factor is
/// applied at the end; the recurrence is
/// linear in that row, so the result is the same.
/// PairHMM for one read against many haplotypes. The matrices are filled one
/// haplotype column at a time and kept, so a haplotype that shares a prefix
/// with the previous one (call in sorted order) only recomputes the columns
/// after the shared prefix. Within a column the match and deletion states
/// depend only on the previous column and are computed as straight vector
/// loops; only the insertion state runs down the column. The arithmetic per
/// cell is the same as GATK's recurrence. The first row is seeded with GATK's
/// initial condition (scaled by an exact power of two) and the `1/len` factor
/// is applied at the end; the recurrence is linear in that row, so the result
/// is the same.
pub struct PairHmm {
    m: Vec<f64>,
    i: Vec<f64>,
    d: Vec<f64>,
    mm: Vec<f64>,
    gm: Vec<f64>,
    mi: Vec<f64>,
    ii: Vec<f64>,
    md: Vec<f64>,
    dd: Vec<f64>,
    match_p: Vec<f64>,
    mismatch_p: Vec<f64>,
    /// Emission prior per read position for each haplotype base, built on use.
    priors: Vec<Option<Vec<f64>>>,
    bases: Vec<u8>,
    prev_hap: Vec<u8>,
    /// Columns 0..=valid of the matrices hold `prev_hap[..valid]`.
    valid: usize,
}

impl Default for PairHmm {
    fn default() -> Self {
        Self::new()
    }
}

impl PairHmm {
    pub fn new() -> Self {
        Self {
            m: Vec::new(),
            i: Vec::new(),
            d: Vec::new(),
            mm: Vec::new(),
            gm: Vec::new(),
            mi: Vec::new(),
            ii: Vec::new(),
            md: Vec::new(),
            dd: Vec::new(),
            match_p: Vec::new(),
            mismatch_p: Vec::new(),
            priors: vec![None; 256],
            bases: Vec::new(),
            prev_hap: Vec::new(),
            valid: 0,
        }
    }

    /// Precompute per-read transition and emission tables.
    pub fn load_read(&mut self, read: &HmmRead) {
        let m = read.bases.len();
        for v in [
            &mut self.mm,
            &mut self.gm,
            &mut self.mi,
            &mut self.ii,
            &mut self.md,
            &mut self.dd,
            &mut self.match_p,
            &mut self.mismatch_p,
        ] {
            v.clear();
        }
        for i in 0..m {
            let ins = q_err(read.ins_gop[i]);
            let del = q_err(read.del_gop[i]);
            let gcp_err = q_err(read.gcp[i]);
            self.mm.push(1.0 - (ins + del).min(1.0));
            self.gm.push(1.0 - gcp_err);
            self.mi.push(ins);
            self.ii.push(gcp_err);
            self.md.push(del);
            self.dd.push(gcp_err);
            let q = read.base_quals[i];
            self.match_p.push(q_prob(q));
            self.mismatch_p.push(q_err(q) / 3.0);
        }
        for p in &mut self.priors {
            *p = None;
        }
        self.bases.clear();
        self.bases.extend_from_slice(read.bases);
        self.prev_hap.clear();
        self.valid = 0;
    }

    fn prior_for(&mut self, y: u8) {
        if self.priors[y as usize].is_some() {
            return;
        }
        let v: Vec<f64> = self
            .bases
            .iter()
            .enumerate()
            .map(|(r, &x)| {
                if x == y || x == b'N' || y == b'N' {
                    self.match_p[r]
                } else {
                    self.mismatch_p[r]
                }
            })
            .collect();
        self.priors[y as usize] = Some(v);
    }

    /// log10 P(read | haplotype); `load_read` must have been called for `read`.
    pub fn log10_likelihood(&mut self, read: &HmmRead, hap: &[u8]) -> f64 {
        let n = hap.len();
        let m = read.bases.len();
        if n == 0 || m == 0 {
            return f64::NEG_INFINITY;
        }
        debug_assert_eq!(self.bases, read.bases);
        let stride = m + 1;
        let need = (n + 1) * stride;
        if self.m.len() < need {
            self.m.resize(need, 0.0);
            self.i.resize(need, 0.0);
            self.d.resize(need, 0.0);
        }
        if self.valid == 0 {
            // Column 0: only the first row (deletion) carries the initial condition.
            self.m[..stride].fill(0.0);
            self.i[..stride].fill(0.0);
            self.d[..stride].fill(0.0);
            self.d[0] = SEED;
        }
        let shared = self
            .prev_hap
            .iter()
            .zip(hap)
            .take(self.valid)
            .take_while(|(a, b)| a == b)
            .count();
        for j in shared + 1..=n {
            let y = hap[j - 1];
            self.prior_for(y);
            let prior = self.priors[y as usize].as_deref().unwrap();
            let (pm, cm) = self.m[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            let (pi, ci) = self.i[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            let (pd, cd) = self.d[(j - 1) * stride..(j + 1) * stride].split_at_mut(stride);
            cm[0] = 0.0;
            ci[0] = 0.0;
            cd[0] = SEED;
            let (mm, gm, md, dd) = (&self.mm[..m], &self.gm[..m], &self.md[..m], &self.dd[..m]);
            let (cm1, cd1) = (&mut cm[1..=m], &mut cd[1..=m]);
            let (pm0, pi0, pd0) = (&pm[..m], &pi[..m], &pd[..m]);
            let (pm1, pd1) = (&pm[1..=m], &pd[1..=m]);
            let prior = &prior[..m];
            for r in 0..m {
                cm1[r] = prior[r] * (pm0[r] * mm[r] + pi0[r] * gm[r] + pd0[r] * gm[r]);
                cd1[r] = pm1[r] * md[r] + pd1[r] * dd[r];
            }
            let (mi, ii) = (&self.mi[..m], &self.ii[..m]);
            let mut iv = 0.0;
            for r in 0..m {
                iv = cm[r] * mi[r] + iv * ii[r];
                ci[r + 1] = iv;
            }
        }
        self.prev_hap.clear();
        self.prev_hap.extend_from_slice(hap);
        self.valid = n;
        let mut sum = 0.0;
        for j in 1..=n {
            sum += self.m[j * stride + m] + self.i[j * stride + m];
        }
        if sum <= 0.0 || !sum.is_finite() {
            return log_space(read, hap);
        }
        sum.log10() - SCALE_LOG10 + SEED_SHIFT_LOG10 - (n as f64).log10()
    }
}

/// Slow log-space fallback for extreme underflow.
fn log_space(read: &HmmRead, hap: &[u8]) -> f64 {
    let n = hap.len();
    let m = read.bases.len();
    let ln = |x: f64| x.log10();
    let ls = |a: f64, b: f64| super::genotype::log10_sum2(a, b);
    let mut mp = vec![f64::NEG_INFINITY; n + 1];
    let mut ip = vec![f64::NEG_INFINITY; n + 1];
    let mut dp = vec![-(n as f64).log10(); n + 1];
    for i in 0..m {
        let ins = q_err(read.ins_gop[i]);
        let del = q_err(read.del_gop[i]);
        let mm = ln(1.0 - (ins + del).min(1.0));
        let g = q_err(read.gcp[i]);
        let (gm, mi, ii, md, dd) = (ln(1.0 - g), ln(ins), ln(g), ln(del), ln(g));
        let q = read.base_quals[i];
        let (pm, px) = (ln(q_prob(q)), ln(q_err(q) / 3.0));
        let mut mc = vec![f64::NEG_INFINITY; n + 1];
        let mut ic = vec![f64::NEG_INFINITY; n + 1];
        let mut dc = vec![f64::NEG_INFINITY; n + 1];
        for j in 1..=n {
            let x = read.bases[i];
            let y = hap[j - 1];
            let prior = if x == y || x == b'N' || y == b'N' {
                pm
            } else {
                px
            };
            mc[j] = prior + ls(ls(mp[j - 1] + mm, ip[j - 1] + gm), dp[j - 1] + gm);
            ic[j] = ls(mp[j] + mi, ip[j] + ii);
            dc[j] = ls(mc[j - 1] + md, dc[j - 1] + dd);
        }
        mp = mc;
        ip = ic;
        dp = dc;
    }
    let mut s = f64::NEG_INFINITY;
    for j in 1..=n {
        s = ls(s, ls(mp[j], ip[j]));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn perfect_match_close_to_zero() {
        let bases = b"ACGTACGTAC";
        let q = vec![30u8; 10];
        let g = vec![45u8; 10];
        let c = vec![10u8; 10];
        let r = HmmRead {
            bases,
            base_quals: &q,
            ins_gop: &g,
            del_gop: &g,
            gcp: &c,
        };
        let mut h = PairHmm::new();
        h.load_read(&r);
        let l = h.log10_likelihood(&r, b"ACGTACGTAC");
        let mism = h.log10_likelihood(&r, b"ACGTTCGTAC");
        assert!(l > -2.0 && mism < l - 2.0, "{l} {mism}");
        assert!((l - log_space(&r, b"ACGTACGTAC")).abs() < 1e-6);
    }

    #[test]
    fn prefix_reuse_matches_fresh_matrices() {
        let bases = b"ACGTTGCAAGCTTACGGATCCA";
        let q: Vec<u8> = (0..bases.len()).map(|i| 20 + (i % 15) as u8).collect();
        let g = vec![45u8; bases.len()];
        let c = vec![10u8; bases.len()];
        let r = HmmRead {
            bases,
            base_quals: &q,
            ins_gop: &g,
            del_gop: &g,
            gcp: &c,
        };
        let mut haps: Vec<&[u8]> = vec![
            b"TTACGTTGCAAGCTTACGGATCCAGG",
            b"TTACGTTGCAAGCTTACGGTTCCAGG",
            b"TTACGTTGCATGCTTACGGATCCAGG",
            b"TTACGTTGCAAGCTTACGG",
            b"TTACGTTGCAAGCTTACGGATCCAGGATTC",
            b"TTACGTAGCAAGCTTACCGATCCA",
        ];
        haps.sort();
        let mut reuse = PairHmm::new();
        reuse.load_read(&r);
        for h in &haps {
            let mut fresh = PairHmm::new();
            fresh.load_read(&r);
            let a = reuse.log10_likelihood(&r, h);
            assert_eq!(a, fresh.log10_likelihood(&r, h));
            assert!((a - log_space(&r, h)).abs() < 1e-9);
        }
    }
}
