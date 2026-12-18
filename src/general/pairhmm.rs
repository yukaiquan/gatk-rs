//! Logless PairHMM (GATK LoglessPairHMM recurrence, double precision).

const INITIAL_CONDITION: f64 = 1.123_558_209_288_947_4e307; // 2^1020, as in GATK
const SCALE_LOG10: f64 = 307.050_595_577_260_8; // log10(2^1020)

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

pub struct PairHmm {
    m_prev: Vec<f64>,
    i_prev: Vec<f64>,
    d_prev: Vec<f64>,
    m_cur: Vec<f64>,
    i_cur: Vec<f64>,
    d_cur: Vec<f64>,
    trans: Vec<[f64; 6]>,
    match_p: Vec<f64>,
    mismatch_p: Vec<f64>,
}

impl Default for PairHmm {
    fn default() -> Self {
        Self::new()
    }
}

impl PairHmm {
    pub fn new() -> Self {
        Self {
            m_prev: Vec::new(),
            i_prev: Vec::new(),
            d_prev: Vec::new(),
            m_cur: Vec::new(),
            i_cur: Vec::new(),
            d_cur: Vec::new(),
            trans: Vec::new(),
            match_p: Vec::new(),
            mismatch_p: Vec::new(),
        }
    }

    /// Precompute per-read transition and emission tables.
    pub fn load_read(&mut self, read: &HmmRead) {
        let m = read.bases.len();
        self.trans.clear();
        self.match_p.clear();
        self.mismatch_p.clear();
        for i in 0..m {
            let ins = q_err(read.ins_gop[i]);
            let del = q_err(read.del_gop[i]);
            let mm = 1.0 - (ins + del).min(1.0);
            let gcp_err = q_err(read.gcp[i]);
            self.trans
                .push([mm, 1.0 - gcp_err, ins, gcp_err, del, gcp_err]);
            let q = read.base_quals[i];
            self.match_p.push(q_prob(q));
            self.mismatch_p.push(q_err(q) / 3.0);
        }
    }

    /// log10 P(read | haplotype); `load_read` must have been called for `read`.
    pub fn log10_likelihood(&mut self, read: &HmmRead, hap: &[u8]) -> f64 {
        let n = hap.len();
        let m = read.bases.len();
        if n == 0 || m == 0 {
            return f64::NEG_INFINITY;
        }
        for v in [
            &mut self.m_prev,
            &mut self.i_prev,
            &mut self.d_prev,
            &mut self.m_cur,
            &mut self.i_cur,
            &mut self.d_cur,
        ] {
            v.clear();
            v.resize(n + 1, 0.0);
        }
        let init = INITIAL_CONDITION / n as f64;
        for j in 0..=n {
            self.d_prev[j] = init;
        }
        for i in 0..m {
            let t = self.trans[i];
            let (mm, gm, mi, ii, md, dd) = (t[0], t[1], t[2], t[3], t[4], t[5]);
            let x = read.bases[i];
            let pm = self.match_p[i];
            let px = self.mismatch_p[i];
            self.m_cur[0] = 0.0;
            self.i_cur[0] = 0.0;
            self.d_cur[0] = 0.0;
            for j in 1..=n {
                let y = hap[j - 1];
                let prior = if x == y || x == b'N' || y == b'N' {
                    pm
                } else {
                    px
                };
                self.m_cur[j] = prior
                    * (self.m_prev[j - 1] * mm + self.i_prev[j - 1] * gm + self.d_prev[j - 1] * gm);
                self.i_cur[j] = self.m_prev[j] * mi + self.i_prev[j] * ii;
                self.d_cur[j] = self.m_cur[j - 1] * md + self.d_cur[j - 1] * dd;
            }
            std::mem::swap(&mut self.m_prev, &mut self.m_cur);
            std::mem::swap(&mut self.i_prev, &mut self.i_cur);
            std::mem::swap(&mut self.d_prev, &mut self.d_cur);
            // after the first row the deletion row no longer carries the initial condition
        }
        let mut sum = 0.0;
        for j in 1..=n {
            sum += self.m_prev[j] + self.i_prev[j];
        }
        if sum <= 0.0 || !sum.is_finite() {
            return log_space(read, hap);
        }
        sum.log10() - SCALE_LOG10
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
}
