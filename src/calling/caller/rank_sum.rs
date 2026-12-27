//! The rank-sum annotations: is a value lower in reads of the alternate alleles?
use crate::calling::number::java_fixed;
use crate::calling::read::{Op, Read};
use crate::calling::{cmath, jmath};

/// GATK 4.7 `ReadPosRankSumTest`: `isUsableRead` (soft-clipped span
/// overlaps `[vc_start, vc_end + 1]`) and `getReadPosition`, which locates
/// the site from the soft-clipped start (soft clips consume reference) and
/// counts the hard-clipped bases on both sides.
pub(super) fn read_position(r: &Read, vc_start: i64, vc_end: i64) -> Option<f64> {
    let lead_s = r.leading_soft_clip() as i64;
    let trail_s = r.trailing_soft_clip() as i64;
    let soft_start = r.start - lead_s;
    let soft_end = r.end() - 1 + trail_s;
    if soft_start > vc_end + 1 || soft_end < vc_start {
        return None;
    }
    if r.start == vc_end + 1 && r.cigar.iter().find(|c| c.0 != Op::S).map(|c| c.0) == Some(Op::I) {
        return Some(0.0);
    }
    if vc_start < soft_start {
        return None;
    }
    let (mut rd, mut rf) = (0usize, soft_start);
    let mut off = None;
    for &(o, l) in &r.cigar {
        let (frd, frf) = (rd, rf);
        if o.consumes_read() {
            rd += l as usize;
        }
        if o.consumes_ref() || o == Op::S {
            rf += i64::from(l);
        }
        if frf <= vc_start && vc_start < rf {
            off = Some(
                frd + if o.consumes_read() {
                    (vc_start - frf) as usize
                } else {
                    0
                },
            );
            break;
        }
    }
    let off = off? as i64;
    let left = i64::from(r.hard_left) + off;
    let right = r.seq.len() as i64 - 1 - off + i64::from(r.hard_right);
    Some(left.min(right) as f64)
}

/// GATK `MannWhitneyU.test(alt, ref, FIRST_DOMINATES).getZ()`: ranks are
/// Java floats; with fewer than 10 values on both sides the exact
/// permutation p-value is turned into a z-score through the inverse normal
/// CDF (commons-math `Erf.erfInv`).
pub(super) fn mann_whitney_z(alt: &[f64], refs: &[f64]) -> Option<f64> {
    let (n1, n2) = (alt.len(), refs.len());
    if n1 == 0 || n2 == 0 {
        return None;
    }
    let mut s1 = alt.to_vec();
    let mut s2 = refs.to_vec();
    s1.sort_by(|a, b| a.partial_cmp(b).unwrap());
    s2.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = n1 + n2;
    let mut vals = Vec::with_capacity(n);
    let mut series = Vec::with_capacity(n);
    let mut rank: Vec<f32> = Vec::with_capacity(n);
    let (mut i, mut j) = (0, 0);
    while vals.len() < n {
        let r = (vals.len() + 1) as f32;
        if i >= n1 {
            vals.push(s2[j]);
            series.push(2u8);
            j += 1;
        } else if j >= n2 || s1[i] <= s2[j] {
            vals.push(s1[i]);
            series.push(1);
            i += 1;
        } else {
            vals.push(s2[j]);
            series.push(2);
            j += 1;
        }
        rank.push(r);
    }
    let mut ties: Vec<usize> = Vec::new();
    let mut k = 0;
    while k < n {
        let mut r = rank[k];
        let mut count = 1;
        let mut m = k + 1;
        while m < n && vals[m] == vals[k] {
            r += rank[m];
            count += 1;
            m += 1;
        }
        if count > 1 {
            r /= count as f32;
            for x in &mut rank[k..k + count] {
                *x = r;
            }
            ties.push(count);
        }
        k += count;
    }
    let nties: f64 = ties
        .iter()
        .filter(|&&c| c != n)
        .map(|&c| jmath::pow(c as f64, 3.0) - c as f64)
        .sum();
    let mut r1: f32 = 0.0;
    for (r, &sr) in rank.iter().zip(&series) {
        if sr == 1 {
            r1 += *r;
        }
    }
    let u = f64::from(r1) - ((n1 * (n1 + 1)) as f64 / 2.0);
    let z = if n1 >= 10 || n2 >= 10 {
        let m = (n1 * n2) as f64 / 2.0;
        let correction = if nties == 0.0 { 0.0 } else { -0.5 };
        let sigma = (((n1 * n2) as f64 / 12.0)
            * ((n1 + n2 + 1) as f64 - nties / ((n1 + n2) * (n1 + n2 - 1)) as f64))
            .sqrt();
        (u - m - correction) / sigma
    } else {
        let p = permutation_p(&rank, n1, u);
        cmath::norm_inv(p)
    };
    if z.is_nan() { None } else { Some(z) }
}

/// GATK `MannWhitneyU.permutationTest`: over every assignment of n1 of the
/// ranks to the first series, the share with a smaller U, ties counted half.
pub(super) fn permutation_p(rank: &[f32], n1: usize, u: f64) -> f64 {
    let n = rank.len();
    let base = (n1 * (n1 + 1)) as f64 / 2.0;
    let mut hist: std::collections::BTreeMap<i64, u64> = std::collections::BTreeMap::new();
    let mut pick: Vec<usize> = (0..n1).collect();
    let mut total = 0u64;
    loop {
        let mut sum = 0.0f64;
        for &p in &pick {
            sum += f64::from(rank[p]);
        }
        let key = (2.0 * (sum - base) + 0.5).floor() as i64;
        *hist.entry(key).or_insert(0) += 1;
        total += 1;
        // Next combination in lexicographic order.
        let mut i = n1 as isize - 1;
        while i >= 0 && pick[i as usize] == n - n1 + i as usize {
            i -= 1;
        }
        if i < 0 {
            break;
        }
        let i = i as usize;
        pick[i] += 1;
        for k in i + 1..n1 {
            pick[k] = pick[k - 1] + 1;
        }
    }
    let tkey = (2.0 * u + 0.5).floor() as i64;
    let mut smaller = *hist.get(&tkey).unwrap_or(&0) as f64 / 2.0;
    for (&k, &c) in &hist {
        if k < tkey {
            smaller += c as f64;
        }
    }
    smaller / total as f64
}

pub fn read_index_at(r: &Read, pos: i64) -> Option<usize> {
    let mut rp = r.start;
    let mut q = 0usize;
    for &(o, l) in &r.cigar {
        let l = l as usize;
        match o {
            Op::M | Op::Eq | Op::X => {
                if pos >= rp && pos < rp + l as i64 {
                    return Some(q + (pos - rp) as usize);
                }
                rp += l as i64;
                q += l;
            }
            Op::D | Op::N => {
                if pos >= rp && pos < rp + l as i64 {
                    return None;
                }
                rp += l as i64;
            }
            Op::I | Op::S => q += l,
            _ => {}
        }
    }
    None
}

/// A z-score as text.
pub(super) fn fmt_rank(z: f64) -> String {
    if z.is_infinite() {
        return if z > 0.0 {
            "Infinity".into()
        } else {
            "-Infinity".into()
        };
    }
    // Java's %.3f keeps the sign of a value that rounds to zero.
    java_fixed(z, 3)
}
