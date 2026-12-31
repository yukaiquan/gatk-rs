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
    let z = if n1 >= 10 || n2 >= 10 {
        let u = f64::from(r1) - ((n1 * (n1 + 1)) as f64 / 2.0);
        let m = (n1 * n2) as f64 / 2.0;
        let correction = if nties == 0.0 { 0.0 } else { -0.5 };
        let sigma = (((n1 * n2) as f64 / 12.0)
            * ((n1 + n2 + 1) as f64 - nties / ((n1 + n2) * (n1 + n2 - 1)) as f64))
            .sqrt();
        (u - m - correction) / sigma
    } else {
        cmath::norm_inv(permutation_p(&rank, n1, r1))
    };
    if z.is_nan() { None } else { Some(z) }
}

/// GATK `MannWhitneyU.permutationTest`: over every assignment of n1 of the
/// ranks to the first series, the share with a smaller U than `r1`, the sum of
/// the ranks it has, ties counted half. GATK goes through the assignments;
/// here they are counted by their sum, one rank after the other.
fn permutation_p(rank: &[f32], n1: usize, r1: f32) -> f64 {
    /// Fewer than 10 values on both sides, and twice the sum of their ranks.
    const SIDE: usize = 9;
    const SUMS: usize = 2 * SIDE * (2 * SIDE + 1) + 1;
    // A rank is a whole number or, between tied values, a half one.
    let twice = |x: f32| (2.0 * x) as usize;
    // ways[k][s]: how many choices of k ranks have a sum of s / 2.
    let mut ways = [[0u32; SUMS]; SIDE + 1];
    ways[0][0] = 1;
    // The largest sum so far.
    let mut top = 0;
    for (i, &r) in rank.iter().enumerate() {
        let r = twice(r);
        for k in (1..=n1.min(i + 1)).rev() {
            let (fewer, more) = ways.split_at_mut(k);
            for (to, from) in more[0][r..=r + top].iter_mut().zip(&fewer[k - 1]) {
                *to += from;
            }
        }
        top += r;
    }
    let (ways, sum) = (&ways[n1], twice(r1));
    let count = |ways: &[u32]| f64::from(ways.iter().sum::<u32>());
    (count(&ways[..sum]) + f64::from(ways[sum]) / 2.0) / count(ways)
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

#[cfg(test)]
mod tests {
    use super::*;

    /// GATK's way: every choice of n1 ranks, one after the other.
    fn one_by_one(rank: &[f32], n1: usize, r1: f32) -> f64 {
        let (mut smaller, mut total) = (0.0, 0.0);
        for picked in 0u32..1 << rank.len() {
            if picked.count_ones() as usize != n1 {
                continue;
            }
            let ranks = rank.iter().enumerate();
            let sum: f32 = ranks
                .map(|(i, r)| if picked >> i & 1 == 1 { *r } else { 0.0 })
                .sum();
            total += 1.0;
            smaller += match sum.partial_cmp(&r1).unwrap() {
                std::cmp::Ordering::Less => 1.0,
                std::cmp::Ordering::Equal => 0.5,
                std::cmp::Ordering::Greater => 0.0,
            };
        }
        smaller / total
    }

    #[test]
    fn permutations_are_counted_as_gatk_does() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n) as usize
        };
        for _ in 0..200 {
            let (n1, n2) = (
                1 + rnd(9),
                1 + rnd(if cfg!(debug_assertions) { 5 } else { 9 }),
            );
            // Ranks with ties, each group with its mean.
            let mut rank: Vec<f32> = Vec::new();
            while rank.len() < n1 + n2 {
                let tied = (1 + rnd(3) * rnd(3)).min(n1 + n2 - rank.len());
                let mean = rank.len() as f32 + (tied + 1) as f32 / 2.0;
                rank.resize(rank.len() + tied, mean);
            }
            let mut of_alt: Vec<bool> = (0..n1 + n2).map(|i| i < n1).collect();
            for i in (1..n1 + n2).rev() {
                of_alt.swap(i, rnd(i as u64 + 1));
            }
            let r1 = rank.iter().zip(&of_alt);
            let r1 = r1.map(|(r, &alt)| if alt { *r } else { 0.0 }).sum();
            let (got, want) = (permutation_p(&rank, n1, r1), one_by_one(&rank, n1, r1));
            assert_eq!(got.to_bits(), want.to_bits(), "{rank:?} {n1} {r1}");
        }
        // The largest sums there are.
        let last: Vec<f32> = (1..=18).map(|r| r as f32).collect();
        assert_eq!(permutation_p(&last, 9, 126.0), 1.0 - 0.5 / 48620.0);
    }
}
