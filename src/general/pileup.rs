//! Pileups, activity profile, assembly-region partition and the reference
//! confidence model.
use super::read::{Op, Read};

pub const DEL: u8 = 1;
pub const BEFORE_DEL: u8 = 2;
pub const AFTER_DEL: u8 = 4;
pub const BEFORE_INS: u8 = 8;
pub const AFTER_INS: u8 = 16;
pub const NEXT_SOFT: u8 = 32;

#[derive(Clone, Copy, Debug)]
pub struct Elem {
    pub read: u32,
    /// Read offset of the base; for a deletion, of the base before it.
    pub offset: u32,
    pub base: u8,
    pub qual: u8,
    pub flags: u8,
}

pub struct Pileup {
    pub lo: i64,
    pub cols: Vec<Vec<Elem>>,
}

impl Pileup {
    /// Columns for reference positions [lo, hi).
    pub fn build(reads: &[Read], lo: i64, hi: i64) -> Self {
        let n = (hi - lo).max(0) as usize;
        let mut cols: Vec<Vec<Elem>> = vec![Vec::new(); n];
        for (ri, r) in reads.iter().enumerate() {
            if r.end() <= lo || r.start >= hi {
                continue;
            }
            let ops: Vec<(Op, u32)> = r
                .cigar
                .iter()
                .copied()
                .filter(|(o, _)| *o != Op::H)
                .collect();
            let mut rp = r.start;
            let mut q = 0usize;
            for k in 0..ops.len() {
                let (op, l) = ops[k];
                let l = l as usize;
                let prev = if k > 0 { Some(ops[k - 1].0) } else { None };
                let next = ops.get(k + 1).map(|x| x.0);
                match op {
                    Op::M | Op::Eq | Op::X => {
                        for i in 0..l {
                            let p = rp + i as i64;
                            if p >= lo && p < hi {
                                let mut f = 0u8;
                                if i == 0 {
                                    match prev {
                                        Some(Op::D) => f |= AFTER_DEL,
                                        Some(Op::I) => f |= AFTER_INS,
                                        Some(Op::S) => f |= NEXT_SOFT,
                                        _ => {}
                                    }
                                }
                                if i == l - 1 {
                                    match next {
                                        Some(Op::D) => f |= BEFORE_DEL,
                                        Some(Op::I) => f |= BEFORE_INS,
                                        Some(Op::S) => f |= NEXT_SOFT,
                                        _ => {}
                                    }
                                }
                                cols[(p - lo) as usize].push(Elem {
                                    read: ri as u32,
                                    offset: (q + i) as u32,
                                    base: r.seq[q + i],
                                    qual: r.qual[q + i],
                                    flags: f,
                                });
                            }
                        }
                        rp += l as i64;
                        q += l;
                    }
                    Op::D => {
                        for i in 0..l {
                            let p = rp + i as i64;
                            if p >= lo && p < hi {
                                cols[(p - lo) as usize].push(Elem {
                                    read: ri as u32,
                                    offset: q.saturating_sub(1) as u32,
                                    base: b'D',
                                    qual: 0,
                                    flags: DEL,
                                });
                            }
                        }
                        rp += l as i64;
                    }
                    Op::N => rp += l as i64,
                    Op::I | Op::S => q += l,
                    _ => {}
                }
            }
        }
        Self { lo, cols }
    }
    pub fn at(&self, pos: i64) -> &[Elem] {
        let i = pos - self.lo;
        if i < 0 || i as usize >= self.cols.len() {
            &[]
        } else {
            &self.cols[i as usize]
        }
    }
}

/// Drop the after-insertion and after-deletion marks at `pos`, as if the
/// reads had been clipped to start there.
pub fn clear_after_indel(p: &mut Pileup, pos: i64) {
    let i = pos - p.lo;
    if i >= 0 && (i as usize) < p.cols.len() {
        for e in &mut p.cols[i as usize] {
            e.flags &= !(AFTER_DEL | AFTER_INS);
        }
    }
}

/// GATK approximateLog10SumLog10 (1e-4 grid).
pub fn approx_sum(a: f64, b: f64) -> f64 {
    let low = a.min(b);
    let high = a.max(b);
    if low == f64::NEG_INFINITY {
        return high;
    }
    let d = high - low;
    high + if d < 8.0 {
        let grid = (d * 10000.0).round() * 0.0001;
        (1.0 + 10f64.powf(-grid)).log10()
    } else {
        0.0
    }
}

/// Reference-vs-any genotype likelihoods (alt copy count 0..=ploidy).
/// Returns (log10 GLs, counted depth).
pub fn ref_vs_any(obs: &[(bool, u8, bool)], ploidy: usize, min_q: u8) -> (Vec<f64>, usize) {
    let lp = (ploidy as f64).log10();
    let mut gl = vec![0.0; ploidy + 1];
    let mut n = 0usize;
    for &(is_alt, q, del) in obs {
        if !del && q <= min_q {
            continue;
        }
        n += 1;
        let qf = f64::from(q);
        let correct = (1.0 - 10f64.powf(-0.1 * qf)).log10();
        let wrong = -0.1 * qf + (1.0f64 / 3.0).log10();
        let (r, a) = if is_alt {
            (wrong, correct)
        } else {
            (correct, wrong)
        };
        gl[0] += r + lp;
        gl[ploidy] += a + lp;
        for (i, v) in gl.iter_mut().enumerate().take(ploidy).skip(1) {
            *v += approx_sum(r + ((ploidy - i) as f64).log10(), a + (i as f64).log10());
        }
    }
    let den = n as f64 * lp;
    for x in &mut gl {
        *x -= den;
    }
    (gl, n)
}

const PRE_ASSEMBLY_ALT: u8 = DEL | BEFORE_DEL | AFTER_DEL | BEFORE_INS | AFTER_INS | NEXT_SOFT;

/// Raw activity probability at one position.
pub fn activity_at(elems: &[Elem], ref_base: u8, ploidy: usize, min_bq: u8) -> f64 {
    if elems.is_empty() {
        return 0.0;
    }
    let obs: Vec<(bool, u8, bool)> = elems
        .iter()
        .map(|e| {
            let del = e.flags & DEL != 0;
            let alt = del || e.base != ref_base || e.flags & PRE_ASSEMBLY_ALT != 0;
            (alt, if del { 30 } else { e.qual }, del)
        })
        .collect();
    let (gl, _) = ref_vs_any(&obs, ploidy.max(2), min_bq);
    match crate::activity_posterior::from_snp_likelihoods(&gl) {
        Ok(p) => p.probability,
        Err(_) => 0.0,
    }
}

fn kernel(radius: usize, sigma: f64) -> Vec<f64> {
    let mut k: Vec<f64> = (0..=2 * radius)
        .map(|i| {
            let x = i as f64 - radius as f64;
            (-x * x / (2.0 * sigma * sigma)).exp()
        })
        .collect();
    let s: f64 = k.iter().sum();
    for x in &mut k {
        *x /= s;
    }
    k
}

/// GATK band-pass smoothing (max radius 50, sigma 17, adaptive kernel).
/// `p` covers contig positions [start, start+len); the result covers the same.
pub fn smooth(p: &[f64]) -> Vec<f64> {
    let (max_r, sigma) = (50usize, 17.0);
    let full = kernel(max_r, sigma);
    let mut r = 0;
    while r < max_r && full[max_r - r - 1] >= 1e-5 {
        r += 1;
    }
    let k = kernel(r, sigma);
    let n = p.len();
    let mut out = vec![0.0; n];
    for (i, &v) in p.iter().enumerate() {
        if v == 0.0 {
            continue;
        }
        let lo = i.saturating_sub(r);
        let hi = (i + r).min(n - 1);
        for j in lo..=hi {
            out[j] += v * k[j + r - i];
        }
    }
    out
}

#[derive(Clone, Copy, Debug)]
pub struct Region {
    pub start: i64,
    pub end: i64,
    pub padded_start: i64,
    pub padded_end: i64,
    pub active: bool,
}

/// Partition smoothed probabilities `p` (positions start..) into assembly
/// regions, GATK style: threshold 0.002, sizes 50..300, padding 100.
pub fn partition(p: &[f64], start: i64, contig_len: i64) -> Vec<Region> {
    let (threshold, min_size, max_size, padding) = (0.002, 50usize, 300usize, 100i64);
    let mut out = Vec::new();
    let mut off = 0usize;
    while off < p.len() {
        let active = p[off] > threshold;
        let available = (p.len() - off).min(max_size);
        let boundary = (0..available)
            .find(|&i| (p[off + i] > threshold) != active)
            .unwrap_or(available);
        let mut len = boundary;
        if active && boundary == max_size {
            let mut best = f64::INFINITY;
            for i in (min_size - 1..boundary).rev() {
                let j = off + i;
                if i > 0 && j + 1 < p.len() && p[j] < p[j - 1] && p[j] <= p[j + 1] && p[j] < best {
                    best = p[j];
                    len = i + 1;
                }
            }
        }
        let s = start + off as i64;
        let e = s + len as i64;
        out.push(Region {
            start: s,
            end: e,
            padded_start: (s - padding).max(0),
            padded_end: (e + padding).min(contig_len),
            active,
        });
        off += len;
    }
    out
}

/// GATK `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne`: with an
/// I or D in the CIGAR, inserted and soft-clipped bases are skipped, deleted
/// bases become `-` with quality 0, and the arrays are sized to the
/// reference bases plus soft clips (so they end in zero bytes).
fn gatk_one_to_one(r: &Read) -> (Vec<u8>, Vec<u8>) {
    if !r.cigar.iter().any(|c| matches!(c.0, Op::I | Op::D)) {
        return (r.seq.clone(), r.qual.clone());
    }
    let n: usize = r
        .cigar
        .iter()
        .filter(|c| c.0.consumes_ref() || c.0 == Op::S)
        .map(|c| c.1 as usize)
        .sum();
    let mut b = vec![0u8; n];
    let mut q = vec![0u8; n];
    let (mut lit, mut pad) = (0usize, 0usize);
    for &(o, l) in &r.cigar {
        let l = l as usize;
        if o.consumes_read() {
            if o.consumes_ref() {
                b[pad..pad + l].copy_from_slice(&r.seq[lit..lit + l]);
                q[pad..pad + l].copy_from_slice(&r.qual[lit..lit + l]);
                pad += l;
            }
            lit += l;
        } else if o.consumes_ref() {
            for _ in 0..l {
                b[pad] = b'-';
                pad += 1;
            }
        }
    }
    (b, q)
}

/// htsjdk `Nucleotide` bit masks (IUPAC); anything else is 0.
fn nuc_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => 0,
    }
}

fn mismatch_not_gap(read: u8, refb: u8) -> bool {
    nuc_mask(read) & nuc_mask(refb) == 0 && read != b'-'
}

/// GATK `ReferenceConfidenceModel.readHasNoPlausibleIdealsOfSize` bitset for
/// one read, computed from the first site at which it is asked (the result
/// is cached per read for the rest of the region).
fn indel_bits(r: &Read, read_start: usize, refs: &[u8], ref_start: usize, max: usize) -> Vec<bool> {
    let (rs, fs, mx) = (read_start as i64, ref_start as i64, max as i64);
    let rlen = r.seq.len() as i64;
    let mut bits = vec![false; r.seq.len().max(1) + max + 2];
    if rlen - rs < mx || refs.len() as i64 - fs < mx {
        return bits;
    }
    let secondary = rlen - mx;
    let (rb, rq) = gatk_one_to_one(r);
    let rbl = rb.len() as i64;
    if bits.len() < rb.len() + max + 2 {
        bits.resize(rb.len() + max + 2, false);
    }
    if rbl - rs <= mx {
        return bits;
    }
    let refl = refs.len() as i64;
    let (last, ref_shorter) = if rbl < refl - fs + rs + 1 {
        (rbl - mx, false)
    } else {
        (refl - fs + rs - mx + 1, true)
    };
    // Baseline mismatch sums.
    let n = (rbl - rs).min(refl - fs) as usize;
    let mut base = vec![0i64; n];
    let mut sum = 0i64;
    for i in (0..n).rev() {
        if mismatch_not_gap(rb[read_start + i], refs[ref_start + i]) {
            sum += i64::from(rq[read_start + i]);
        }
        base[i] = sum;
    }
    let global = base.first().copied().unwrap_or(0);
    for size in 1..=mx {
        for ins in [false, true] {
            let il = if ins { size } else { 0 };
            let dl = if ins { 0 } else { size };
            let nc = (rbl - rs - il).min(refl - fs - dl);
            let mut ro = nc + il - 1;
            let mut fo = nc + dl - 1;
            let mut q = 0i64;
            while ro >= 0 && fo >= 0 {
                let rbase = rb[(rs + ro) as usize];
                let fbase = refs[(fs + fo) as usize];
                if mismatch_not_gap(rbase, fbase) {
                    q += i64::from(rq[(rs + ro) as usize]);
                    if q > global {
                        break;
                    }
                }
                let site = ro.min(fo);
                if rb[(rs + site) as usize] != b'-'
                    && rs + site < last
                    && rs + site <= secondary
                    && base[site as usize] >= q
                {
                    bits[(rs + site) as usize] = true;
                }
                ro -= 1;
                fo -= 1;
            }
        }
    }
    let flip_to = if last <= secondary {
        last
    } else {
        secondary + 1
    };
    for b in bits.iter_mut().take(flip_to.max(0) as usize) {
        *b = !*b;
    }
    if last <= secondary && ref_shorter && last >= 1 {
        bits[(last - 1) as usize] = false;
    }
    bits
}

pub struct RefSite {
    pub pos: i64,
    pub dp: u32,
    pub pl: Vec<i32>,
    pub gq: i32,
    /// Reads matching the reference base and reads that do not.
    pub ad: (u32, u32),
}

/// Reference confidence at `pos` (GATK ReferenceConfidenceModel).
/// `refs` holds reference bases from `ref_lo`.
pub fn ref_confidence(
    elems: &[Elem],
    reads: &[Read],
    refs: &[u8],
    ref_lo: i64,
    pos: i64,
    ploidy: usize,
    cache: &mut [Option<Vec<bool>>],
) -> RefSite {
    let fs = (pos - ref_lo) as usize;
    let ref_base = refs[fs];
    let obs: Vec<(bool, u8, bool)> = elems
        .iter()
        .map(|e| {
            let del = e.flags & DEL != 0;
            // GATK isAltAfterAssembly (the reference model always passes
            // readsWereRealigned = true).
            let alt = del || e.base != ref_base;
            (alt, if del { 30 } else { e.qual }, del)
        })
        .collect();
    if std::env::var("GRS_POS")
        .ok()
        .and_then(|v| v.parse::<i64>().ok())
        == Some(pos)
    {
        for e in elems {
            let r = &reads[e.read as usize];
            eprintln!(
                "ELEM\t{}\t{}\t{}\t{}\t{}",
                String::from_utf8_lossy(&r.name),
                r.start,
                e.base as char,
                e.qual,
                e.flags
            );
        }
    }
    let (mut snp, used) = ref_vs_any(&obs, ploidy, 6);
    for i in 1..snp.len() {
        snp[i] = snp[i].min(snp[0]);
    }
    // GATK calcNReadsWithNoPlausibleIndelsReads.
    let mut ni = 0usize;
    for e in elems {
        if e.flags & (DEL | BEFORE_DEL | BEFORE_INS) != 0 {
            continue;
        }
        let ri = e.read as usize;
        let r = &reads[ri];
        // getCigarModifiedOffset: soft clips and reference-consuming bases.
        let off = (pos - (r.start - r.leading_soft_clip() as i64)) as usize;
        let bits = cache[ri].get_or_insert_with(|| indel_bits(r, off, refs, fs, 10));
        if bits.get(off).copied().unwrap_or(false) {
            ni += 1;
            if ni > 40 {
                ni = 40;
                break;
            }
        }
    }
    let n = ni.min(40) as f64;
    let no_indel = (1.0 - 10f64.powf(-4.5)).log10();
    let lp = (ploidy as f64).log10();
    let mut indel = vec![0.0; ploidy + 1];
    indel[0] = n * no_indel;
    for k in 1..=ploidy {
        let r = if k == ploidy {
            f64::NEG_INFINITY
        } else {
            no_indel + ((ploidy - k) as f64).log10()
        };
        indel[k] = n * (approx_sum(r, -4.5 + (k as f64).log10()) - lp);
    }
    let gap = |g: &[f64]| g[0] - g[1..].iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let gl = if gap(&indel) < gap(&snp) {
        &indel
    } else {
        &snp
    };
    let pl: Vec<i32> = gl
        .iter()
        .map(|g| (-10.0 * (g - gl[0])).round() as i32)
        .collect();
    let gq = pl[1..].iter().copied().min().unwrap_or(0);
    RefSite {
        pos,
        // Bases at or below the minimum quality are left out of DP and AD.
        dp: used as u32,
        pl,
        gq,
        ad: {
            let alt = obs.iter().filter(|o| o.0 && (o.2 || o.1 > 6)).count() as u32;
            (used as u32 - alt, alt)
        },
    }
}
