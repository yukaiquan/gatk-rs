//! The samples of a combined record: calls, depths and likelihoods.
use crate::calling::genotype::{self, PlPlans};
use crate::calling::gvcf::{Rec, gt_ploidy, parse_int};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// One sample's values at a site.
pub(super) struct Sample<'a> {
    pub ploidy: usize,
    pub phased: bool,
    /// Its likelihoods in `Site::likelihoods`, if it has any.
    pub likelihoods: Option<usize>,
    /// Whether its record gives AD. Otherwise the depth all supports REF.
    pub has_ad: bool,
    pub dp: Option<&'a [u8]>,
    /// FORMAT DP of the record, which for a reference block is not `dp`.
    pub record_dp: Option<&'a [u8]>,
    pub sb: Option<[i64; 4]>,
    pub pgt: Option<&'a [u8]>,
    pub pid: Option<&'a [u8]>,
    pub ps: Option<&'a [u8]>,
    /// Whether the record gives GQ.
    pub has_gq: bool,
    /// GQ of a sample without PLs, which keeps it.
    pub gq: Option<&'a [u8]>,
    /// A diploid hom-ref call that has a GQ and no PLs.
    pub ref_quality: Option<i64>,
    /// Whether [`Sample::drop_if_empty`] left nothing of it.
    pub dropped: bool,
}

/// PLs that one or more samples of a site share, over the site's alleles.
/// Their minimum need not be 0: like GATK, dropping alleles leaves the other
/// PLs as they are, and what is computed from them rounds accordingly.
#[derive(Clone)]
pub(super) struct Likelihoods {
    pub ploidy: usize,
    pub pl: Vec<i64>,
    /// Whether a PL of the record, `<NON_REF>` included, is not 0.
    pub informative: bool,
}

impl Likelihoods {
    /// The PLs over the alleles `keep` (indices into the current alleles).
    pub fn over(&self, keep: &[usize], plans: &mut PlPlans) -> Self {
        let plan = plans.get(keep, self.ploidy);
        Self {
            ploidy: self.ploidy,
            pl: plan.iter().map(|&i| self.pl[i as usize]).collect(),
            informative: self.informative,
        }
    }
}

impl Sample<'_> {
    /// GATK `makeGenotypeCall` leaves nothing but a no-call of a sample
    /// without reads: not called non-ref in its record, GQ 0 and DP 0.
    pub fn drop_if_empty(&mut self, gq: Option<i64>) {
        if gq == Some(0) && self.record_dp.and_then(parse_int) == Some(0) {
            *self = Sample {
                likelihoods: None,
                has_ad: false,
                dp: None,
                record_dp: None,
                sb: None,
                pgt: None,
                pid: None,
                ps: None,
                gq: None,
                ref_quality: None,
                dropped: true,
                ..*self
            };
        }
    }
}

/// Where the FORMAT values a site needs are in a sample's column.
struct Places {
    /// For each place, the index into `KEYS`.
    key_at: Vec<Option<usize>>,
}

const KEYS: [&[u8]; 10] = [
    b"GT", b"PL", b"AD", b"DP", b"MIN_DP", b"SB", b"PGT", b"PID", b"PS", b"GQ",
];

impl Places {
    fn new(format: &[u8]) -> Self {
        let mut key_at: Vec<Option<usize>> = Vec::new();
        for k in format.split(|&b| b == b':') {
            let i = KEYS.iter().position(|x| *x == k);
            key_at.push(i.filter(|_| !key_at.contains(&i)));
        }
        Self { key_at }
    }

    /// The values of `KEYS` in `text`, leaving out missing ones.
    fn values<'a>(&self, text: &'a [u8]) -> [Option<&'a [u8]>; 10] {
        let mut v = [None; 10];
        for (x, k) in text.split(|&b| b == b':').zip(&self.key_at) {
            if let Some(k) = k
                && x != b"."
            {
                v[*k] = Some(x);
            }
        }
        v
    }
}

/// The FORMAT keys, with their places, that are not among [`KEYS`].
pub(super) fn other_keys(format: &[u8]) -> impl Iterator<Item = (usize, &[u8])> {
    let keys = format.split(|&b| b == b':').enumerate();
    keys.filter(|(_, k)| !KEYS.contains(k))
}

/// Hashes PL texts and ploidies (FxHash steps over 8 bytes at a time).
#[derive(Default)]
struct TextHasher(u64);

impl Hasher for TextHasher {
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }
    fn write(&mut self, bytes: &[u8]) {
        for c in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..c.len()].copy_from_slice(c);
            self.write_u64(u64::from_le_bytes(b));
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn write_usize(&mut self, v: usize) {
        self.write_u64(v as u64);
    }
}

pub(super) fn normalize_pl(pl: &mut [i64]) {
    let min = pl.iter().copied().min().unwrap_or(0);
    for x in pl {
        *x -= min;
    }
}

/// What the record gives for each sample, over its alleles without `<NON_REF>`.
pub(super) struct Inputs<'a> {
    pub samples: Vec<Sample<'a>>,
    pub likelihoods: Vec<Likelihoods>,
    /// Allelic depths, sample after sample.
    pub depths: Vec<i64>,
    /// GQ of the samples their records do not call non-ref.
    pub gqs: Vec<Option<i64>>,
    /// Whether a sample is called non-ref, with a GQ, but has no PLs.
    pub unsupported_call: bool,
}

type Shared<'a> = HashMap<(&'a [u8], usize), Option<usize>, BuildHasherDefault<TextHasher>>;

impl<'a> Inputs<'a> {
    /// `all` lists the alleles without `<NON_REF>`, out of the `n` of the record.
    pub fn read(rec: &'a Rec, n: usize, all: &[usize], plans: &mut PlPlans) -> Self {
        let places = Places::new(rec.format());
        let count = rec.sample_count();
        let mut inputs = Self {
            samples: Vec::with_capacity(count),
            likelihoods: Vec::new(),
            depths: Vec::with_capacity(count * all.len()),
            gqs: Vec::with_capacity(count),
            unsupported_call: false,
        };
        let mut shared = Shared::default();
        for text in rec.sample_texts() {
            inputs.add(places.values(text), n, all, &mut shared, plans);
        }
        inputs
    }

    /// Add a sample with these values of `KEYS`. Samples with the same PL text and
    /// ploidy share their likelihoods.
    fn add(
        &mut self,
        values: [Option<&'a [u8]>; 10],
        n: usize,
        all: &[usize],
        shared: &mut Shared<'a>,
        plans: &mut PlPlans,
    ) {
        let [gt, pl, ad, record_dp, min_dp, sb, pgt, pid, ps, gq] = values;
        let ploidy = gt
            .map(gt_ploidy)
            .or_else(|| {
                let count = pl?.split(|&b| b == b',').filter_map(parse_int).count();
                (1..=20).find(|&p| genotype::genotype_count(p, n) == count)
            })
            .unwrap_or(2);
        let likelihoods = pl.and_then(|text| {
            *shared.entry((text, ploidy)).or_insert_with(|| {
                let pl: Vec<i64> = text.split(|&b| b == b',').filter_map(parse_int).collect();
                let informative = pl.iter().any(|&x| x != 0);
                let plan = plans.get(all, ploidy).iter();
                let pl: Option<_> = plan.map(|&i| pl.get(i as usize).copied()).collect();
                self.likelihoods.push(Likelihoods {
                    ploidy,
                    pl: pl?,
                    informative,
                });
                Some(self.likelihoods.len() - 1)
            })
        });
        // GATK cleanupGenotypeAnnotations: MIN_DP becomes DP.
        let dp = min_dp.or(record_dp);
        let start = self.depths.len();
        self.depths.resize(start + all.len(), 0);
        let depths = &mut self.depths[start..];
        match ad {
            Some(ad) => {
                let mut wanted = all.iter().zip(depths).peekable();
                for (i, x) in ad.split(|&b| b == b',').enumerate() {
                    if let Some((_, d)) = wanted.next_if(|(a, _)| **a == i) {
                        *d = parse_int(x).unwrap_or(0);
                    }
                }
            }
            // Reference block: the block's minimum depth all supports REF.
            None => depths[0] = dp.and_then(parse_int).unwrap_or(0),
        }
        // Without PLs, a call with a GQ above 0 stands as the record has it.
        let quality = gq.and_then(parse_int).filter(|&q| q > 0);
        let quality = quality.filter(|_| likelihoods.is_none());
        let called = |with: fn(&[u8]) -> bool| {
            gt.is_some_and(|g| g.split(|&b| b == b'/' || b == b'|').all(with))
        };
        self.unsupported_call |=
            quality.is_some() && called(|a| a != b".") && !called(|a| a == b"0");
        self.samples.push(Sample {
            ploidy,
            phased: gt.is_some_and(|g| g.contains(&b'|')),
            likelihoods,
            has_ad: ad.is_some(),
            dp,
            record_dp,
            sb: sb.and_then(strand_table),
            pgt,
            pid,
            ps,
            has_gq: gq.is_some(),
            gq: gq.filter(|_| likelihoods.is_none()),
            dropped: false,
            ref_quality: quality.filter(|_| ploidy == 2 && called(|a| a == b"0")),
        });
        let uncalled = gt.is_none_or(|g| {
            g.split(|&b| b == b'/' || b == b'|')
                .all(|a| a == b"." || a == b"0")
        });
        self.gqs.push(gq.filter(|_| uncalled).and_then(parse_int));
    }
}

/// The four numbers of an SB value.
fn strand_table(text: &[u8]) -> Option<[i64; 4]> {
    let mut x = text.split(|&b| b == b',').filter_map(parse_int);
    let table = [x.next()?, x.next()?, x.next()?, x.next()?];
    x.next().is_none().then_some(table)
}
