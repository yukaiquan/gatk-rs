//! The samples of a combined record: calls, depths and likelihoods.
use crate::calling::genotype::{self, PlPlans};
use crate::calling::gvcf::{Rec, gt_ploidy, parse_gq, parse_int};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// A genotype's alleles, `None` for a missing one; a no-call has none.
pub(super) type Alleles = Vec<Option<usize>>;

/// One sample's values at a site, after GATK has taken them over from the record.
pub(super) struct Sample<'a> {
    pub ploidy: usize,
    pub phased: bool,
    /// The alleles it is called with, as indices into the record's alleles
    /// without `<NON_REF>`. `None` for a no-call, as CombineGVCFs writes them.
    pub called: Option<Alleles>,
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
    pub gq: Option<i64>,
    /// Whether [`Sample::drop_values`] left nothing of it.
    pub dropped: bool,
}

/// PLs that one or more samples of a site share, over the site's alleles.
/// Their minimum need not be 0: like GATK, dropping alleles leaves the other
/// PLs as they are, and what is computed from them rounds accordingly.
#[derive(Clone)]
pub(super) struct Likelihoods {
    pub ploidy: usize,
    pub pl: Vec<i64>,
}

impl Likelihoods {
    /// The PLs over the alleles `keep` (indices into the current alleles).
    pub fn over(&self, keep: &[usize], plans: &mut PlPlans) -> Self {
        let plan = plans.get(keep, self.ploidy);
        Self {
            ploidy: self.ploidy,
            pl: plan.iter().map(|&i| self.pl[i as usize]).collect(),
        }
    }
}

/// Whether all alleles are REF.
pub(super) fn hom_ref(alleles: &[Option<usize>]) -> bool {
    alleles.iter().all(|a| *a == Some(0))
}

impl Sample<'_> {
    /// Whether it is a no-call or called hom-ref, without any confidence.
    pub fn is_unsure(&self) -> bool {
        self.gq == Some(0) && self.called.as_deref().is_none_or(hom_ref)
    }

    /// GATK `makeGenotypeCall` leaves nothing but a no-call of a sample that
    /// is unsure and has no reads.
    pub fn drop_if_empty(&mut self) {
        if self.is_unsure() && self.record_dp.and_then(parse_int) == Some(0) {
            self.drop_values();
        }
    }

    fn drop_values(&mut self) {
        *self = Sample {
            called: None,
            likelihoods: None,
            has_ad: false,
            dp: None,
            record_dp: None,
            sb: None,
            pgt: None,
            pid: None,
            ps: None,
            gq: None,
            dropped: true,
            ..*self
        };
    }

    /// The GQ of a diploid hom-ref call without likelihoods. GATK takes the
    /// likelihoods from it.
    pub fn ref_quality(&self) -> Option<i64> {
        let called = self.called.as_deref()?;
        let usable = self.likelihoods.is_none() && self.ploidy == 2 && hom_ref(called);
        self.gq.filter(|_| usable)
    }
}

/// Where the FORMAT values a site needs are in a sample's column.
pub(super) struct Places {
    /// For each place, the index into `KEYS`.
    key_at: Vec<Option<usize>>,
}

const KEYS: [&[u8]; 10] = [
    b"GT", b"PL", b"AD", b"DP", b"MIN_DP", b"SB", b"PGT", b"PID", b"PS", b"GQ",
];

impl Places {
    pub fn new(format: &[u8]) -> Self {
        let mut key_at: Vec<Option<usize>> = Vec::new();
        for k in format.split(|&b| b == b':') {
            let i = KEYS.iter().position(|x| *x == k);
            key_at.push(i.filter(|_| !key_at.contains(&i)));
        }
        Self { key_at }
    }

    /// The values of `KEYS` in `text`, leaving out missing ones. A GT of `.`
    /// is that of a haploid sample.
    pub fn values<'a>(&self, text: &'a [u8]) -> [Option<&'a [u8]>; 10] {
        let mut v = [None; 10];
        for (x, k) in text.split(|&b| b == b':').zip(&self.key_at) {
            if let Some(k) = k
                && (x != b"." || *k == 0)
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
}

/// Likelihoods that samples with one PL text and ploidy share, by their place,
/// and what the text says before `<NON_REF>` is left out.
#[derive(Clone, Copy)]
struct SharedPl {
    place: usize,
    /// Whether a PL is not 0.
    informative: bool,
    /// The PL of hom-ref.
    hom_ref: i64,
}

type Shared<'a> = HashMap<(&'a [u8], usize), Option<SharedPl>, BuildHasherDefault<TextHasher>>;

/// A list of integers. As in htsjdk, one entry that is none spoils it.
fn int_list(text: &[u8]) -> Option<Vec<i64>> {
    text.split(|&b| b == b',').map(parse_int).collect()
}

/// The alleles of a GT, `None` for a no-call.
fn gt_alleles(gt: &[u8]) -> Option<Alleles> {
    if gt.iter().all(|b| matches!(b, b'.' | b'/' | b'|')) {
        return None;
    }
    let one = |a: &[u8]| parse_int(a).and_then(|a| usize::try_from(a).ok());
    Some(gt.split(|b| matches!(b, b'/' | b'|')).map(one).collect())
}

impl<'a> Inputs<'a> {
    /// `all` lists the alleles without `<NON_REF>`, out of the `n` of the record.
    pub fn read(rec: &'a Rec, n: usize, all: &[usize], plans: &mut PlPlans) -> Self {
        let places = Places::new(rec.format());
        let count = rec.sample_count();
        let mut inputs = Self {
            samples: Vec::with_capacity(count),
            likelihoods: Vec::new(),
            depths: Vec::with_capacity(count * all.len()),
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
                let count = int_list(pl?)?.len();
                (1..=20).find(|&p| genotype::genotype_count(p, n) == count)
            })
            .unwrap_or(2);
        let pl = pl.and_then(|text| {
            *shared.entry((text, ploidy)).or_insert_with(|| {
                let pl = int_list(text)?;
                let plan = plans.get(all, ploidy).iter();
                let over: Option<_> = plan.map(|&i| pl.get(i as usize).copied()).collect();
                self.likelihoods.push(Likelihoods { ploidy, pl: over? });
                Some(SharedPl {
                    place: self.likelihoods.len() - 1,
                    informative: pl.iter().any(|&x| x != 0),
                    hom_ref: pl[0],
                })
            })
        });
        // GATK cleanupGenotypeAnnotations: MIN_DP becomes DP.
        let dp = min_dp.or(record_dp);
        let start = self.depths.len();
        self.depths.resize(start + all.len(), 0);
        let depths = &mut self.depths[start..];
        let ad = ad.filter(|ad| ad.split(|&b| b == b',').all(|x| parse_int(x).is_some()));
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
        let mut sample = Sample {
            ploidy,
            phased: gt.is_some_and(|g| g.contains(&b'|')),
            called: gt.and_then(gt_alleles),
            likelihoods: pl.map(|x| x.place),
            has_ad: ad.is_some(),
            dp,
            record_dp,
            sb: sb.and_then(strand_table),
            pgt,
            pid,
            ps,
            gq: gq.and_then(parse_gq),
            dropped: false,
        };
        // GATK `mergeRefConfidenceGenotypes`: a sample whose record says
        // anything keeps its call. One with GQ 0 must have a hom-ref PL above 0.
        if pl.is_some_and(|x| x.informative) || sample.gq.is_some_and(|gq| gq > 0) {
            sample.drop_if_empty();
            if sample.gq == Some(0) && pl.is_none_or(|x| x.hom_ref == 0) {
                sample.called = None;
            }
            for a in sample.called.iter_mut().flatten().flatten() {
                // An allele that is left out, `<NON_REF>`, counts as REF.
                *a = all.iter().position(|x| x == a).unwrap_or(0);
            }
        } else {
            sample.called = None;
        }
        self.samples.push(sample);
    }
}

/// The four numbers of an SB value.
fn strand_table(text: &[u8]) -> Option<[i64; 4]> {
    let mut x = text.split(|&b| b == b',').filter_map(parse_int);
    let table = [x.next()?, x.next()?, x.next()?, x.next()?];
    x.next().is_none().then_some(table)
}
