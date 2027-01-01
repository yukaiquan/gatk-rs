//! The alleles of a merged variant record.
use super::sample::IntList;
use crate::calling::genotype::genotype_count;
use crate::calling::gvcf::{NON_REF, OLD_SPAN_DEL, Rec, parse_int};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(in crate::calling) enum Kind {
    Start,
    Span,
    Block,
}

/// An input's variant record at a site, and its alleles as indices into the site's.
pub(super) struct Variant<'a> {
    pub rec: &'a Rec,
    pub kind: Kind,
    pub alleles: Vec<usize>,
}

/// The distinct alleles at a site, written against its longest REF.
pub(super) struct SiteAlleles {
    alleles: Vec<Vec<u8>>,
}

impl SiteAlleles {
    pub const REF: usize = 0;
    pub const NON_REF: usize = 1;
    /// An allele that takes no part in the merge.
    const NONE: usize = usize::MAX;

    pub fn new(ref_allele: Vec<u8>) -> Self {
        Self {
            alleles: vec![ref_allele, NON_REF.to_vec()],
        }
    }

    fn is(&self, a: usize, allele: &[u8]) -> bool {
        self.alleles.get(a).is_some_and(|x| x == allele)
    }

    pub fn bytes(&self, a: usize) -> &[u8] {
        &self.alleles[a]
    }

    /// The index of allele `a` followed by `suffix`, added if it is new.
    fn index(&mut self, a: &[u8], suffix: std::ops::Range<usize>) -> usize {
        let tail = &self.alleles[Self::REF][suffix];
        let found = self
            .alleles
            .iter()
            .position(|x| x.len() == a.len() + tail.len() && x.starts_with(a) && x.ends_with(tail));
        if let Some(i) = found {
            return i;
        }
        let new = [a, tail].concat();
        self.alleles.push(new);
        self.alleles.len() - 1
    }

    /// The record's alleles over the site's REF. In a record from upstream, a
    /// deletion becomes `*` and any other ALT, over before this position,
    /// drops out (GATK `replaceWithNoCallsAndDels`).
    pub fn remap(&mut self, r: &Rec, kind: Kind) -> Vec<usize> {
        self.remap_alleles(r.ref_allele().len(), r.alts(), kind)
    }

    fn remap_alleles<'a>(
        &mut self,
        ref_len: usize,
        alts: impl Iterator<Item = &'a [u8]>,
        kind: Kind,
    ) -> Vec<usize> {
        let mut v = vec![Self::REF];
        let site_len = self.alleles[Self::REF].len();
        for a in alts {
            let symbolic = a.first() == Some(&b'<');
            v.push(if a == NON_REF {
                Self::NON_REF
            } else if kind == Kind::Span {
                if symbolic || a.len() < ref_len {
                    self.index(b"*", 0..0)
                } else {
                    Self::NONE
                }
            } else if symbolic || a == b"*" {
                self.index(a, 0..0)
            } else {
                self.index(a, ref_len.min(site_len)..site_len)
            });
        }
        v
    }

    /// The merged alleles, as indices into the site's.
    pub fn merge(&mut self, variants: &[Option<Variant>]) -> Vec<usize> {
        // ALT order: first appearance, walking the records from the most
        // recently handed out to the oldest (GATK collects the overlapping
        // records back to front); <NON_REF> last.
        let mut order: Vec<&Variant> = variants.iter().flatten().collect();
        order.sort_by_key(|v| std::cmp::Reverse(v.rec.seq));
        let mut merged: Vec<usize> = vec![Self::REF];
        for v in &order {
            for &a in &v.alleles[1..] {
                if a != Self::NONE && a != Self::NON_REF && !merged[1..].contains(&a) {
                    merged.push(a);
                }
            }
        }
        // A variant from upstream always brings `*`, even without a deletion:
        // GATK asks for a spanning record of mixed type, which one with an
        // ALT and <NON_REF> is. So does the way GATK 3 wrote `*`.
        let old_star = |v: &Variant| v.alleles.iter().any(|&a| self.is(a, OLD_SPAN_DEL));
        if order.iter().any(|v| v.kind == Kind::Span || old_star(v)) {
            let star = self.index(b"*", 0..0);
            if !merged.contains(&star) {
                merged.push(star);
            }
        }
        merged.push(Self::NON_REF);
        merged
    }

    /// GATK `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF`: the
    /// source allele behind each merged allele, `<NON_REF>` when there is none.
    /// When the sample's remapped alleles hold more than one `*` (a deletion
    /// turned into `*` beside an existing `*`), the merged `*` takes the one
    /// whose hom-alt PL is lowest (`indexOfBestDel`, first on ties).
    pub fn relevant_alleles(
        &self,
        merged: &[usize],
        remapped: &[usize],
        pl: Option<&IntList>,
        ploidy: usize,
        map: &mut Vec<usize>,
    ) {
        let star = |a: usize| self.is(a, b"*");
        let nr = remapped
            .iter()
            .position(|&a| a == Self::NON_REF)
            .unwrap_or(0);
        let spans = remapped.iter().filter(|&&a| star(a)).count();
        for (i, &a) in merged.iter().enumerate() {
            if i == 0 {
                map.push(0);
                continue;
            }
            if spans > 1
                && star(a)
                && let Some(pl) = pl
            {
                let best = (0..remapped.len())
                    .filter(|&j| star(remapped[j]))
                    .min_by_key(|&j| {
                        let hom = genotype_count(ploidy, j + 1) - 1;
                        pl.get(hom).and_then(parse_int).unwrap_or(i64::MAX)
                    });
                map.push(best.unwrap_or(nr));
                continue;
            }
            map.push(remapped.iter().position(|&x| x == a).unwrap_or(nr));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::combine::sample::tests::int_list;

    #[test]
    fn merged_span_del_takes_the_best_of_two() {
        // A deletion remapped to "*" beside an existing "*": GATK takes the
        // one with the lower hom-alt PL (here the second, 461 < 470).
        let site = SiteAlleles {
            alleles: vec![b"G".to_vec(), NON_REF.to_vec(), b"*".to_vec()],
        };
        let map = |pl: Option<&IntList>| {
            let mut m = Vec::new();
            site.relevant_alleles(&[0, 2, 1], &[0, 2, 2, 1], pl, 2, &mut m);
            m
        };
        let pl = int_list("1389,547,470,553,0,461,1280,540,543,1231");
        assert_eq!(map(Some(&pl)), vec![0, 2, 3]);
        assert_eq!(map(None), vec![0, 1, 3]);
    }

    #[test]
    fn only_deletions_span() {
        // Seen in a 100-sample cohort: past its first base, a record with a
        // deletion and an insertion is only the deletion.
        let mut site = SiteAlleles::new(b"T".to_vec());
        let ids = site.remap_alleles(
            7,
            [&b"T"[..], b"TGTAGATCTGGCTA", NON_REF].into_iter(),
            Kind::Span,
        );
        assert_eq!(ids, [0, 2, SiteAlleles::NONE, 1]);
        let mut map = Vec::new();
        site.relevant_alleles(&[0, 2, 1], &ids, None, 2, &mut map);
        assert_eq!(map, [0, 1, 3]);
    }
}
