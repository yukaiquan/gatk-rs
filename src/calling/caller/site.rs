//! One variant site of a region: alleles, genotype, annotations.
use super::phase::PhaseHaps;
use super::rank_sum::{fmt_rank, mann_whitney_z, read_index_at, read_position};
use super::{CallConfig, Emit, Hap, VarRecord};
use crate::calling::align::Event;
use crate::calling::annotation::{MAX_QD, fisher_strand, format_qd, strand_odds_ratio};
use crate::calling::genotype::{self, AlleleKind};
use crate::calling::gvcf::known::Event as Given;
use crate::calling::jmath;
use crate::calling::number::{format_vcf_double, java_fixed};
use crate::calling::read::Read;

/// What all sites of a region are called from.
pub(super) struct Evidence<'a> {
    /// Where the window starts: haplotypes and `reference` begin there.
    pub start: i64,
    pub reference: &'a [u8],
    /// Sorted by length, then bases.
    pub haps: &'a [Hap],
    pub reads: &'a [Read],
    /// Per read and haplotype, log10.
    pub likelihoods: &'a [Vec<f64>],
    /// Reads that count for depth and mapping quality only.
    pub aside: &'a [Read],
    /// Alleles to write in any case.
    pub given: &'a [Given],
    pub cfg: &'a CallConfig,
}

/// The alleles at a site, the reference first; `*` is an upstream deletion.
struct SiteAlleles {
    alleles: Vec<Vec<u8>>,
    /// The allele of each haplotype, `None` if it was left out.
    of_haplotype: Vec<Option<usize>>,
}

struct Genotype {
    /// Empty for a no-call.
    gt: Vec<usize>,
    gq: i32,
    pl: Vec<i32>,
}

impl Evidence<'_> {
    /// Call the site at offset `p` of the window. `upstream` holds the spans of the
    /// deletions written so far, first and last position counted from 1.
    pub fn genotype_site(
        &self,
        p: usize,
        upstream: &mut Vec<(i64, i64)>,
    ) -> Option<(VarRecord, PhaseHaps)> {
        let ploidy = self.cfg.ploidy;
        let mut site = self.site_alleles(p)?;
        let merged_alleles = site.alleles.len();
        prune_alleles(
            &mut site.alleles,
            &mut site.of_haplotype,
            self.haps,
            ploidy,
            self.cfg.max_genotype_count,
        );
        let alleles = &site.alleles;
        let na = alleles.len();
        let gvcf = self.cfg.variants_only.is_none();
        // With <NON_REF>, which GATK counts here. Only a haploid sample can have this
        // many alleles left: from ploidy 2 on, fewer make too many genotypes.
        let all = na + usize::from(gvcf);
        if all > genotype::MAX_ALLELES {
            return None;
        }
        let ref_len = alleles[0].len();
        let pos = self.start + p as i64;
        // The reads that count reach within two bases of the reference allele.
        let near = |r: &Read| r.end() > pos - 2 && r.start < pos + ref_len as i64 + 2;
        let (reads, likelihoods) = self.allele_likelihoods(&site, near);
        // GATK stores genotype likelihoods as integer PLs; later steps (QUAL,
        // allele subsetting) read them back as PL / -10.
        let gl = through_pls(&genotype_likelihoods(&likelihoods, all, ploidy));
        // GATK `calculateGenotypes`: past the largest number of alternate alleles
        // the frequencies are computed for the most likely ones only, which are
        // also the only ones that can be written.
        let considered = most_likely_alleles(&gl, na, all, ploidy, self.cfg.max_alt_alleles);
        let af = self.allele_frequency(alleles, &considered, &gl);
        let covered = upstream.iter().any(|&(s, e)| s < pos + 1 && pos < e);
        let forced = self.forced(alleles);
        let subset = match self.cfg.variants_only {
            None => written_alleles(alleles, &considered, &af, covered),
            Some(least) => plausible_alleles(alleles, &considered, &af, covered, least, &forced),
        };
        let Subset {
            mut kept,
            mle,
            monomorphic,
        } = subset;
        // GATK keeps to the other one with -ERC, where it writes PLs at every site.
        let log10_p = match monomorphic && !gvcf {
            true => jmath::log10_one_minus_pow10(af.log10_p_no_variant),
            false => af.log10_p_no_variant,
        };
        // Without what Java calls -0.0.
        let qual = -10.0 * (log10_p + 0.0) + 0.0;
        let low = self.cfg.variants_only.is_some_and(|least| qual < least);
        let emit = match gvcf {
            true => Emit::Variants,
            false => self.cfg.emit,
        };
        let uncalled = (monomorphic && emit == Emit::Variants) || low;
        if uncalled && emit != Emit::Active && !forced.contains(&true) {
            return None;
        }
        // Nothing but a deletion that began before.
        if emit != Emit::Active && matches!(kept[..], [_, a] if !gvcf && alleles[a] == b"*") {
            return None;
        }
        let lengths = kept[1..].iter().map(|&a| alleles[a].len());
        // <NON_REF> counts as no base.
        record_deletions(upstream, pos + 1, ref_len, lengths.chain(gvcf.then_some(0)));
        let written: Vec<Vec<u8>> = kept.iter().map(|&a| alleles[a].clone()).collect();
        if gvcf {
            kept.push(na); // <NON_REF>
        }
        // GATK `makeAnnotatedCall`: alleles that lost one of their number are
        // trimmed to what the rest needs.
        let out_alleles = if written.len() == merged_alleles || written.len() == 1 {
            written.clone()
        } else {
            reverse_trim(&written)
        };
        let call = call_genotype(&gl, all, &kept, ploidy, gvcf);
        let mut annotations = Annotations::new(kept.len(), gvcf);
        let ref_end = pos + ref_len as i64 - 1;
        for (r, v) in reads.iter().zip(&likelihoods) {
            annotations.add(r, v, &kept, (pos, ref_end));
        }
        // GATK `prepareReadAlleleLikelihoodsForAnnotation` adds the reads set
        // aside, with equal likelihoods: depth and mapping quality only.
        for r in self.aside.iter().filter(|r| near(r)) {
            annotations.add_depth(r);
            // With the reference alone every read is informative, these too.
            if kept.len() == 1 {
                annotations.ad[0] += 1;
            }
        }
        let phase_haps = self.phase_haps(p, &site, &kept, &out_alleles);
        let (info, draws_qd) = match gvcf {
            true => (annotations.info(&call.gt, ploidy, &mle), false),
            false if kept.len() == 1 => (annotations.quiet_info(ploidy), false),
            false => annotations.final_info(&call.gt, ploidy, &mle, log10_p),
        };
        let record = VarRecord {
            pos,
            ref_allele: out_alleles[0].clone(),
            alts: out_alleles[1..].to_vec(),
            qual,
            info,
            dp: annotations.ad.iter().sum(),
            ad: annotations.ad,
            sb: annotations.sb,
            gt: call.gt,
            gq: call.gq,
            pl: call.pl,
            phase: None,
            draws_qd,
            low,
        };
        Some((record, phase_haps))
    }

    /// GATK `allelesConsistentWithGivenAlleles`: whether each allele is to be written in any
    /// case. An allele of the region counts wherever it is given.
    fn forced(&self, alleles: &[Vec<u8>]) -> Vec<bool> {
        let size = |r: &[u8], a: &[u8]| a.len() as i64 - r.len() as i64;
        let (reference, alts) = alleles.split_first().expect("the reference allele");
        let like = |a: &Vec<u8>| {
            self.given.iter().any(|x| {
                let n = a.len().min(x.alt.len());
                size(reference, a) == size(&x.reference, &x.alt) && a[..n] == x.alt[..n]
            })
        };
        [false].into_iter().chain(alts.iter().map(like)).collect()
    }

    /// Merge the alleles that start at `p`.
    ///
    /// GATK `getVariantsFromActiveHaplotypes` visits haplotypes sorted by
    /// length, then bases, and adds each event overlapping p the first time
    /// it is seen; an upstream deletion spanning p becomes "*" in that same
    /// pass, so "*" takes its place among the alt alleles in haplotype order.
    fn site_alleles(&self, p: usize) -> Option<SiteAlleles> {
        let here: Vec<Option<&Event>> = self
            .haps
            .iter()
            .map(|h| h.events.iter().find(|e| e.pos == p))
            .collect();
        let ref_len = here.iter().flatten().map(|e| e.ref_allele.len()).max()?;
        let ref_allele = self.reference[p..p + ref_len].to_vec();
        let mut alleles: Vec<Vec<u8>> = vec![ref_allele.clone()];
        let mut index_of = |allele: Vec<u8>| match alleles.iter().position(|x| *x == allele) {
            Some(i) => i,
            None => {
                alleles.push(allele);
                alleles.len() - 1
            }
        };
        let of_haplotype = self
            .haps
            .iter()
            .zip(here)
            .map(|(hap, event)| {
                let spans = |e: &Event| e.is_deletion() && e.pos < p && e.ref_end() > p;
                Some(match event {
                    Some(e) => {
                        let mut allele = e.alt_allele.clone();
                        allele.extend_from_slice(&ref_allele[e.ref_allele.len()..]);
                        index_of(allele)
                    }
                    None if hap.events.iter().any(spans) => index_of(b"*".to_vec()),
                    None => 0,
                })
            })
            .collect();
        if alleles.len() < 2 || (alleles.len() == 2 && alleles[1] == b"*") {
            return None;
        }
        Some(SiteAlleles {
            alleles,
            of_haplotype,
        })
    }

    /// The reads near the site and their likelihood given each allele, <NON_REF> last
    /// if it is wanted.
    fn allele_likelihoods(
        &self,
        site: &SiteAlleles,
        near: impl Fn(&Read) -> bool,
    ) -> (Vec<&Read>, Vec<Vec<f64>>) {
        let na = site.alleles.len();
        self.reads
            .iter()
            .zip(self.likelihoods)
            .filter(|(r, _)| near(r))
            .map(|(r, by_haplotype)| {
                let mut v = vec![f64::NEG_INFINITY; na];
                for (allele, lk) in site.of_haplotype.iter().zip(by_haplotype) {
                    if let Some(a) = *allele {
                        v[a] = v[a].max(*lk);
                    }
                }
                if self.cfg.variants_only.is_none() {
                    let best = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    v.push(if na == 1 {
                        f64::NAN
                    } else {
                        non_ref_likelihood(v.iter().copied(), best)
                    });
                }
                (r, v)
            })
            .unzip()
    }

    /// The allele frequencies among the alleles `considered`.
    fn allele_frequency(
        &self,
        alleles: &[Vec<u8>],
        considered: &[usize],
        gl: &[f64],
    ) -> genotype::AfResult {
        let (ploidy, na) = (self.cfg.ploidy, alleles.len());
        let ref_len = alleles[0].len();
        let some: Vec<&[u8]> = considered.iter().map(|&a| &alleles[a][..]).collect();
        let gvcf = self.cfg.variants_only.is_none();
        let kinds = allele_kinds(&some, gvcf);
        if considered.len() == na {
            return genotype::allele_frequency(&kinds, ref_len, &[(ploidy, gl)], self.cfg.priors);
        }
        let non_ref = gvcf.then_some(na);
        let used: Vec<usize> = considered.iter().copied().chain(non_ref).collect();
        let gl = subset_likelihoods(gl, na + usize::from(gvcf), &used, ploidy);
        let gl = through_pls(&scaled(&gl));
        genotype::allele_frequency(&kinds, ref_len, &[(ploidy, &gl)], self.cfg.priors)
    }

    /// Haplotype sets for physical phasing.
    fn phase_haps(
        &self,
        p: usize,
        site: &SiteAlleles,
        kept: &[usize],
        out_alleles: &[Vec<u8>],
    ) -> PhaseHaps {
        let called: Vec<usize> = (0..self.haps.len())
            .filter(|&h| site.of_haplotype[h].is_some_and(|a| kept.contains(&a)))
            .collect();
        let site_alts: Vec<&Vec<u8>> = out_alleles[1..].iter().filter(|a| *a != b"*").collect();
        let with_alt = match site_alts[..] {
            [alt] => {
                let has = |h: &usize| {
                    let events = &self.haps[*h].events;
                    events.iter().any(|e| e.pos == p && e.alt_allele == *alt)
                };
                (0..self.haps.len()).filter(has).collect()
            }
            _ => Vec::new(),
        };
        PhaseHaps { called, with_alt }
    }
}

/// The kinds of the alleles, and of <NON_REF> after them if it is there.
fn allele_kinds(alleles: &[&[u8]], non_ref: bool) -> Vec<AlleleKind> {
    let mut kinds = vec![AlleleKind::Ref];
    kinds.extend(alleles[1..].iter().map(|a| {
        if *a == b"*" {
            AlleleKind::SpanDel
        } else if a.len() == alleles[0].len() {
            AlleleKind::Snp
        } else {
            AlleleKind::Indel
        }
    }));
    kinds.extend(non_ref.then_some(AlleleKind::NonRef));
    kinds
}

/// GATK `updateNonRefAlleleLikelihoods`: the median of the concrete likelihoods
/// strictly below the best, or the best itself when there are none.
fn non_ref_likelihood(concrete: impl Iterator<Item = f64>, best: f64) -> f64 {
    let mut rest: Vec<f64> = concrete.filter(|&x| x < best).collect();
    let m = median(&mut rest);
    if m.is_nan() { best } else { m }
}

/// commons-math `Median` (Percentile 50, LEGACY estimation).
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return v[0];
    }
    let pos = 50.0 * (n as f64 + 1.0) / 100.0;
    let fpos = pos.floor();
    let dif = pos - fpos;
    if pos < 1.0 {
        return v[0];
    }
    if pos >= n as f64 {
        return v[n - 1];
    }
    let i = fpos as usize;
    let (lower, upper) = (v[i - 1], v[i]);
    lower + dif * (upper - lower)
}

/// Round-trip likelihoods through integer PLs.
fn through_pls(gl: &[f64]) -> Vec<f64> {
    genotype::to_pls(gl)
        .iter()
        .map(|&p| f64::from(p) / -10.0)
        .collect()
}

/// The likelihoods with the best one at 0.
fn scaled(gl: &[f64]) -> Vec<f64> {
    let best = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    gl.iter().map(|&g| g - best).collect()
}

/// GATK GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods: from the
/// likelihoods `rl` of the reads given each of `nall` alleles.
fn genotype_likelihoods(rl: &[Vec<f64>], nall: usize, ploidy: usize) -> Vec<f64> {
    let gts = genotype::genotypes(ploidy, nall);
    let lp = jmath::log10(ploidy as f64);
    let nreads = rl.len() as f64;
    let multi = nall > 2 && ploidy > 2;
    // Rescaled non-log likelihoods for genotypes with three or more alleles.
    let (scaled, rescale) = if multi {
        let maxima: Vec<f64> = rl
            .iter()
            .map(|v| v[..nall].iter().copied().fold(f64::NEG_INFINITY, f64::max))
            .collect();
        let mut sf = 0.0;
        for &m in &maxima {
            sf += m;
        }
        let sc: Vec<Vec<f64>> = rl
            .iter()
            .zip(&maxima)
            .map(|(v, &m)| v[..nall].iter().map(|&x| jmath::pow10(x - m)).collect())
            .collect();
        (sc, sf)
    } else {
        (Vec::new(), 0.0)
    };
    gts.iter()
        .map(|g| {
            let counts = genotype::allele_counts(g);
            match counts.len() {
                1 => {
                    let a = counts[0].0;
                    let mut s = 0.0;
                    for v in rl {
                        s += v[a];
                    }
                    s
                }
                2 => {
                    let (a1, c1) = counts[0];
                    let (a2, _) = counts[1];
                    let l1 = jmath::log10(c1 as f64);
                    let l2 = jmath::log10((ploidy - c1) as f64);
                    let mut s = 0.0;
                    for v in rl {
                        s += genotype::approx_log10_sum_log10(v[a1] + l1, v[a2] + l2);
                    }
                    s - nreads * lp
                }
                _ => {
                    let mut s = 0.0;
                    for sc in &scaled {
                        let mut b = 0.0;
                        for &(a, c) in &counts {
                            b += c as f64 * sc[a];
                        }
                        s += jmath::log10(b);
                    }
                    s - nreads * lp + rescale
                }
            }
        })
        .collect()
}

/// GATK `OutputAlleleSubset`.
struct Subset {
    kept: Vec<usize>,
    /// The most likely count of each alternate allele.
    mle: Vec<usize>,
    /// Whether no allele is plausible.
    monomorphic: bool,
}

/// GATK calculateOutputAlleleSubset in GVCF mode: every allele is kept
/// (forceKeepAllele) except a spanning deletion that no emitted upstream
/// deletion covers.
fn written_alleles(
    alleles: &[Vec<u8>],
    considered: &[usize],
    af: &genotype::AfResult,
    covered: bool,
) -> Subset {
    let mut kept: Vec<usize> = vec![0];
    let mut mle: Vec<usize> = Vec::new();
    let mut monomorphic = true;
    for (i, &a) in considered.iter().enumerate().skip(1) {
        if alleles[a] == b"*" && !covered {
            continue;
        }
        if af.log10_p_ref_by_allele[i] + 1e-10 < 0.0 {
            monomorphic = false;
        }
        kept.push(a);
        mle.push(af.mle_counts[i - 1]);
    }
    // <NON_REF>, which is always written, can make a site variant too. It also
    // keeps one whose other alternate allele is only a deletion from upstream, and
    // one that lost all others to --max-alternate-alleles or --max-genotype-count
    // (`noAllelesOrFirstAlleleIsNotNonRef`).
    monomorphic &= !mle.is_empty() && af.log10_p_ref_by_allele[considered.len()] + 1e-10 >= 0.0;
    mle.push(af.mle_counts[considered.len() - 1]);
    Subset {
        kept,
        mle,
        monomorphic,
    }
}

/// The same without a GVCF: an allele is kept when it is likely enough by itself, or `forced`.
fn plausible_alleles(
    alleles: &[Vec<u8>],
    considered: &[usize],
    af: &genotype::AfResult,
    covered: bool,
    least: f64,
    forced: &[bool],
) -> Subset {
    let mut kept: Vec<usize> = vec![0];
    let mut mle: Vec<usize> = Vec::new();
    let mut monomorphic = true;
    for (i, &a) in considered.iter().enumerate().skip(1) {
        if alleles[a] == b"*" && !covered {
            continue;
        }
        let plausible = af.log10_p_ref_by_allele[i] + 1e-10 < least / -10.0;
        monomorphic &= !plausible;
        if plausible || forced[a] {
            kept.push(a);
            mle.push(af.mle_counts[i - 1]);
        }
    }
    Subset {
        kept,
        mle,
        monomorphic,
    }
}

/// GATK recordDeletions: the queue drops spans ending before this site,
/// then records a span for each emitted allele shorter than the reference.
fn record_deletions(
    upstream: &mut Vec<(i64, i64)>,
    start: i64,
    ref_len: usize,
    lengths: impl Iterator<Item = usize>,
) {
    upstream.retain(|&(_, e)| e >= start);
    for length in lengths {
        if length < ref_len {
            upstream.push((start, start + (ref_len - length) as i64));
        }
    }
}

/// Choose the genotype among the alleles `kept`, out of `n`, `<NON_REF>` last in both if
/// it is there:
/// AlleleSubsettingUtils.subsetAlleles scales the likelihoods, then
/// GATKVariantContextUtils.makeGenotypeCall (USE_PLS_TO_ASSIGN) calls GT.
fn call_genotype(gl: &[f64], n: usize, kept: &[usize], ploidy: usize, non_ref: bool) -> Genotype {
    let scaled = scaled(&subset_likelihoods(gl, n, kept, ploidy));
    let mut pl = genotype::to_pls(&scaled);
    let best = (1..scaled.len()).fold(0, |b, i| if scaled[i] > scaled[b] { i } else { b });
    let gq = genotype::gq_log10_from_likelihoods(best, &scaled);
    let best_gt = &genotype::genotypes(ploidy, kept.len())[best];
    let gt = if non_ref && best_gt.contains(&(kept.len() - 1)) {
        // A call that includes <NON_REF> becomes hom-ref with zero PLs.
        pl = vec![0; pl.len()];
        vec![0; ploidy]
    } else if best == 0 && gq > -0.1 {
        Vec::new()
    } else {
        best_gt.clone()
    };
    Genotype {
        gt,
        gq: genotype::gq_from_log10(gq).min(99),
        pl,
    }
}

/// A mapping quality that says that there is none.
const NO_MAPQ: u8 = 255;

/// What the reads of a site add up to.
struct Annotations {
    /// Informative reads per written allele, <NON_REF> last if it is there.
    ad: Vec<u32>,
    non_ref: bool,
    /// Reads by allele (reference, other) and strand.
    sb: [u32; 4],
    /// The values that the rank sums compare, for the reference and the other alleles.
    mapping_quality: [Vec<f64>; 2],
    base_quality: [Vec<f64>; 2],
    read_position: [Vec<f64>; 2],
    depth: u32,
    /// Reads with a mapping quality, and the sum of its squares.
    with_mq: u32,
    squared_mq: u64,
}

impl Annotations {
    fn new(alleles: usize, non_ref: bool) -> Self {
        Self {
            ad: vec![0; alleles],
            non_ref,
            sb: [0; 4],
            mapping_quality: Default::default(),
            base_quality: Default::default(),
            read_position: Default::default(),
            depth: 0,
            with_mq: 0,
            squared_mq: 0,
        }
    }

    fn add_depth(&mut self, r: &Read) {
        self.depth += 1;
        if r.mapq != NO_MAPQ {
            self.with_mq += 1;
            self.squared_mq += u64::from(r.mapq) * u64::from(r.mapq);
        }
    }

    /// The mean mapping quality of a VCF.
    fn mq(&self) -> (String, String) {
        let mq = match self.with_mq {
            0 => "NaN".to_owned(),
            n => java_fixed((self.squared_mq as f64 / f64::from(n)).sqrt(), 2),
        };
        ("MQ".to_owned(), mq)
    }

    /// Add a read with its likelihoods `v` given all alleles of the site and <NON_REF>.
    /// `kept` lists the written ones; `span` is the reference allele.
    fn add(&mut self, r: &Read, v: &[f64], kept: &[usize], span: (i64, i64)) {
        self.add_depth(r);
        let own = usize::from(self.non_ref);
        let na = v.len() - own;
        let written = &kept[..kept.len() - own];
        // GATK recomputes the <NON_REF> likelihood from the written alleles
        // when some were left out (`updateNonRefAlleleLikelihoods`).
        let non_ref = if !self.non_ref {
            f64::NEG_INFINITY
        } else if written.len() == na {
            v[na]
        } else {
            let top = v[..na].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            non_ref_likelihood(written.iter().map(|&a| v[a]), top)
        };
        // With the reference alone it is NaN, and no read is informative.
        if self.non_ref && written.len() == 1 {
            return;
        }
        // AD looks at the written alleles only.
        if let Some(best) = informative_allele(written.iter().map(|&a| v[a]), non_ref) {
            self.ad[best] += 1;
        }
        // The strand table and the rank sums look at every allele of the
        // site, and pass over a read whose best one is not written.
        let best = informative_allele(v[..na].iter().copied(), non_ref);
        let Some(best) = best.filter(|a| written.contains(a)) else {
            return;
        };
        let side = usize::from(best != 0);
        self.sb[2 * side + usize::from(r.is_reverse())] += 1;
        if matches!(r.mapq, 0 | NO_MAPQ) {
            return;
        }
        self.mapping_quality[side].push(f64::from(r.mapq));
        self.base_quality[side].extend(read_index_at(r, span.0).map(|i| f64::from(r.qual[i])));
        self.read_position[side].extend(read_position(r, span.0, span.1));
    }

    /// The INFO field. `mle` has the most likely count of each alternate allele, and of
    /// <NON_REF> after them if it is there.
    fn info(&self, gt: &[usize], ploidy: usize, mle: &[usize]) -> Vec<(String, String)> {
        let mut info: Vec<(String, String)> = Vec::new();
        let mut add = |key: &str, value: Option<String>| {
            info.extend(value.map(|value| (key.to_owned(), value)));
        };
        let rank_sum = |[refs, alts]: &[Vec<f64>; 2]| mann_whitney_z(alts, refs).map(fmt_rank);
        // GATK leaves out DP and RAW_MQandDP without reads, and ExcessHet without a call.
        let depth = (self.depth > 0).then_some(self.depth);
        add("BaseQRankSum", rank_sum(&self.base_quality));
        add("DP", depth.map(|n| n.to_string()));
        add("ExcessHet", (ploidy == 2).then(|| excess_het(gt)).flatten());
        // MLEAF divides by the called chromosome count, 0 for a no-call.
        let called = if gt.is_empty() { 0.0 } else { ploidy as f64 };
        let text: Vec<_> = mle.iter().map(|n| n.to_string()).collect();
        add("MLEAC", Some(text.join(",")));
        let text: Vec<_> = mle
            .iter()
            .map(|&n| {
                // Java's `Math.min`, unlike Rust's, keeps the NaN of 0 / 0.
                let share = n as f64 / called;
                format_vcf_double(if share > 1.0 { 1.0 } else { share })
            })
            .collect();
        add("MLEAF", Some(text.join(",")));
        add("MQRankSum", rank_sum(&self.mapping_quality));
        add(
            "RAW_MQandDP",
            depth.map(|_| format!("{},{}", self.squared_mq, self.with_mq)),
        );
        add("ReadPosRankSum", rank_sum(&self.read_position));
        info
    }
}

impl Annotations {
    /// The INFO field of a site of a VCF without an alternate allele.
    fn quiet_info(&self, ploidy: usize) -> Vec<(String, String)> {
        let mut info = vec![("AN".to_owned(), ploidy.to_string())];
        if self.depth > 0 {
            info.push(("DP".to_owned(), self.depth.to_string()));
            info.push(self.mq());
        }
        info
    }

    /// The INFO field of a VCF, and whether its QD is still to be drawn. `log10_p` is
    /// what QUAL comes from.
    fn final_info(
        &self,
        gt: &[usize],
        ploidy: usize,
        mle: &[usize],
        log10_p: f64,
    ) -> (Vec<(String, String)>, bool) {
        let mut info = Vec::new();
        for (key, value) in self.info(gt, ploidy, mle) {
            let value = match key.as_str() {
                "RAW_MQandDP" => {
                    info.push(self.mq());
                    continue;
                }
                _ => value,
            };
            info.push((key, value));
        }
        let mut add = |key: &str, value: String| info.push((key.to_owned(), value));
        if !gt.is_empty() {
            let counts: Vec<usize> = (1..self.ad.len())
                .map(|a| gt.iter().filter(|&&x| x == a).count())
                .collect();
            let join = |v: Vec<String>| v.join(",");
            add("AC", join(counts.iter().map(usize::to_string).collect()));
            let share = |&n: &usize| format_vcf_double(n as f64 / ploidy as f64);
            add("AF", join(counts.iter().map(share).collect()));
            add("AN", ploidy.to_string());
        }
        let table = self.sb.map(i64::from);
        // GATK's FS needs more than two reads.
        let enough = table.iter().sum::<i64>() > 2;
        let fs = fisher_strand(if enough { table } else { [0; 4] });
        add("FS", java_fixed(fs, 3));
        add("SOR", java_fixed(strand_odds_ratio(table), 3));
        let mut draws_qd = false;
        let depth = match self.ad.iter().sum() {
            0 => self.depth,
            n => n,
        };
        if gt.iter().any(|&a| a != 0) && depth > 0 {
            let qd = -10.0 * log10_p / f64::from(depth);
            draws_qd = qd >= MAX_QD;
            let text = if draws_qd {
                String::new()
            } else {
                format_qd(qd)
            };
            add("QD", text);
        }
        info.sort();
        (info, draws_qd)
    }
}

/// ExcessHet of one genotype, nothing for a no-call.
fn excess_het(gt: &[usize]) -> Option<String> {
    let first = *gt.first()?;
    let (het, hom_ref, hom_var) = if gt.iter().any(|&a| a != first) {
        (1, 0, 0)
    } else if first == 0 {
        (0, 1, 0)
    } else {
        (0, 0, 1)
    };
    Some(format!(
        "{:.4}",
        genotype::excess_het(het, hom_ref, hom_var)
    ))
}

/// The index of the best likelihood when the read is informative: more than
/// 0.2 (log10) above every other one, `non_ref` included.
fn informative_allele(v: impl Iterator<Item = f64>, non_ref: f64) -> Option<usize> {
    let (mut best, mut top, mut second) = (0, f64::NEG_INFINITY, non_ref);
    for (i, x) in v.enumerate() {
        if i == 0 || x > top {
            second = second.max(top);
            (best, top) = (i, x);
        } else {
            second = second.max(x);
        }
    }
    (top - second > 0.2).then_some(best)
}

/// The likelihoods of the genotypes made of alleles `kept` (indices, in
/// increasing order) out of those over `n` alleles.
fn subset_likelihoods(gl: &[f64], n: usize, kept: &[usize], ploidy: usize) -> Vec<f64> {
    let all = genotype::genotypes(ploidy, n);
    genotype::genotypes(ploidy, kept.len())
        .iter()
        .map(|g| {
            let mut full: Vec<usize> = g.iter().map(|&i| kept[i]).collect();
            full.sort_unstable();
            gl[all.iter().position(|x| *x == full).unwrap()]
        })
        .collect()
}

/// GATK `AlleleSubsettingUtils.calculateMostLikelyAlleles` for one sample:
/// the reference and the `max` alternate alleles, out of `na` alleles without
/// <NON_REF> and `all` with it, with the highest scores. An allele of the most likely genotype
/// scores its distance from hom-ref, any other allele 0.
fn most_likely_alleles(
    gl_full: &[f64],
    na: usize,
    all: usize,
    ploidy: usize,
    max: usize,
) -> Vec<usize> {
    if na - 1 <= max {
        return (0..na).collect();
    }
    let best = (1..gl_full.len()).fold(0, |b, i| if gl_full[i] > gl_full[b] { i } else { b });
    let score = (gl_full[best] - gl_full[0]).abs();
    let called = &genotype::genotypes(ploidy, all)[best];
    let mut alts: Vec<usize> = (1..na).collect();
    // Stable, so equal scores keep the allele order.
    alts.sort_by_key(|a| score == 0.0 || !called.contains(a));
    alts.truncate(max);
    alts.push(0);
    alts.sort_unstable();
    alts
}

/// GATK `removeAltAllelesIfTooManyGenotypes`: with more genotypes than
/// `--max-genotype-count` (1,024) the alleles of the haplotypes with the best
/// assembly scores stay, and the haplotypes of the others no longer count at
/// this site.
fn prune_alleles(
    alleles: &mut Vec<Vec<u8>>,
    hap_allele: &mut [Option<usize>],
    haps: &[Hap],
    ploidy: usize,
    max_genotypes: u64,
) {
    let cap = max_genotypes.saturating_mul(1024).max(1);
    let genotypes = |n: usize| {
        (1..n as u64).fold(1u64, |c, i| {
            (c.saturating_mul(ploidy as u64 + i) / i).min(cap)
        })
    };
    let mut most = alleles.len();
    while most > 1 && genotypes(most) > max_genotypes {
        most -= 1;
    }
    if most == alleles.len() {
        return;
    }
    // Best and second best haplotype score of each allele, in Java's order of
    // doubles (NaN last, so greatest).
    let mut order: Vec<(usize, f64, f64)> = (0..alleles.len())
        .map(|a| {
            let mut scores: Vec<f64> = (0..haps.len())
                .filter(|&h| hap_allele[h] == Some(a))
                .map(|h| haps[h].score)
                .collect();
            scores.sort_by(|x, y| jmath::compare(*x, *y));
            let nth = |k: usize| {
                scores
                    .len()
                    .checked_sub(k)
                    .map_or(f64::NEG_INFINITY, |i| scores[i])
            };
            (a, nth(1), nth(2))
        })
        .collect();
    order.sort_by(|x, y| {
        (x.0 != 0)
            .cmp(&(y.0 != 0))
            .then_with(|| y.1.partial_cmp(&x.1).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| jmath::compare(y.2, x.2))
            .then_with(|| alleles[x.0].cmp(&alleles[y.0]))
    });
    let mut keep: Vec<usize> = order[..most].iter().map(|x| x.0).collect();
    keep.sort_unstable();
    for a in hap_allele.iter_mut() {
        *a = a.and_then(|a| keep.iter().position(|&k| k == a));
    }
    *alleles = keep
        .iter()
        .map(|&a| std::mem::take(&mut alleles[a]))
        .collect();
}

/// GATK `GATKVariantContextUtils.reverseTrimAlleles` (`*` left as it is).
fn reverse_trim(alleles: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let bases: Vec<&Vec<u8>> = alleles.iter().filter(|a| *a != b"*").collect();
    let shortest = bases.iter().map(|a| a.len()).min().unwrap_or(0);
    if shortest <= 1 {
        return alleles.to_vec();
    }
    let common = (0..shortest)
        .take_while(|&i| {
            bases
                .iter()
                .all(|a| a[a.len() - 1 - i] == bases[0][bases[0].len() - 1 - i])
        })
        .count()
        .min(shortest - 1);
    alleles
        .iter()
        .map(|a| {
            if a == b"*" {
                a.clone()
            } else {
                a[..a.len() - common].to_vec()
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_haploid_site_with_more_than_50_alleles_is_passed_over() {
        // REF, `alts` insertions and <NON_REF>.
        let site = |alts: usize| {
            let mut haps = vec![Hap {
                seq: b"ACGTACGTA".to_vec(),
                events: vec![],
                cigar: Vec::new(),
                score: 0.0,
            }];
            for length in 1..=alts {
                let alt = [b"A", &b"G".repeat(length)[..]].concat();
                haps.push(Hap {
                    seq: [b"ACGT", &alt[..], b"CGTA"].concat(),
                    events: vec![Event {
                        pos: 4,
                        ref_allele: b"A".to_vec(),
                        alt_allele: alt,
                    }],
                    cigar: Vec::new(),
                    score: 0.0,
                });
            }
            let cfg = CallConfig {
                ploidy: 1,
                ..CallConfig::default()
            };
            let evidence = Evidence {
                start: 0,
                reference: b"ACGTACGTA",
                haps: &haps,
                reads: &[],
                likelihoods: &[],
                aside: &[],
                given: &[],
                cfg: &cfg,
            };
            evidence.genotype_site(4, &mut vec![]).is_some()
        };
        assert!(site(48));
        assert!(!site(49));
    }

    #[test]
    fn a_site_without_reads_has_neither_depth_nor_excess_het() {
        let event = Event {
            pos: 4,
            ref_allele: b"A".to_vec(),
            alt_allele: b"G".to_vec(),
        };
        let haps = [("ACGTACGTA", vec![]), ("ACGTGCGTA", vec![event])].map(|(seq, events)| Hap {
            seq: seq.into(),
            events,
            cigar: Vec::new(),
            score: 0.0,
        });
        let evidence = Evidence {
            start: 0,
            reference: b"ACGTACGTA",
            haps: &haps,
            reads: &[],
            likelihoods: &[],
            aside: &[],
            given: &[],
            cfg: &CallConfig::default(),
        };
        let (rec, _) = evidence.genotype_site(4, &mut vec![]).unwrap();
        assert!(rec.gt.is_empty());
        let keys: Vec<&str> = rec.info.iter().map(|x| x.0.as_str()).collect();
        assert_eq!(keys, ["MLEAC", "MLEAF"]);
    }

    #[test]
    fn informative_reads_stand_out_from_every_other_allele() {
        let best = |v: &[f64], non_ref| informative_allele(v.iter().copied(), non_ref);
        assert_eq!(best(&[-5.0, -1.0, -3.0], -3.0), Some(1));
        assert_eq!(best(&[-1.0, -1.1], -4.0), None);
        // <NON_REF> counts too.
        assert_eq!(best(&[-5.0, -1.0], -1.1), None);
    }

    #[test]
    fn alleles_of_the_best_genotype_stay() {
        // Diploid, 4 alleles and <NON_REF>: genotypes 0/0, 0/1, 1/1, 0/2 ...
        let mut gl = vec![-30.0; 15];
        let of = |g: [usize; 2]| {
            genotype::genotypes(2, 5)
                .iter()
                .position(|x| x[..] == g)
                .unwrap()
        };
        gl[of([1, 3])] = 0.0;
        assert_eq!(most_likely_alleles(&gl, 4, 5, 2, 6), [0, 1, 2, 3]);
        assert_eq!(most_likely_alleles(&gl, 4, 5, 2, 2), [0, 1, 3]);
        assert_eq!(subset_likelihoods(&gl, 5, &[1, 3], 2), [-30.0, 0.0, -30.0]);
    }

    #[test]
    fn too_many_genotypes_drop_the_alleles_of_weak_haplotypes() {
        let hap = |score| Hap {
            seq: Vec::new(),
            events: Vec::new(),
            cigar: Vec::new(),
            score,
        };
        // 6 copies of 6 alleles make 462 genotypes, of 8 alleles 1,716.
        let scores = [-9.0, -1.0, -8.0, -2.0, -3.0, -4.0, -5.0, -6.0];
        let haps: Vec<Hap> = scores.iter().map(|&s| hap(s)).collect();
        let names: Vec<Vec<u8>> = (1..=8).map(|n| vec![b'A'; n]).collect();
        let mut alleles = names.clone();
        let mut of: Vec<Option<usize>> = (0..8).map(Some).collect();
        prune_alleles(&mut alleles, &mut of, &haps, 2, 1024);
        assert_eq!(alleles, names);
        prune_alleles(&mut alleles, &mut of, &haps, 6, 1024);
        // The reference always stays, the weakest other one goes.
        assert_eq!(alleles.len(), 7);
        assert_eq!(alleles[0], names[0]);
        assert!(!alleles.contains(&names[2]));
        assert_eq!(of[..4], [Some(0), Some(1), None, Some(2)]);
    }

    #[test]
    fn shared_last_bases_are_trimmed_but_for_one() {
        let v = |a: &[&str]| -> Vec<Vec<u8>> { a.iter().map(|x| x.as_bytes().to_vec()).collect() };
        assert_eq!(
            reverse_trim(&v(&["CATAT", "CAT", "*"])),
            v(&["CAT", "C", "*"])
        );
        assert_eq!(reverse_trim(&v(&["CAT", "GAT"])), v(&["C", "G"]));
        assert_eq!(reverse_trim(&v(&["CAT", "C"])), v(&["CAT", "C"]));
    }
}
