//! Pass 2: the records of a chunk of regions.
use super::HcConfig;
use super::blocks::{Builder, Piece};
use super::clip::{finalize, longest, passing, region_reads};
use super::input::{Ctx, READ_MARGIN, load_reads};
use crate::calling::caller::{self, VarRecord};
use crate::calling::gvcf::known::GivenAlleles;
use crate::calling::io::Error;
use crate::calling::pileup::{self, Region};
use crate::calling::progress::Progress;
use crate::calling::read::Read;

/// What a region needs to know of those before it.
#[derive(Clone, Default, PartialEq)]
pub(super) struct Before {
    /// Upstream deletions (GATK keeps them from one region to the next).
    pub deletions: Vec<(i64, i64)>,
    /// For a GVCF, the end of the last record: nothing under it is written.
    pub record_end: i64,
}

impl Before {
    /// What of it matters to `region`.
    pub fn reaching(&self, region: &Region) -> Self {
        let from = region.padded_start;
        let deletions = self.deletions.iter().copied();
        let mut deletions: Vec<_> = deletions.filter(|&(_, end)| end > from).collect();
        deletions.sort_unstable();
        let record_end = Some(self.record_end).filter(|&end| end > region.start);
        Self {
            deletions,
            record_end: record_end.unwrap_or(0),
        }
    }
}

/// What a chunk produced, with what it assumed before its first region and what it
/// leaves behind.
pub(super) struct Called {
    pub made: Made,
    pub assumed: Before,
    pub after: Before,
}

pub(super) enum Made {
    Gvcf(Box<Piece>),
    /// The records of each region.
    Vcf(Vec<Vec<VarRecord>>),
}

/// Call `regions[warm..]`; see [`Chunk`](super::pool::Chunk). `before`
/// is the exact state to start from when it is known.
pub(super) fn call_chunk(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    regions: &[Region],
    warm: usize,
    mut before: Before,
) -> Result<Called, Error> {
    let lo = regions.iter().map(|r| r.padded_start).min().unwrap();
    let hi = regions.iter().map(|r| r.padded_end).max().unwrap();
    let loaded = load_reads(ctx, cfg, tid, (lo, hi), hi)?;
    if loaded.undecided {
        return Err("reads were called before they were downsampled".into());
    }
    let reads = finalize(&loaded.reads, cfg);
    let reads = (&reads[..], longest(&reads));
    let contig_len = ctx.reference.contigs[tid].len;
    let ref_lo = (lo - READ_MARGIN).max(0);
    let ref_hi = (hi + READ_MARGIN).min(contig_len);
    let refs = ctx.reference.fetch(tid, ref_lo, ref_hi)?;
    let chunk = Chunk {
        cfg,
        tid,
        refs: &refs,
        ref_lo,
        contig_len,
        progress: ctx.shared.progress.as_deref(),
        given: ctx.shared.given.as_deref(),
    };
    let (lead, regions) = regions.split_at(warm);
    let gvcf = cfg.call.variants_only.is_none();
    // Only what goes on from these matters.
    for r in lead.iter().filter(|r| r.active) {
        let called = chunk.variants(r, &region_reads(reads, r, cfg), &mut before.deletions);
        if let Some(last) = called.records.last().filter(|_| gvcf) {
            before.record_end = last.pos + last.ref_allele.len() as i64;
        }
    }
    let assumed = before.clone();
    let made = if gvcf {
        let name = &ctx.reference.contigs[tid].name;
        let mut out = Builder::new(name, cfg, before.record_end);
        for r in regions {
            let reads = region_reads(reads, r, cfg);
            chunk.region(r, reads, &mut before.deletions, &mut out);
        }
        before.record_end = out.record_end;
        Made::Gvcf(Box::new(out.finish()))
    } else {
        let mut call = |r: &Region| {
            let reads = region_reads(reads, r, cfg);
            chunk.variants(r, &reads, &mut before.deletions).records
        };
        let records = |r: &Region| if r.active { call(r) } else { Vec::new() };
        Made::Vcf(regions.iter().map(records).collect())
    };
    Ok(Called {
        made,
        assumed,
        after: before,
    })
}

/// A chunk being called.
struct Chunk<'a> {
    cfg: &'a HcConfig,
    tid: usize,
    /// The reference from `ref_lo` on.
    refs: &'a [u8],
    ref_lo: i64,
    contig_len: i64,
    progress: Option<&'a Progress>,
    given: Option<&'a GivenAlleles>,
}

impl Chunk<'_> {
    fn variants(
        &self,
        r: &Region,
        reads: &[Read],
        upstream: &mut Vec<(i64, i64)>,
    ) -> caller::CallResult {
        let padded = (r.padded_start, r.padded_end);
        let given = self.given.map(|x| x.events(self.tid, padded, r.start));
        let given = given.unwrap_or_default();
        let (refs, from) = (self.refs, self.ref_lo);
        let mut call =
            || caller::call_region(r, reads, refs, from, &self.cfg.call, &given, upstream);
        match self.progress {
            Some(x) => x.region((self.tid, r.start, r.end), reads.len(), call),
            None => call(),
        }
    }

    fn region(
        &self,
        r: &Region,
        reads: Vec<Read>,
        upstream: &mut Vec<(i64, i64)>,
        out: &mut Builder,
    ) {
        let called = r.active.then(|| self.variants(r, &reads, upstream));
        let Some((called, (from, to))) = called.and_then(|c| c.span.map(|span| (c, span))) else {
            let reads = passing(reads, self.cfg.call.genotyping_mapq);
            let padded = (r.padded_start, r.padded_end);
            self.sites(&reads, (r.start, r.end), padded, &[], out);
            return;
        };
        self.flank(r, &reads, (r.start, from), out);
        let window = called.window;
        self.sites(&called.reads, (from, to), window, &called.records, out);
        self.flank(r, &reads, (to, r.end), out);
    }

    /// GATK `referenceModelForNoVariation` on a flank [s, e) of region `r`
    /// (`AssemblyRegion.trim(span, padding)`: reads clipped to the flank
    /// padded by `--assembly-region-padding` within the region's padded span).
    fn flank(&self, r: &Region, reads: &[Read], (s, e): (i64, i64), out: &mut Builder) {
        if s >= e {
            return;
        }
        let pad = self.cfg.region.padding;
        let from = (s - pad).max(0).max(r.padded_start);
        let to = (e + pad).min(self.contig_len).min(r.padded_end);
        let mut clipped = Vec::new();
        for x in reads {
            let mut c = x.clone();
            if c.clip_to(from, to) && !c.seq.is_empty() {
                clipped.push(c);
            }
        }
        clipped.sort_by(caller::read_coordinate_cmp);
        let reads = passing(clipped, self.cfg.call.genotyping_mapq);
        self.sites(&reads, (s, e), (from, to), &[], out);
    }

    /// GATK `ReferenceConfidenceModel.calculateRefConfidence` over [from, to)
    /// with the reference haplotype spanning [h0, h1), and `records` in place of it
    /// where they start.
    fn sites(
        &self,
        reads: &[Read],
        (from, to): (i64, i64),
        (h0, h1): (i64, i64),
        records: &[VarRecord],
        out: &mut Builder,
    ) {
        let mut records = records.iter().peekable();
        if from < to {
            let at = |pos: i64| (pos - self.ref_lo) as usize;
            let hap = (&self.refs[at(h0)..at(h1)], h0);
            let (ploidy, args) = (self.cfg.ploidy, &self.cfg.ref_model);
            let skip: Vec<i64> = records.clone().map(|v| v.pos).collect();
            let mut pls = Vec::new();
            let sites =
                pileup::ref_confidence(reads, (from, to), hap, ploidy, args, &skip, &mut pls);
            let mut pls = pls.chunks_exact(ploidy + 1);
            let mut next = from;
            // The end stands for a site, so that the positions before it are written.
            for site in sites.iter().map(Some).chain([None]) {
                let pos = site.map_or(to, |x| x.pos);
                // The positions up to it, which have no reads.
                while next < pos {
                    while let Some(v) = records.next_if(|v| v.pos < next) {
                        out.add_var(v);
                    }
                    let skipped = skip.iter().copied().filter(|s| (next..pos).contains(s));
                    let end = skipped.min().unwrap_or(pos);
                    if next < end {
                        out.add_bare(next, &self.refs[at(next)..at(end)]);
                    }
                    next = end + 1;
                }
                while let Some(v) = records.next_if(|v| v.pos < pos) {
                    out.add_var(v);
                }
                if let (Some(site), Some(pl)) = (site, pls.next()) {
                    out.add_ref(site, pl, self.refs[at(pos)]);
                }
                next = pos + 1;
            }
        }
        records.for_each(|v| out.add_var(v));
    }
}
