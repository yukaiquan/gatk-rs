//! Pass 2: the records of a chunk of regions.
use super::HcConfig;
use super::clip::{finalize, longest, passing, region_reads};
use super::input::{Ctx, READ_MARGIN, load_reads};
use crate::calling::caller::{self, VarRecord};
use crate::calling::io::Error;
use crate::calling::pileup::{self, RefSite, Region};
use crate::calling::read::Read;

/// Upstream deletions (GATK keeps them from one region to the next).
pub(super) type Upstream = Vec<(i64, i64)>;

/// What a chunk produced, with the upstream deletions it assumed at its
/// first region and the ones it leaves behind.
pub(super) struct Called {
    pub items: Vec<Item>,
    /// The PLs of the reference sites, one after the other.
    pub pls: Vec<i32>,
    pub assumed: Upstream,
    pub after: Upstream,
}

pub(super) enum Item {
    Ref(RefSite, u8),
    /// Consecutive positions without reads: the first, and their bases.
    Bare(i64, Vec<u8>),
    /// Behind a pointer: there are few, and an item is moved around.
    Var(Box<VarRecord>),
}

impl Item {
    fn pos(&self) -> i64 {
        match self {
            Item::Ref(site, _) => site.pos,
            Item::Bare(pos, _) => *pos,
            Item::Var(v) => v.pos,
        }
    }
}

/// Call `regions[warm..]`; see [`Job::Call`](super::pool::Job::Call). `upstream`
/// is the exact state to start from when it is known.
pub(super) fn call_chunk(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    regions: &[Region],
    warm: usize,
    mut upstream: Upstream,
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
    let mut chunk = Chunk {
        cfg,
        refs: ctx.reference.fetch(tid, ref_lo, ref_hi)?,
        ref_lo,
        contig_len,
        items: Vec::new(),
        pls: Vec::new(),
    };
    let (lead, regions) = regions.split_at(warm);
    // Only the upstream deletions of these matter.
    for r in lead.iter().filter(|r| r.active) {
        chunk.variants(r, &region_reads(reads, r, cfg), &mut upstream);
    }
    let assumed = upstream.clone();
    for r in regions {
        chunk.region(r, region_reads(reads, r, cfg), &mut upstream);
    }
    Ok(Called {
        items: chunk.items,
        pls: chunk.pls,
        assumed,
        after: upstream,
    })
}

/// A chunk being called.
struct Chunk<'a> {
    cfg: &'a HcConfig,
    /// The reference from `ref_lo` on.
    refs: Vec<u8>,
    ref_lo: i64,
    contig_len: i64,
    items: Vec<Item>,
    pls: Vec<i32>,
}

impl Chunk<'_> {
    fn variants(&self, r: &Region, reads: &[Read], upstream: &mut Upstream) -> caller::CallResult {
        caller::call_region(r, reads, &self.refs, self.ref_lo, &self.cfg.call, upstream)
    }

    fn region(&mut self, r: &Region, reads: Vec<Read>, upstream: &mut Upstream) {
        let called = r.active.then(|| self.variants(r, &reads, upstream));
        let Some((called, (from, to))) = called.and_then(|c| c.span.map(|span| (c, span))) else {
            let padded = (r.padded_start, r.padded_end);
            let sites = self.ref_sites(
                &passing(reads, self.cfg.call.genotyping_mapq),
                (r.start, r.end),
                padded,
                &[],
            );
            sites.into_iter().for_each(|site| self.add(site));
            return;
        };
        self.flank(r, &reads, (r.start, from));
        // Records replace the reference model where they start.
        let starts: Vec<i64> = called.records.iter().map(|v| v.pos).collect();
        let mut records = called.records.into_iter().peekable();
        for site in self.ref_sites(&called.reads, (from, to), called.window, &starts) {
            while let Some(v) = records.next_if(|v| v.pos < site.pos()) {
                self.items.push(Item::Var(v.into()));
            }
            self.add(site);
        }
        self.items.extend(records.map(|v| Item::Var(v.into())));
        self.flank(r, &reads, (to, r.end));
    }

    /// GATK `referenceModelForNoVariation` on a flank [s, e) of region `r`
    /// (`AssemblyRegion.trim(span, padding)`: reads clipped to the flank
    /// padded by `--assembly-region-padding` within the region's padded span).
    fn flank(&mut self, r: &Region, reads: &[Read], (s, e): (i64, i64)) {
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
        let sites = self.ref_sites(
            &passing(clipped, self.cfg.call.genotyping_mapq),
            (s, e),
            (from, to),
            &[],
        );
        sites.into_iter().for_each(|site| self.add(site));
    }

    /// Add a site, joining stretches without reads that follow each other.
    fn add(&mut self, site: Item) {
        match (self.items.last_mut(), site) {
            (Some(Item::Bare(start, bases)), Item::Bare(pos, more))
                if *start + bases.len() as i64 == pos =>
            {
                bases.extend(more);
            }
            (_, site) => self.items.push(site),
        }
    }

    /// GATK `ReferenceConfidenceModel.calculateRefConfidence` over [from, to)
    /// with the reference haplotype spanning [h0, h1), without the positions in
    /// `skip`.
    fn ref_sites(
        &mut self,
        reads: &[Read],
        (from, to): (i64, i64),
        (h0, h1): (i64, i64),
        skip: &[i64],
    ) -> Vec<Item> {
        if from >= to {
            return Vec::new();
        }
        let at = |pos: i64| (pos - self.ref_lo) as usize;
        let hap = (&self.refs[at(h0)..at(h1)], h0);
        let (ploidy, args) = (self.cfg.ploidy, &self.cfg.ref_model);
        let pls = &mut self.pls;
        let sites = pileup::ref_confidence(reads, (from, to), hap, ploidy, args, skip, pls);
        let mut out = Vec::with_capacity(sites.len() + 1);
        // The positions [a, b), which have no reads.
        let bare = |out: &mut Vec<Item>, mut a: i64, b: i64| {
            while a < b {
                let skipped = skip.iter().copied().filter(|s| (a..b).contains(s));
                let end = skipped.min().unwrap_or(b);
                if a < end {
                    out.push(Item::Bare(a, self.refs[at(a)..at(end)].to_vec()));
                }
                a = end + 1;
            }
        };
        let mut next = from;
        for site in sites {
            bare(&mut out, next, site.pos);
            next = site.pos + 1;
            out.push(Item::Ref(site, self.refs[at(site.pos)]));
        }
        bare(&mut out, next, to);
        out
    }
}
