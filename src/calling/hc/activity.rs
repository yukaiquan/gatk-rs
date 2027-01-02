//! Pass 1: how active each position of a window is.
use super::HcConfig;
use super::input::{Ctx, Loaded, Marks, load_reads};
use crate::calling::io::Error;
use crate::calling::pileup;

/// Position, probability and copies of the loci that are not all zero.
pub(super) type Loci = Vec<(i64, f64, u32)>;

/// One window of pass 1.
pub(super) struct Activity {
    /// `None` when a crowded start in reach was not thinned out yet.
    pub loci: Option<Loci>,
    pub crowded: Vec<(i64, u32)>,
    /// Only for a VCF.
    pub marks: Marks,
}

pub(super) fn activity_job(
    ctx: &mut Ctx,
    cfg: &HcConfig,
    tid: usize,
    (lo, hi): (i64, i64),
    last: i64,
) -> Result<Activity, Error> {
    let Loaded {
        reads,
        crowded,
        undecided,
        marks,
    } = load_reads(ctx, cfg, tid, (lo, hi), last)?;
    if undecided {
        return Ok(Activity {
            loci: None,
            crowded,
            marks,
        });
    }
    if reads.is_empty() {
        return Ok(Activity {
            loci: Some(Vec::new()),
            crowded,
            marks,
        });
    }
    let refs = ctx.reference.fetch(tid, lo, hi)?;
    // GATK's activity and its reference model are one object, with one
    // --reference-model-deletion-quality.
    let quals = (cfg.min_activity_bq, cfg.ref_model.deletion_qual);
    let priors = cfg.call.priors;
    let out = pileup::activity(&reads, (lo, hi), &refs, cfg.ploidy, quals, priors);
    Ok(Activity {
        loci: Some(out),
        crowded,
        marks,
    })
}
