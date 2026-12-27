//! Pass 1: how active each position of a window is.
use super::HcConfig;
use super::input::{Ctx, Loaded, load_reads};
use crate::calling::io::Error;
use crate::calling::pileup::{self, Pileup};

/// Position, probability and copies of the loci that are not all zero.
pub(super) type Loci = Vec<(i64, f64, u32)>;

/// One window of pass 1.
pub(super) struct Activity {
    /// `None` when a crowded start in reach was not thinned out yet.
    pub loci: Option<Loci>,
    pub crowded: Vec<(i64, u32)>,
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
    } = load_reads(ctx, cfg, tid, (lo, hi), last)?;
    if undecided {
        return Ok(Activity {
            loci: None,
            crowded,
        });
    }
    let refs = ctx.reference.fetch(tid, lo, hi)?;
    let pile = Pileup::build(&reads, lo, hi);
    let mut out = Vec::new();
    for pos in lo..hi {
        let e = pile.at(pos);
        if e.is_empty() {
            continue;
        }
        let p = pileup::activity_at(
            e,
            &reads,
            refs[(pos - lo) as usize],
            cfg.ploidy,
            cfg.min_activity_bq,
            cfg.call.priors,
        );
        if p.0 > 0.0 || p.1 > 1 {
            out.push((pos, p.0, p.1));
        }
    }
    Ok(Activity {
        loci: Some(out),
        crowded,
    })
}
