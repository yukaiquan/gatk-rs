//! Restricted offline AF -> allele selection -> conditional calls.
//! No forced alleles, alternate emission modes, clinical/CLI admission or VCF writing.
use crate::{
    combined_block_input::{Combined, Kind},
    mixed_af::{self, Input, Posterior},
    poly_number_g,
    retained_mixed_calls::{self, Calls},
};
pub struct Decision {
    pub pos: u64,
    pub keep: Vec<usize>,
    pub af: Posterior,
    pub calls: Option<Calls>,
    pub mle: Vec<u32>,
}
pub fn calculate(input: &Combined) -> Result<Vec<Decision>, &'static str> {
    let mut result = Vec::new();
    let mut emitted_deletion_end = 0;
    for r in input.records.iter().filter(|r| r.kind == Kind::Variant) {
        let map: Vec<_> = std::iter::once(0)
            .chain(
                r.alternates
                    .iter()
                    .enumerate()
                    .filter(|(_, a)| a.as_str() != "<NON_REF>")
                    .map(|(i, _)| i + 1),
            )
            .collect();
        let pls = r
            .samples
            .iter()
            .map(|s| {
                poly_number_g::project(
                    s.format.ploidy,
                    s.format.pl.as_deref(),
                    r.alternates.len() + 1,
                    &map,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        let entries: Vec<_> = r
            .samples
            .iter()
            .zip(&pls)
            .map(|(s, pl)| Input {
                ploidy: s.format.ploidy,
                pl: pl.as_deref(),
            })
            .collect();
        let priors: Vec<_> = map
            .iter()
            .map(|&i| {
                if i == 0 {
                    10.0
                } else if r.alternates[i - 1].len() == r.reference.len() {
                    0.01
                } else {
                    0.00125
                }
            })
            .collect();
        let star = map
            .iter()
            .position(|&i| i > 0 && r.alternates[i - 1] == "*");
        let af = mixed_af::calculate(&entries, &priors, star)?;
        let selected = mixed_af::retained(&af, 30.0)?;
        if star.is_some_and(|i| selected.contains(&i)) && emitted_deletion_end < r.pos {
            return Err("selected star lacks an emitted upstream deletion");
        }
        let mut keep = vec![0];
        keep.extend(selected.iter().map(|&i| map[i]));
        let mle = selected.iter().map(|&i| af.mle[i - 1]).collect();
        let calls = if keep.len() == 1 {
            None
        } else {
            if keep.len() == 2 && r.alternates[keep[1] - 1] == "*" {
                return Err("star-only emission not implemented");
            }
            let calls = retained_mixed_calls::calculate(r, &keep)?;
            for &i in &keep[1..] {
                let alt = &r.alternates[i - 1];
                if alt.len() < r.reference.len() && r.reference.starts_with(alt) {
                    emitted_deletion_end = r
                        .pos
                        .checked_add((r.reference.len() - alt.len()) as u64)
                        .ok_or("deletion boundary overflow")?;
                }
            }
            Some(calls)
        };
        result.push(Decision {
            pos: r.pos,
            keep,
            af,
            calls,
            mle,
        });
    }
    Ok(result)
}
