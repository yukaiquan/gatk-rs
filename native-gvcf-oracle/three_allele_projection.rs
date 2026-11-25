//! Isolated retained-allele projection; caller supplies retention/order, not inferred here.
//! See FOUR-ALLELE.md. No native runtime admission change.
// Path inclusion keeps standalone numerical probes usable without Cargo linkage.
#[allow(dead_code, clippy::duplicate_mod)]
#[path = "../src/number_g.rs"]
mod number_g;
#[derive(Debug)]
pub struct Projection {
    pub gt: [usize; 2],
    pub pl: Vec<u32>,
    pub ad: Vec<u32>,
    pub gq: u32,
}
pub fn project(pl: [u32; 10], ad: [u32; 4], keep: &[usize]) -> Result<Projection, &'static str> {
    if !matches!(keep, [0, 1, 2] | [0, 2, 1] | [0, 1] | [0, 2])
        || !pl.contains(&0)
        || pl.iter().any(|&x| x > 10000)
        || ad[3] != 0
        || ad.iter().any(|&x| x > 1000000)
    {
        return Err("projection contract");
    }
    let mut retained = number_g::project(Some(&pl), 4, keep)?.ok_or("present PL lost")?;
    let mut pairs = Vec::new();
    for b in 0..keep.len() {
        for a in 0..=b {
            pairs.push([a, b]);
        }
    }
    let min = *retained.iter().min().unwrap();
    for v in &mut retained {
        *v -= min;
    }
    let winners: Vec<_> = retained
        .iter()
        .enumerate()
        .filter(|(_, p)| **p == 0)
        .map(|(i, _)| i)
        .collect();
    if winners.len() != 1 {
        return Err("tied retained genotype unsupported");
    }
    let best = winners[0];
    let gq = *retained
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != best)
        .map(|(_, p)| p)
        .min()
        .unwrap();
    Ok(Projection {
        gt: pairs[best],
        pl: retained,
        ad: keep.iter().map(|&i| ad[i]).collect(),
        gq,
    })
}
