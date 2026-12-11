//! Conditional final-field calculation, NOT AF or automatic allele selection.
//! A caller explicitly supplies retained original indices. Covered ties reject.
use crate::{
    combined_block_input::{Evidence, Kind, Record},
    poly_number_g,
};
#[derive(Debug, PartialEq, Eq)]
pub struct Call {
    pub gt: Vec<Option<usize>>,
    pub pl: Option<Vec<u32>>,
    pub gq: Option<u32>,
}
#[derive(Debug, PartialEq, Eq)]
pub struct Calls {
    pub samples: Vec<Call>,
    pub ac: Vec<u32>,
    pub an: u32,
}
pub fn calculate(record: &Record, keep: &[usize]) -> Result<Calls, &'static str> {
    if !(1..=3).contains(&record.samples.len())
        || record.kind != Kind::Variant
        || !(2..=3).contains(&keep.len())
        || keep[0] != 0
        || keep
            .iter()
            .enumerate()
            .any(|(i, &a)| a > record.alternates.len() || keep[..i].contains(&a))
    {
        return Err("explicit variant subset required");
    }
    if keep[1..]
        .iter()
        .any(|&i| record.alternates[i - 1] == "<NON_REF>")
    {
        return Err("NON_REF cannot be a final retained allele");
    }
    let mut ac = vec![0u32; keep.len() - 1];
    let mut an = 0u32;
    let mut samples = Vec::new();
    for s in &record.samples {
        let p = s.format.ploidy;
        if !matches!(p, 2 | 4 | 6) || s.format.gt.len() != p {
            return Err("invalid sample ploidy");
        }
        // This is an explicit no-coverage shape already validated by the parser, not
        // a general rule to discard no-call GTs with informative likelihoods.
        if s.evidence == Evidence::Uncovered {
            samples.push(Call {
                gt: vec![None; p],
                pl: None,
                gq: None,
            });
            continue;
        }
        let mut pl =
            poly_number_g::project(p, s.format.pl.as_deref(), record.alternates.len() + 1, keep)?
                .ok_or("missing PL")?;
        let min = *pl.iter().min().ok_or("empty PL")?;
        if pl.iter().filter(|&&v| v == min).count() != 1 {
            return Err("covered tied PL not validated");
        }
        for v in &mut pl {
            *v -= min;
        }
        let best = pl.iter().position(|&v| v == 0).ok_or("no PL winner")?;
        let quality = *pl.iter().filter(|&&v| v != 0).min().ok_or("no second PL")?;
        if quality < 2 {
            return Err("low-quality assignment boundary not validated");
        }
        let indices = poly_number_g::genotype(p, keep.len(), best)?;
        for &a in &indices {
            an = an.checked_add(1).ok_or("AN overflow")?;
            if a > 0 {
                ac[a - 1] = ac[a - 1].checked_add(1).ok_or("AC overflow")?;
            }
        }
        samples.push(Call {
            gt: indices.into_iter().map(Some).collect(),
            pl: Some(pl),
            gq: Some(quality.min(99)),
        });
    }
    Ok(Calls { samples, ac, an })
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{combined_block_input::Entry, mixed_ploidy_input::Sample};
    fn record() -> Record {
        Record {
            reference: "A".into(),
            alternates: vec!["C".into(), "<NON_REF>".into()],
            pos: 1,
            end: 1,
            kind: Kind::Variant,
            samples: vec![Entry {
                format: Sample {
                    ploidy: 2,
                    gt: vec![None; 2],
                    ad: Some(vec![10, 10, 0]),
                    pl: Some(vec![50, 0, 70, 90, 90, 120]),
                },
                dp: 20,
                min_dp: None,
                gq: 50,
                evidence: Evidence::Allelic,
            }],
        }
    }
    #[test]
    fn diploid_conditional_call_and_tie_guard() {
        let mut r = record();
        let x = calculate(&r, &[0, 1]).unwrap();
        assert_eq!(x.ac, [1]);
        assert_eq!(x.an, 2);
        assert_eq!(x.samples[0].gt, [Some(0), Some(1)]);
        assert_eq!(x.samples[0].pl, Some(vec![50, 0, 70]));
        assert_eq!(x.samples[0].gq, Some(50));
        assert!(calculate(&r, &[0, 2]).is_err());
        assert!(calculate(&r, &[0, 1, 1]).is_err());
        r.samples[0].format.pl = Some(vec![0, 0, 70, 90, 90, 120]);
        assert!(calculate(&r, &[0, 1]).is_err());
    }
}
