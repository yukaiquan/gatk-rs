//! Restricted QD / ExcessHet adapters; GATK 4.7.0.0 (Apache-2.0).
//! No pedigree, GQ-only fallback, high-QD RNG or partial-call support.
pub struct Sample<'a> {
    pub gt: &'a [Option<usize>],
    pub ad: Option<&'a [u32]>,
    pub dp: Option<u32>,
    pub pl: Option<&'a [u32]>,
}
pub fn qd(qual: f64, samples: &[Sample<'_>]) -> Result<Option<f64>, &'static str> {
    if !qual.is_finite() || qual < 0.0 || samples.is_empty() || samples.len() > 3 {
        return Err("QD input budget");
    }
    let (mut depth, mut restricted) = (0u32, 0u32);
    for s in samples {
        if s.gt.iter().all(Option::is_none) {
            continue;
        }
        if s.gt.iter().any(Option::is_none) {
            return Err("partial QD genotype");
        }
        if !s.gt.iter().any(|&a| a != Some(0)) {
            continue;
        }
        if let Some(ad) = s.ad {
            if ad.is_empty() {
                return Err("empty QD AD");
            }
            let n = ad
                .iter()
                .try_fold(0u32, |a, &b| a.checked_add(b))
                .ok_or("QD overflow")?;
            if n > 0 {
                depth = depth.checked_add(n).ok_or("QD overflow")?;
                if n - ad[0] > 1 {
                    restricted = restricted.checked_add(n).ok_or("QD overflow")?;
                }
                continue;
            }
        }
        depth = depth.checked_add(s.dp.unwrap_or(0)).ok_or("QD overflow")?;
    }
    let depth = if restricted > 0 { restricted } else { depth };
    if depth == 0 {
        return Ok(None);
    }
    let q = qual / f64::from(depth);
    if q >= 35.0 {
        return Err("high QD random adjustment unsupported");
    }
    Ok(Some(q))
}
pub fn excess_het(alleles: usize, samples: &[Sample<'_>]) -> Result<Option<String>, &'static str> {
    if !(2..=3).contains(&alleles) || samples.len() > 3 {
        return Err("EH shape budget");
    }
    let mut inputs = Vec::new();
    for s in samples {
        if s.gt.len() != 2 {
            continue;
        }
        if s.gt.iter().all(Option::is_none) {
            if s.pl.is_some() {
                return Err("EH no-call with PL unsupported");
            }
            continue;
        }
        if s.gt.iter().any(Option::is_none) {
            return Err("partial EH genotype");
        }
        let pl = s.pl.ok_or("EH GQ-only branch unsupported")?;
        if pl.len() != alleles * (alleles + 1) / 2 {
            return Err("EH PL width");
        }
        let best = pl
            .iter()
            .enumerate()
            .min_by_key(|(_, v)| *v)
            .map(|(i, _)| i)
            .ok_or("EH empty PL")?;
        if pl.iter().filter(|&&v| v == pl[best]).count() != 1 {
            return Err("EH tied likelihood unsupported");
        }
        let mut alt = 1;
        if alleles > 2 {
            let gt = crate::poly_number_g::genotype(2, alleles, best)?;
            if gt.iter().all(|&a| a != 0) {
                return Err("EH multi-ALT homvar branch unsupported");
            }
            for i in 2..alleles {
                if pl[i * (i + 1) / 2] < pl[alt * (alt + 1) / 2] {
                    alt = i;
                }
            }
        }
        let mut v = [
            pl[0],
            pl[alt * (alt + 1) / 2],
            pl[alt * (alt + 1) / 2 + alt],
        ];
        let min = *v.iter().min().unwrap();
        for x in &mut v {
            *x -= min;
        }
        inputs.push(v);
    }
    Ok(match inputs.len() {
        0 => None,
        1 => Some(crate::bounded_annotations::excess_het_single(&inputs[0])?),
        2 => Some(crate::bounded_annotations::excess_het(&[
            inputs[0], inputs[1],
        ])?),
        3 => Some(crate::bounded_annotations::excess_het_three(&[
            inputs[0], inputs[1], inputs[2],
        ])?),
        _ => return Err("EH sample budget"),
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn high_qd_and_missing_depth_reject_or_omit() {
        let gt = [Some(0), Some(1)];
        let s = Sample {
            gt: &gt,
            ad: Some(&[1, 1]),
            dp: Some(100),
            pl: None,
        };
        assert_eq!(qd(60.0, std::slice::from_ref(&s)).unwrap(), Some(30.0));
        assert!(qd(70.0, &[s]).is_err());
        assert_eq!(
            qd(
                10.0,
                &[Sample {
                    gt: &gt,
                    ad: None,
                    dp: None,
                    pl: None
                }]
            )
            .unwrap(),
            None
        );
    }
}

#[cfg(test)]
mod boundaries {
    use super::*;
    #[test]
    fn missing_is_not_evidence_and_unsupported_is_not_silent() {
        let no = [None, None];
        let gt = [Some(0), Some(1)];
        let mut s = Sample {
            gt: &no,
            ad: None,
            dp: Some(100),
            pl: None,
        };
        assert_eq!(qd(100.0, std::slice::from_ref(&s)).unwrap(), None);
        assert_eq!(excess_het(2, std::slice::from_ref(&s)).unwrap(), None);
        s.pl = Some(&[10, 0, 10]);
        assert!(excess_het(2, std::slice::from_ref(&s)).is_err());
        s.gt = &gt;
        s.pl = None;
        assert!(excess_het(2, std::slice::from_ref(&s)).is_err());
        s.pl = Some(&[0, 0, 10]);
        assert!(excess_het(2, std::slice::from_ref(&s)).is_err());
        s.pl = Some(&[0, 10]);
        assert!(excess_het(2, std::slice::from_ref(&s)).is_err());
        s.ad = Some(&[u32::MAX, 1]);
        assert!(qd(100.0, std::slice::from_ref(&s)).is_err());
    }
}
