//! Independent bounded biallelic/diploid InbreedingCoeff component.
//! Behavioral derivation: Broad Institute GATK 4.7.0.0 InbreedingCoeff and
//! GenotypeUtils (Apache-2.0, Copyright 2021 Broad Institute, Inc.).
//! Newly written Rust; see docs/INBREEDING-COEFF.md. Not wired into a CLI.

#[derive(Clone, Copy, Debug)]
pub enum Call {
    Reference,
    Heterozygous,
    Alternate,
    Uncalled,
}

/// Already-selected diploid samples at one concrete biallelic variant.
/// PL is ordered RR, RA, AA. No pedigree selection or multi-allelic projection.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    pub call: Call,
    pub pl: Option<[u32; 3]>,
    pub gq: Option<u32>,
}

#[derive(Debug)]
pub struct Annotation {
    pub informative_samples: usize,
    /// None means the original minimum sample criterion was not met.
    /// Some("NaN") preserves the original undefined all-homozygous limit.
    pub value: Option<String>,
}

pub fn annotate(samples: &[Sample]) -> Result<Annotation, &'static str> {
    if samples.len() > 32 {
        return Err("InbreedingCoeff component supports at most 32 diploid samples");
    }
    let mut counts = [0.0; 3];
    let mut n = 0;
    for sample in samples {
        if sample.gq.is_some_and(|q| q > 99) {
            return Err("GQ outside verified 0..99");
        }
        let weights = if let Some(pl) = sample.pl {
            if pl.iter().any(|p| *p > 10000) {
                return Err("PL outside bounded 0..10000");
            }
            let min = *pl.iter().min().unwrap();
            let w = pl.map(|p| 10_f64.powf(-f64::from(p - min) / 10.0));
            let sum: f64 = w.iter().sum();
            w.map(|x| x / sum)
        } else {
            match (sample.call, sample.gq) {
                (Call::Reference, Some(0)) => [1.0 / 3.0; 3],
                (Call::Reference, Some(q)) => {
                    let reference = 1.0 - 10_f64.powf(-f64::from(q) / 10.0);
                    [reference, 1.0 - reference, 0.0]
                }
                (Call::Heterozygous | Call::Alternate, Some(_)) => {
                    return Err("called non-reference GQ-only evidence unsupported by original");
                }
                _ => continue,
            }
        };
        n += 1;
        for (count, weight) in counts.iter_mut().zip(weights) {
            *count += weight;
        }
    }
    let value = if n < 10 {
        None
    } else {
        let [r, h, a] = counts;
        let p = (2.0 * r + h) / (2.0 * (r + h + a));
        Some(format_four(1.0 - h / (2.0 * p * (1.0 - p) * n as f64))?)
    };
    Ok(Annotation {
        informative_samples: n,
        value,
    })
}

fn format_four(value: f64) -> Result<String, &'static str> {
    if value.is_nan() {
        return Ok("NaN".into());
    }
    if value.is_infinite() {
        return Ok(if value.is_sign_negative() {
            "-Infinity"
        } else {
            "Infinity"
        }
        .into());
    }
    if value.abs() > 2.0 {
        return Err("coefficient outside verified formatting domain");
    }
    // Java Formatter uses decimal half-up, including negative zero.
    let text = value.abs().to_string();
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let mut scaled = whole.parse::<u32>().map_err(|_| "decimal coefficient")? * 10000;
    for i in 0..4 {
        scaled += u32::from(fraction.as_bytes().get(i).copied().unwrap_or(b'0') - b'0')
            * 10_u32.pow(3 - i as u32);
    }
    scaled += u32::from(fraction.as_bytes().get(4).is_some_and(|d| *d >= b'5'));
    let sign = if value.is_sign_negative() { "-" } else { "" };
    Ok(format!("{sign}{}.{:04}", scaled / 10000, scaled % 10000))
}

#[cfg(test)]
mod tests {
    use super::*;
    const HET: Sample = Sample {
        call: Call::Heterozygous,
        pl: Some([80, 0, 80]),
        gq: None,
    };
    #[test]
    fn count_evidence_not_only_called_genotypes() {
        assert!(annotate(&[HET; 9]).unwrap().value.is_none());
        let mut samples = [HET; 10];
        samples[9] = Sample {
            call: Call::Uncalled,
            pl: None,
            gq: None,
        };
        assert_eq!(annotate(&samples).unwrap().informative_samples, 9);
        samples[9].pl = Some([0; 3]);
        assert_eq!(annotate(&samples).unwrap().informative_samples, 10);
        assert!(annotate(&samples).unwrap().value.is_some());
        assert!(annotate(&[HET; 33]).is_err());
    }
    #[test]
    fn decimal_half_up_and_undefined() {
        assert_eq!(format_four(-0.06245).unwrap(), "-0.0625");
        assert_eq!(format_four(-0.0).unwrap(), "-0.0000");
        assert_eq!(format_four(f64::NAN).unwrap(), "NaN");
    }
}
