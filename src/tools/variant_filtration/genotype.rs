//! Genotype filters: which samples fail an expression, written to FT.
use super::{Filters, expression::Value, site::Site};
use crate::{Failure, vcf::genotypes::Genotypes};
use std::borrow::Cow;

/// Names that stand for something else in GATK's genotype expressions than a FORMAT field.
const SPECIAL: &[&str] = &[
    "g",
    "GT",
    "FT",
    "AD",
    "PL",
    "isCalled",
    "isNoCall",
    "isMixed",
    "isAvailable",
    "isPassFT",
];

pub(super) fn filter_name(name: &str) -> Result<String, Failure> {
    let plain = |b: u8| b.is_ascii_alphanumeric() || b"_-.".contains(&b);
    match name {
        "" | "PASS" | "." => Err("invalid genotype filter name".into()),
        _ if name.len() > 128 || !name.bytes().all(plain) => {
            Err("invalid genotype filter name".into())
        }
        _ => Ok(name.to_owned()),
    }
}

/// Refuse the names that are not supported.
pub(super) fn check_name(name: &str) -> Result<(), Failure> {
    match SPECIAL.contains(&name) {
        true => Err(format!("genotype filter expressions with {name} are not supported").into()),
        false => super::site::check_name(name),
    }
}

/// Where a genotype expression finds a field.
#[derive(Clone, Copy)]
enum Field {
    Depth,
    Quality,
    Het,
    Hom,
    HomRef,
    HomVar,
    /// The place in FORMAT, or nothing if only the site can have it.
    Other(Option<usize>),
}

impl Field {
    fn of(name: &str, genotypes: &Genotypes) -> Self {
        match name {
            "DP" => Self::Depth,
            "GQ" => Self::Quality,
            "isHet" => Self::Het,
            "isHom" => Self::Hom,
            "isHomRef" => Self::HomRef,
            "isHomVar" => Self::HomVar,
            _ => Self::Other(genotypes.place(name)),
        }
    }

    /// What the sample itself has, if anything.
    fn value<'v>(self, genotypes: &'v Genotypes, sample: usize) -> Option<Value<'v>> {
        // These are the texts "1" and "0" for JEXL.
        let truth = |holds: bool| Some(Value::Text(if holds { "1" } else { "0" }));
        match self {
            Self::Depth => genotypes.depth(sample).map(Value::Integer),
            // GATK has -1 for a missing GQ.
            Self::Quality => Some(Value::Integer(genotypes.quality(sample).unwrap_or(-1))),
            Self::Het => truth(genotypes.is_het(sample)),
            Self::Hom => truth(genotypes.is_hom(sample).is_some()),
            Self::HomRef => truth(genotypes.is_hom(sample) == Some(0)),
            Self::HomVar => truth(genotypes.is_hom(sample).is_some_and(|allele| allele > 0)),
            Self::Other(place) => genotypes.text(sample, place?).map(Value::Text),
        }
    }
}

/// Add the names of the filters that each sample fails. `missing` is the answer of an
/// expression that needs a missing value.
pub(super) fn apply<'a>(
    filters: &'a Filters,
    genotypes: &mut Genotypes<'a>,
    site: &Site,
    missing: bool,
) -> Result<(), Failure> {
    let names = filters.fields.names();
    let fields: Vec<Field> = names.iter().map(|n| Field::of(n, genotypes)).collect();
    let mut failed: Vec<&'a str> = Vec::new();
    for sample in 0..genotypes.samples() {
        // GATK leaves a sample without a call as it is.
        if !genotypes.is_called(sample) {
            continue;
        }
        let before = genotypes.filters(sample).map(str::to_owned);
        failed.clear();
        for (name, expression) in &filters.list {
            let mut value = |field: usize| {
                if let Some(value) = fields[field].value(genotypes, sample) {
                    return Ok(value);
                }
                // A filter with the name of the field in its own answers for it.
                let named = |before: &String| before.contains(&names[field]);
                match before.as_ref().is_some_and(named) {
                    true => Ok(Value::Text("1")),
                    false => site.value(field),
                }
            };
            if expression.matches(&mut value)?.unwrap_or(missing) != filters.invert {
                failed.push(name);
            }
        }
        let names = match (before, failed.as_slice()) {
            (Some(before), []) => Some(before.into()),
            (Some(before), _) => {
                let mut names: Vec<&str> = before.split(';').collect();
                names.extend(&failed);
                names.sort_unstable();
                Some(names.join(";").into())
            }
            (None, []) => None,
            (None, [name]) => Some(Cow::Borrowed(*name)),
            (None, _) => {
                failed.sort_unstable();
                Some(failed.join(";").into())
            }
        };
        genotypes.set_filters(sample, names);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_fail_by_name() {
        let cols = [
            "1",
            "5",
            ".",
            "A",
            "C,*",
            ".",
            ".",
            "DP=9",
            "GT:DP:FT:GQ:PGT",
            "0/1:3:b:20:0|1",
            "1/2:.:.:.",
            "./.:0",
            "2/2:12:.:7",
        ];
        let filters = |expressions: &[&str], invert| {
            let names = ["x", "a"][..expressions.len()]
                .iter()
                .map(|n| n.to_string());
            Filters::new(names.collect(), expressions, Some(invert), check_name)
        };
        let text = |filters: &Filters, info: &'static str| {
            let mut cols = cols;
            cols[7] = info;
            let mut genotypes = Genotypes::read(&cols, &[9, 10, 11, 12], 3).unwrap();
            let site = Site::new(&cols, &[], filters.fields.names(), &|_| Some(false));
            apply(filters, &mut genotypes, &site, false).unwrap();
            let mut out = Vec::new();
            genotypes.write(&mut out, |_| true).unwrap();
            String::from_utf8(out).unwrap()
        };
        let both = filters(&["DP < 10", "GQ <= 7.0"], false).unwrap();
        assert_eq!(
            text(&both, "DP=9"),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b;x:20:0|1\t1/2:.:a;x\t./.:0:PASS\t2/2:12:a:7"
        );
        assert_eq!(
            text(&filters(&["isHet == 1"], true).unwrap(), "."),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b:20:0|1\t1/2:.:PASS\t./.:0:PASS\t2/2:12:x:7"
        );
        assert_eq!(
            text(&filters(&["DP < 10"], false).unwrap(), "."),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b;x:20:0|1\t1/2:.:PASS\t./.:0:PASS\t2/2:12:PASS:7"
        );
        // A sample without DP takes that of the site.
        let joined = "isHomVar == 1 && GQ < 8 || !(DP > 9) && isHet == 1";
        assert_eq!(
            text(&filters(&[joined], false).unwrap(), "DP=9"),
            "\tGT:DP:FT:GQ:PGT\t0/1:3:b;x:20:0|1\t1/2:.:x\t./.:0:PASS\t2/2:12:x:7"
        );
        for bad in ["AD < 3", "vc < 1", "isHet"] {
            assert!(filters(&[bad], false).is_err(), "{bad}");
        }
    }
}
