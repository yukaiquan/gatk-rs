//! Genotype filters: which samples fail an expression, written to FT.
use super::Filters;
use crate::tools::jexl::{expression::Trouble, sample::SampleFields, site::Site};
use crate::{Failure, vcf::genotypes::Genotypes};
use std::borrow::Cow;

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

/// Add the names of the filters that each sample fails. `missing` is the answer of an
/// expression that needs a missing value.
pub(super) fn apply<'a>(
    filters: &'a Filters,
    genotypes: &mut Genotypes<'a>,
    site: &Site,
    missing: bool,
) -> Result<(), Failure> {
    let fields = SampleFields::new(filters.fields.names(), genotypes);
    let mut failed: Vec<&'a str> = Vec::new();
    for sample in 0..genotypes.samples() {
        // GATK leaves a sample without a call as it is.
        if !genotypes.is_called(sample) {
            continue;
        }
        let before = genotypes.filters(sample).map(str::to_owned);
        failed.clear();
        for (name, expression) in &filters.list {
            let mut value = |field| fields.value(field, genotypes, sample, site);
            let holds = expression.matches(Trouble::CountsAsMissing, &mut value)?;
            if holds.unwrap_or(missing) != filters.invert {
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
    use crate::tools::jexl::sample;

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
            let filters = Filters::new(names.collect(), expressions, Some(invert))?;
            sample::check_names(filters.fields.names()).map(|()| filters)
        };
        let text = |filters: &Filters, info: &'static str| {
            let mut cols = cols;
            cols[7] = info;
            let mut genotypes = Genotypes::read(&cols, &[9, 10, 11, 12], 3).unwrap();
            let record = crate::tools::variant_filtration::record(&cols, &[]).unwrap();
            let is_flag = |_: &str| Some(false);
            let site = Site::new(record, &filters.site, &is_flag, &|| Ok(None));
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
