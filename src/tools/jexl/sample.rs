//! What a genotype expression sees of a sample: its FORMAT fields, and those of the site.
use super::{
    expression::Value,
    site::{Like, Site, SiteFields},
};
use crate::{Failure, vcf::genotypes::Genotypes};

/// Names that stand for something else in GATK's genotype expressions than a FORMAT field,
/// and that are not supported.
const SPECIAL: &[&str] = &["g", "GT", "AD", "PL"];

/// Refuse the names that are not supported.
pub(in crate::tools) fn check_names(names: &[String]) -> Result<(), Failure> {
    match names.iter().find(|name| SPECIAL.contains(&name.as_str())) {
        Some(name) => {
            Err(format!("genotype filter expressions with {name} are not supported").into())
        }
        None => SiteFields::new(names).map(drop),
    }
}

/// Where a genotype expression finds a field.
#[derive(Clone, Copy)]
enum Field {
    Depth,
    Quality,
    Is(Like),
    Available,
    /// Without a filter of its own.
    Passes,
    Filters,
    /// The place in FORMAT, or nothing if only the site can have it.
    Other(Option<usize>),
}

impl Field {
    fn of(name: &str, genotypes: &Genotypes) -> Self {
        match name {
            "DP" => Self::Depth,
            "GQ" => Self::Quality,
            "FT" => Self::Filters,
            "isHet" => Self::Is(Like::Het),
            "isHom" => Self::Is(Like::Hom),
            "isHomRef" => Self::Is(Like::HomRef),
            "isHomVar" => Self::Is(Like::HomVar),
            "isCalled" => Self::Is(Like::Called),
            "isNoCall" => Self::Is(Like::NoCall),
            "isMixed" => Self::Is(Like::Mixed),
            "isAvailable" => Self::Available,
            "isPassFT" => Self::Passes,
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
            Self::Is(like) => truth(like.holds(genotypes, sample)),
            Self::Available => truth(!genotypes.alleles(sample).is_empty()),
            Self::Passes => truth(genotypes.filters(sample).is_none()),
            Self::Filters => Some(Value::Text(genotypes.filters(sample).unwrap_or("PASS"))),
            Self::Other(place) => genotypes.text(sample, place?).map(Value::Text),
        }
    }
}

/// The fields of some expressions for the samples of one record.
pub(in crate::tools) struct SampleFields<'a> {
    names: &'a [String],
    fields: Vec<Field>,
}

impl<'a> SampleFields<'a> {
    pub fn new(names: &'a [String], genotypes: &Genotypes) -> Self {
        let fields = names.iter().map(|n| Field::of(n, genotypes)).collect();
        Self { names, fields }
    }

    /// The value of a field, which the site can have if the sample does not.
    pub fn value<'v, 's: 'v>(
        &self,
        field: usize,
        genotypes: &'v Genotypes,
        sample: usize,
        site: &Site<'s, '_>,
    ) -> Result<Value<'v>, Failure> {
        if let Some(value) = self.fields[field].value(genotypes, sample) {
            return Ok(value);
        }
        // A filter with the name of the field in its own answers for it.
        let named = |filters: &str| filters.contains(&self.names[field]);
        match genotypes.filters(sample).is_some_and(named) {
            true => Ok(Value::Text("1")),
            false => site.value(field),
        }
    }
}
