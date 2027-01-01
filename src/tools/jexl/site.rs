//! What an expression sees of a record: QUAL, the INFO fields, the filters and questions.
use super::expression::Value;
use crate::{
    Failure,
    vcf::{genotypes::Genotypes, properties::Properties},
};
use std::cell::RefCell;

/// A field of an expression for a record, as GATK's `VariantJEXLContext` has it.
enum Field {
    /// An INFO field, or else a filter of that name.
    Info(String),
    Quality,
    Contig,
    Start,
    Kind,
    AlleleCount,
    /// Whether the record has a filter, as the texts "1" and "0".
    Filtered,
    /// `vc.getAttribute`, which has `null` for a field that is not there.
    Attribute(String),
    HasAttribute(String),
    /// Whether the record is of one of these kinds, or of none of them.
    Is(&'static str),
    IsVariant,
    IsBiallelic,
    IsFiltered(bool),
    Genotypes(Ask),
}

/// A question to the genotypes.
enum Ask {
    /// How many samples are like this.
    Count(Like),
    /// How many alleles are called.
    Called,
    /// Whether the samples have an alternate allele, or whether they have none.
    Polymorphic(bool),
    Sample {
        name: String,
        /// Its number among the genotypes, if it is there.
        number: Option<usize>,
        what: What,
    },
}

enum What {
    Is(Like),
    Filtered,
    Depth,
    Quality,
    Ploidy,
    /// The AD of an allele.
    AlleleDepth(usize),
}

/// The types of a genotype.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Like {
    Hom,
    HomRef,
    HomVar,
    Het,
    Called,
    NoCall,
    /// With called and missing alleles.
    Mixed,
}

impl Like {
    /// `Genotype.getType` and the questions that go by it.
    pub fn holds(self, genotypes: &Genotypes, sample: usize) -> bool {
        let alleles = genotypes.alleles(sample);
        let missing = alleles.iter().any(Option::is_none);
        let called = genotypes.is_called(sample);
        match self {
            Self::Hom => genotypes.is_hom(sample).is_some(),
            Self::HomRef => genotypes.is_hom(sample) == Some(0),
            Self::HomVar => genotypes.is_hom(sample).is_some_and(|allele| allele > 0),
            Self::Het => genotypes.is_het(sample),
            Self::Called => called,
            Self::NoCall => missing && !called,
            Self::Mixed => missing && called,
        }
    }
}

/// The argument of a method, without its quotes.
fn argument<'a>(text: &'a str, method: &str) -> Option<&'a str> {
    let inside = text.strip_prefix(method)?.strip_prefix('(')?;
    let inside = inside.strip_suffix(')')?;
    let quote = inside.chars().next().filter(|c| matches!(c, '\'' | '"'))?;
    let text = inside.strip_prefix(quote)?.strip_suffix(quote)?;
    (!text.contains(quote)).then_some(text)
}

impl Field {
    /// `None` for what is not supported.
    fn of(name: &str) -> Option<Self> {
        if let Some(call) = name.strip_prefix("vc.") {
            return Self::call(call);
        }
        Some(match name {
            "QUAL" => Self::Quality,
            "CHROM" => Self::Contig,
            "POS" => Self::Start,
            "TYPE" => Self::Kind,
            "N_ALLELES" => Self::AlleleCount,
            "FILTER" => Self::Filtered,
            "homRefCount" => Self::Genotypes(Ask::Count(Like::HomRef)),
            "hetCount" => Self::Genotypes(Ask::Count(Like::Het)),
            "homVarCount" => Self::Genotypes(Ask::Count(Like::HomVar)),
            "vc" | "ALLELES" => return None,
            _ => Self::Info(name.to_owned()),
        })
    }

    /// A method of `VariantContext`.
    fn call(call: &str) -> Option<Self> {
        if let Some(key) = argument(call, "getAttribute") {
            return Some(Self::Attribute(key.to_owned()));
        }
        if let Some(key) = argument(call, "hasAttribute") {
            return Some(Self::HasAttribute(key.to_owned()));
        }
        if let Some(rest) = call.strip_prefix("getGenotype(") {
            let quote = rest.chars().next().filter(|c| matches!(c, '\'' | '"'))?;
            let (name, method) = rest[1..].split_once(quote)?;
            return Some(Self::Genotypes(Ask::Sample {
                name: name.to_owned(),
                number: None,
                what: What::of(method.strip_prefix(").")?)?,
            }));
        }
        Some(match call {
            "getPhredScaledQual()" => Self::Quality,
            "getContig()" => Self::Contig,
            "getStart()" => Self::Start,
            "getType()" => Self::Kind,
            "getNAlleles()" => Self::AlleleCount,
            "isSNP()" => Self::Is("SNP"),
            "isIndel()" => Self::Is("INDEL"),
            "isMNP()" => Self::Is("MNP"),
            "isMixed()" => Self::Is("MIXED"),
            "isSymbolic()" => Self::Is("SYMBOLIC"),
            "isVariant()" => Self::IsVariant,
            "isBiallelic()" => Self::IsBiallelic,
            "isFiltered()" => Self::IsFiltered(true),
            "isNotFiltered()" => Self::IsFiltered(false),
            "isPolymorphicInSamples()" => Self::Genotypes(Ask::Polymorphic(true)),
            "isMonomorphicInSamples()" => Self::Genotypes(Ask::Polymorphic(false)),
            "getCalledChrCount()" => Self::Genotypes(Ask::Called),
            "getHomRefCount()" => Self::Genotypes(Ask::Count(Like::HomRef)),
            "getHetCount()" => Self::Genotypes(Ask::Count(Like::Het)),
            "getHomVarCount()" => Self::Genotypes(Ask::Count(Like::HomVar)),
            "getNoCallCount()" => Self::Genotypes(Ask::Count(Like::NoCall)),
            "getMixedCount()" => Self::Genotypes(Ask::Count(Like::Mixed)),
            _ => return None,
        })
    }

    /// Whether the answer is a yes or a no.
    fn is_question(&self) -> bool {
        match self {
            Self::HasAttribute(_)
            | Self::Is(_)
            | Self::IsVariant
            | Self::IsBiallelic
            | Self::IsFiltered(_)
            | Self::Genotypes(Ask::Polymorphic(_)) => true,
            Self::Genotypes(Ask::Sample { what, .. }) => {
                matches!(what, What::Is(_) | What::Filtered)
            }
            _ => false,
        }
    }
}

impl What {
    /// A method of `Genotype`.
    fn of(call: &str) -> Option<Self> {
        if let Some(index) = call.strip_prefix("getAD().") {
            let digits = index.bytes().all(|b| b.is_ascii_digit());
            return (digits && index.len() < 4)
                .then(|| index.parse().map(Self::AlleleDepth).ok())?;
        }
        Some(match call {
            "isHom()" => Self::Is(Like::Hom),
            "isHomRef()" => Self::Is(Like::HomRef),
            "isHomVar()" => Self::Is(Like::HomVar),
            "isHet()" => Self::Is(Like::Het),
            "isCalled()" => Self::Is(Like::Called),
            "isNoCall()" => Self::Is(Like::NoCall),
            "isMixed()" => Self::Is(Like::Mixed),
            "isFiltered()" => Self::Filtered,
            "getDP()" => Self::Depth,
            "getGQ()" => Self::Quality,
            "getPloidy()" => Self::Ploidy,
            _ => return None,
        })
    }
}

/// Whether the field is a question that holds or not, so that it needs no comparison.
pub(super) fn is_question(name: &str) -> bool {
    name.starts_with("vc.") && Field::of(name).is_some_and(|field| field.is_question())
}

/// The fields of some expressions, by their numbers.
pub(in crate::tools) struct SiteFields(Vec<Field>);

impl SiteFields {
    /// Refuses names that are not supported.
    pub fn new(names: &[String]) -> Result<Self, Failure> {
        let known = |name: &String| {
            let error = || format!("expressions with {name} are not supported");
            Field::of(name).ok_or_else(|| Failure::from(error()))
        };
        names.iter().map(known).collect::<Result<_, _>>().map(Self)
    }

    /// The first name that needs the genotypes.
    pub fn about_genotypes<'a>(&self, names: &'a [String]) -> Option<&'a str> {
        let at = self.0.iter().position(|x| matches!(x, Field::Genotypes(_)));
        at.map(|at| names[at].as_str())
    }

    /// Tell which samples the genotypes of the records will have.
    pub fn resolve(&mut self, samples: &[&str]) {
        for field in &mut self.0 {
            if let Field::Genotypes(Ask::Sample { name, number, .. }) = field {
                *number = samples.iter().position(|sample| sample == name);
            }
        }
    }
}

/// A record as an expression sees it.
#[derive(Clone, Copy)]
pub(in crate::tools) struct Record<'a> {
    pub contig: &'a str,
    pub start: i32,
    pub reference: &'a str,
    /// The ALT column.
    pub alternate: &'a str,
    pub quality: &'a str,
    pub info: &'a str,
    /// The filters that the record had before.
    pub filters: &'a [&'a str],
    /// INFO fields that the tool has given another value.
    pub changed: &'a [(&'static str, Value<'a>)],
}

/// Whether the header declares an INFO field as a flag, if it does declare it.
pub(in crate::tools) type IsFlag<'f> = dyn Fn(&str) -> Option<bool> + 'f;

/// Gives the genotypes of a record when they are needed. `None` for a VCF without samples.
pub(in crate::tools) type ReadGenotypes<'f> =
    dyn Fn() -> Result<Option<&'f Genotypes<'f>>, Failure> + 'f;

/// A record and the values that the expressions have asked for.
pub(in crate::tools) struct Site<'a, 'f> {
    record: Record<'a>,
    /// The fields of the expressions.
    fields: &'f SiteFields,
    is_flag: &'f IsFlag<'f>,
    genotypes: &'f ReadGenotypes<'f>,
    values: RefCell<Vec<Option<Value<'a>>>>,
}

impl<'a, 'f> Site<'a, 'f> {
    pub fn new(
        record: Record<'a>,
        fields: &'f SiteFields,
        is_flag: &'f IsFlag<'f>,
        genotypes: &'f ReadGenotypes<'f>,
    ) -> Self {
        Self {
            record,
            fields,
            is_flag,
            genotypes,
            values: RefCell::new(vec![None; fields.0.len()]),
        }
    }

    /// The value of the field with this number.
    pub fn value(&self, field: usize) -> Result<Value<'a>, Failure> {
        if let Some(value) = self.values.borrow()[field] {
            return Ok(value);
        }
        let value = self.look_up(&self.fields.0[field])?;
        self.values.borrow_mut()[field] = Some(value);
        Ok(value)
    }

    fn look_up(&self, field: &Field) -> Result<Value<'a>, Failure> {
        let record = &self.record;
        let alternates = || match record.alternate {
            "." => 0,
            list => 1 + list.bytes().filter(|b| *b == b',').count(),
        };
        let kind = || Properties::from_alleles(record.reference, record.alternate).map(|x| x.kind);
        Ok(match field {
            Field::Info(name) => match self.info(name)? {
                // A filter that is called like the field answers for it.
                Value::Missing if record.filters.contains(&name.as_str()) => Value::Text("1"),
                value => value,
            },
            Field::Attribute(name) => match self.info(name)? {
                Value::Missing => Value::Null,
                value => value,
            },
            Field::HasAttribute(name) => Value::Bool(!matches!(self.info(name)?, Value::Missing)),
            Field::Quality => {
                let quality = crate::vcf::quality::display(record.quality)?.parse();
                Value::Real(quality.map_err(|_| Failure::malformed("invalid QUAL"))?)
            }
            Field::Contig => Value::Text(record.contig),
            Field::Start => Value::Integer(record.start),
            Field::Kind => Value::Text(kind()?),
            Field::AlleleCount => Value::Integer(1 + alternates() as i32),
            Field::Filtered => Value::Text(if record.filters.is_empty() { "0" } else { "1" }),
            Field::IsFiltered(yes) => Value::Bool(record.filters.is_empty() != *yes),
            Field::Is(one) => Value::Bool(kind()? == *one),
            Field::IsVariant => Value::Bool(kind()? != "NO_VARIATION"),
            Field::IsBiallelic => Value::Bool(alternates() == 1),
            Field::Genotypes(Ask::Polymorphic(yes)) => {
                let varies = kind()? != "NO_VARIATION"
                    && (self.genotypes)()?.is_none_or(|genotypes| {
                        let counts = genotypes.counts(1 + alternates());
                        counts.alleles[0] != counts.total()
                    });
                Value::Bool(varies == *yes)
            }
            Field::Genotypes(ask) => ask.answer((self.genotypes)()?, 1 + alternates()),
        })
    }

    fn info(&self, name: &str) -> Result<Value<'a>, Failure> {
        if let Some((_, value)) = self.record.changed.iter().rev().find(|x| x.0 == name) {
            return Ok(*value);
        }
        let is_flag = (self.is_flag)(name);
        let mut found = Value::Missing;
        for item in self.record.info.split(';') {
            let Some(rest) = item.strip_prefix(name) else {
                continue;
            };
            match rest.strip_prefix('=') {
                None if !rest.is_empty() => {}
                _ if is_flag.is_none() => {
                    return Err(format!("INFO/{name} is filtered on but not declared").into());
                }
                Some("0") if is_flag == Some(true) => {}
                Some("") => found = Value::Text("."),
                Some(list) if list.contains(',') => found = Value::List,
                Some(value) => found = Value::Text(value),
                None if is_flag == Some(false) => found = Value::Text("."),
                None => found = Value::Flag,
            }
        }
        Ok(found)
    }
}

impl Ask {
    fn answer(&self, genotypes: Option<&Genotypes>, alleles: usize) -> Value<'static> {
        let samples = genotypes.map_or(0, Genotypes::samples);
        let count = |like: Like| {
            let holds = |x: &Genotypes| (0..samples).filter(|&s| like.holds(x, s)).count();
            Value::Integer(genotypes.map_or(0, holds) as i32)
        };
        match self {
            Self::Count(like) => count(*like),
            Self::Called => Value::Integer(genotypes.map_or(0, |x| x.counts(alleles).total())),
            Self::Polymorphic(_) => unreachable!("needs the alleles"),
            Self::Sample { number, what, .. } => {
                let (Some(genotypes), Some(sample)) = (genotypes, *number) else {
                    return Value::Fault("vc.getGenotype names a sample that is not there");
                };
                // GATK has -1 for a missing DP and GQ.
                let number = |x: Option<i32>| Value::Integer(x.unwrap_or(-1));
                match what {
                    What::Is(like) => Value::Bool(like.holds(genotypes, sample)),
                    What::Filtered => Value::Bool(genotypes.filters(sample).is_some()),
                    What::Depth => number(genotypes.depth(sample)),
                    What::Quality => number(genotypes.quality(sample)),
                    What::Ploidy => Value::Integer(genotypes.alleles(sample).len() as i32),
                    What::AlleleDepth(allele) => match genotypes.allele_depths(sample) {
                        None => Value::Null,
                        Some(list) => match list.split(',').nth(*allele).map(str::parse) {
                            Some(Ok(depth)) => Value::Integer(depth),
                            _ => Value::Fault("getAD() has no value for an allele of that number"),
                        },
                    },
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_those_of_htsjdk() {
        let names = ["DB", "QD", "DP"].map(str::to_owned);
        let is_flag = |name: &str| Some(name == "DB");
        let find = |info: &str| {
            let cols = ["1", "5", ".", "A", "C", "."];
            let record = Record {
                contig: cols[0],
                start: 5,
                reference: cols[3],
                alternate: cols[4],
                quality: cols[5],
                info,
                filters: &["DP"],
                changed: &[],
            };
            let fields = SiteFields::new(&names).unwrap();
            let site = Site::new(record, &fields, &is_flag, &|| Ok(None));
            [0, 1, 2].map(|field| match site.value(field).unwrap() {
                Value::Missing => "missing".to_owned(),
                Value::List => "list".to_owned(),
                Value::Flag => "flag".to_owned(),
                Value::Text(text) => text.to_owned(),
                _ => unreachable!(),
            })
        };
        assert_eq!(find("DB;QD=2.5;DP=7"), ["flag", "2.5", "7"]);
        assert_eq!(find("DB=0;QD=1,2;DPX=7"), ["missing", "list", "1"]);
        assert_eq!(find("DB=1;QD;DP="), ["1", ".", "."]);
        assert_eq!(find("."), ["missing", "missing", "1"]);
    }
}
