//! `-select` and `--select-genotype-expressions`: records for which an expression holds
//! (`SelectVariants.passesJexlFilters`).
use crate::tools::jexl::{
    expression::{Expression, Fields, Trouble, Value},
    sample::{self, SampleFields},
    site::{IsFlag, ReadGenotypes, Record, Site, SiteFields},
};
use crate::{Failure, vcf::genotypes::Counts};

/// The options about expressions.
#[derive(Default)]
pub(super) struct Select {
    pub site: Vec<String>,
    pub genotype: Vec<String>,
    /// `--invertSelect`
    pub invert: bool,
    /// `--apply-jexl-filters-first`: before samples and alleles are left out.
    pub first: bool,
}

pub(super) struct Expressions {
    site: Group,
    genotype: Group,
    invert: bool,
    pub first: bool,
}

struct Group {
    /// In the order in which GATK tries them.
    list: Vec<Expression>,
    fields: Fields,
    known: SiteFields,
}

impl Group {
    /// `name` is what GATK calls the expressions, before their numbers.
    fn new(name: &str, sources: &[String]) -> Result<Self, Failure> {
        let mut fields = Fields::default();
        let order = hash_map_order(name, sources.len()).into_iter();
        let list = order.map(|i| Expression::parse(&sources[i], &mut fields));
        let list = list.collect::<Result<_, _>>()?;
        let known = SiteFields::new(fields.names())?;
        Ok(Self {
            list,
            fields,
            known,
        })
    }
}

/// The numbers of the texts `name` + number below `count`, in the order of a
/// `java.util.HashMap` that they were put into one after the other.
fn hash_map_order(name: &str, count: usize) -> Vec<usize> {
    let hash = |i: &usize| {
        let text = format!("{name}{i}");
        let hash = text.bytes().fold(0u32, |hash, b| {
            hash.wrapping_mul(31).wrapping_add(u32::from(b))
        });
        hash ^ hash >> 16
    };
    let mut buckets = 16;
    while count > buckets * 3 / 4 {
        buckets *= 2;
    }
    let mut order: Vec<usize> = (0..count).collect();
    order.sort_by_key(|i| hash(i) as usize & (buckets - 1));
    order
}

impl Expressions {
    /// `None` without any expression.
    pub fn new(options: &Select) -> Result<Option<Self>, Failure> {
        if options.site.is_empty() && options.genotype.is_empty() {
            return Ok(None);
        }
        let genotype = Group::new("genotype-select-", &options.genotype)?;
        sample::check_names(genotype.fields.names())?;
        Ok(Some(Self {
            site: Group::new("select-", &options.site)?,
            genotype,
            invert: options.invert,
            first: options.first,
        }))
    }

    /// Tell which samples the genotypes of the records will have.
    pub fn resolve(&mut self, samples: &[&str]) {
        self.site.known.resolve(samples);
        self.genotype.known.resolve(samples);
    }

    /// Whether one of the expressions holds. `genotypes` reads the genotypes when they are
    /// needed.
    pub fn pass<'f>(
        &'f self,
        record: Record,
        is_flag: &'f IsFlag<'f>,
        genotypes: &'f ReadGenotypes<'f>,
    ) -> Result<bool, Failure> {
        let answer = self.any_holds(record, is_flag, genotypes);
        answer.map_err(|mut failure| {
            failure.message = format!("{}:{}: {}", record.contig, record.start, failure.message);
            failure
        })
    }

    fn any_holds<'f>(
        &'f self,
        record: Record,
        is_flag: &'f IsFlag<'f>,
        genotypes: &'f ReadGenotypes<'f>,
    ) -> Result<bool, Failure> {
        let holds = |answer: Option<bool>| answer.unwrap_or(false) != self.invert;
        let site = Site::new(record, &self.site.known, is_flag, genotypes);
        for expression in &self.site.list {
            if holds(expression.matches(Trouble::Stops, &mut |x| site.value(x))?) {
                return Ok(true);
            }
        }
        if self.genotype.list.is_empty() {
            return Ok(false);
        }
        let Some(samples) = genotypes()? else {
            return Ok(false);
        };
        let site = Site::new(record, &self.genotype.known, is_flag, genotypes);
        let fields = SampleFields::new(self.genotype.fields.names(), samples);
        for expression in &self.genotype.list {
            for sample in 0..samples.samples() {
                let mut value = |field| fields.value(field, samples, sample, &site);
                if holds(expression.matches(Trouble::Stops, &mut value)?) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// INFO fields that have another value than in the text of the record.
pub(super) type Changed<'a> = Vec<(&'static str, Value<'a>)>;

/// The value of an INFO field as it is in the record.
pub(super) fn given<'a>(info: &'a str, key: &str) -> Option<Value<'a>> {
    let value = |item: &'a str| item.strip_prefix(key)?.strip_prefix('=');
    let text = info.split(';').filter_map(value).next_back()?;
    Some(match text.contains(',') {
        true => Value::List,
        false => Value::Text(text),
    })
}

/// AC, AF and AN after they were counted anew: numbers and no longer texts. With `clear`, a
/// site without any call has none of them.
pub(super) fn counted(counts: &Counts, clear: bool, changed: &mut Changed) {
    let total = counts.total();
    let (ac, af) = match &counts.alleles[1..] {
        _ if clear && total == 0 => (Value::Missing, Value::Missing),
        [] => (Value::Missing, Value::Missing),
        [n] => {
            let frequency = match total {
                0 => 0.0,
                _ => f64::from(*n) / f64::from(total),
            };
            (Value::Integer(*n), Value::Real(frequency))
        }
        _ => (Value::List, Value::List),
    };
    let an = match clear && total == 0 {
        true => Value::Missing,
        false => Value::Integer(total),
    };
    changed.extend([("AC", ac), ("AF", af), ("AN", an)]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expressions_are_tried_in_the_order_of_java() {
        // `new ArrayList<>(map.keySet())` after as many calls of `put`.
        assert_eq!(hash_map_order("select-", 3), [2, 1, 0]);
        let more = [6, 5, 8, 7, 2, 13, 1, 12, 4, 11, 3, 10, 9, 0];
        assert_eq!(hash_map_order("select-", 14), more);
        let more = [0, 3, 4, 1, 2, 7, 13, 8, 12, 5, 11, 6, 10, 9];
        assert_eq!(hash_map_order("genotype-select-", 14), more);
    }
}
