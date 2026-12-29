//! What an expression sees of a record: QUAL, the INFO fields and the filters.
use super::expression::Value;
use crate::Failure;
use std::cell::RefCell;

/// Names that stand for something else in GATK's expressions than an INFO field.
const SPECIAL: &[&str] = &[
    "vc",
    "CHROM",
    "POS",
    "TYPE",
    "ALLELES",
    "N_ALLELES",
    "FILTER",
    "homRefCount",
    "hetCount",
    "homVarCount",
];

/// Refuse the names that are not supported.
pub(super) fn check_name(name: &str) -> Result<(), Failure> {
    match SPECIAL.contains(&name) {
        true => Err(format!("filter expressions with {name} are not supported").into()),
        false => Ok(()),
    }
}

/// A record and the values that the expressions have asked for.
pub(super) struct Site<'a> {
    cols: &'a [&'a str],
    /// The filters that the record had before.
    filters: &'a [&'a str],
    /// The fields of the expressions.
    names: &'a [String],
    /// Whether the header declares an INFO field as a flag, if it does declare it.
    is_flag: &'a dyn Fn(&str) -> Option<bool>,
    values: RefCell<Vec<Option<Value<'a>>>>,
}

impl<'a> Site<'a> {
    pub fn new(
        cols: &'a [&'a str],
        filters: &'a [&'a str],
        names: &'a [String],
        is_flag: &'a dyn Fn(&str) -> Option<bool>,
    ) -> Self {
        Self {
            cols,
            filters,
            names,
            is_flag,
            values: RefCell::new(vec![None; names.len()]),
        }
    }

    /// The value of the field with this number.
    pub fn value(&self, field: usize) -> Result<Value<'a>, Failure> {
        if let Some(value) = self.values.borrow()[field] {
            return Ok(value);
        }
        let value = self.look_up(&self.names[field])?;
        self.values.borrow_mut()[field] = Some(value);
        Ok(value)
    }

    fn look_up(&self, name: &str) -> Result<Value<'a>, Failure> {
        if name == "QUAL" {
            let quality = crate::vcf::quality::display(self.cols[5])?.parse();
            return Ok(Value::Real(
                quality.map_err(|_| Failure::malformed("invalid QUAL"))?,
            ));
        }
        let is_flag = (self.is_flag)(name);
        let mut found = Value::Missing;
        for item in self.cols[7].split(';') {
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
        // A filter that is called like the field answers for it.
        if matches!(found, Value::Missing) && self.filters.contains(&name) {
            found = Value::Text("1");
        }
        Ok(found)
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
            let cols = ["1", "5", ".", "A", "C", ".", "DP", info];
            let site = Site::new(&cols, &["DP"], &names, &is_flag);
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
