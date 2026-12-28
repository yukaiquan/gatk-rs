//! One `--filter-expression`: a field compared with a number, not general JEXL.
use crate::Failure;
use std::cmp::Ordering;

const FIELDS: &[&str] = &[
    "QUAL",
    "QD",
    "FS",
    "SOR",
    "MQ",
    "MQRankSum",
    "ReadPosRankSum",
    "DP",
];

pub(super) struct Expression {
    pub field: String,
    operator: String,
    threshold: f64,
    /// The expression as given, for the header.
    pub source: String,
}
impl Expression {
    pub fn parse(source: &str) -> Result<Self, Failure> {
        if source.len() > 4096 || source.bytes().any(|b| b.is_ascii_control()) {
            return Err(Failure::from(
                "expression must be one bounded line without control characters",
            ));
        }
        let tokens: Vec<_> = source.split_ascii_whitespace().collect();
        if tokens.len() != 3
            || !FIELDS.contains(&tokens[0])
            || !["<", "<=", ">", ">="].contains(&tokens[1])
        {
            return Err(Failure::from(
                "supported expression: QUAL/QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum/DP <, <=, > or >= finite decimal; separate tokens with spaces. || and && are not supported; do not split && into several filters, that marks more sites",
            ));
        }
        let threshold = tokens[2]
            .parse::<f64>()
            .map_err(|_| Failure::from("invalid decimal threshold"))?;
        if !tokens[2].contains('.')
            || !threshold.is_finite()
            || threshold.is_subnormal()
            || !tokens[2]
                .bytes()
                .all(|b| b.is_ascii_digit() || b".+-eE".contains(&b))
        {
            return Err(Failure::from(
                "threshold must be a finite normal decimal literal (e.g. 2.0); integer/JEXL coercion is unsupported",
            ));
        }
        Ok(Self {
            field: tokens[0].into(),
            operator: tokens[1].into(),
            threshold,
            source: source.into(),
        })
    }
    /// Compare the field of a record. A missing field gives `missing_fails`, unless one of
    /// the `filters` the record had before is called like it: that counts as 1.
    pub fn matches(
        &self,
        cols: &[&str],
        filters: &[&str],
        missing_fails: bool,
    ) -> Result<bool, Failure> {
        let value = if self.field == "QUAL" {
            crate::vcf::quality::display(cols[5])?
                .parse::<f64>()
                .map_err(|_| Failure::malformed("invalid QUAL"))?
        } else {
            let mut found = None;
            for item in cols[7].split(';') {
                let (key, value) = item.split_once('=').unwrap_or((item, ""));
                if key == self.field && found.replace(value).is_some() {
                    return Err(Failure::from(
                        "duplicate filtered INFO field is unsupported",
                    ));
                }
            }
            let raw = match found {
                Some(raw) => raw,
                None if filters.contains(&self.field.as_str()) => "1",
                None => return Ok(missing_fails),
            };
            if raw.contains(',') {
                return Err(Failure::from(
                    "array-valued filter annotation is unsupported",
                ));
            }
            java_double(raw)
                .ok_or_else(|| Failure::malformed("filter annotation is not numeric"))?
        };
        // JEXL puts NaN below every number.
        let order = value.partial_cmp(&self.threshold).unwrap_or(Ordering::Less);
        Ok(match self.operator.as_str() {
            "<" => order.is_lt(),
            "<=" => order.is_le(),
            ">" => order.is_gt(),
            ">=" => order.is_ge(),
            _ => unreachable!(),
        })
    }
}

/// `Double.parseDouble`, but for hexadecimal numbers: only NaN and Infinity are words, and
/// a number can end in `d` or `f`.
fn java_double(raw: &str) -> Option<f64> {
    let unsigned = raw.strip_prefix(['+', '-']).unwrap_or(raw);
    if unsigned == "NaN" || unsigned == "Infinity" {
        return raw.parse().ok();
    }
    let number = raw.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(raw);
    if number
        .bytes()
        .any(|b| b.is_ascii_alphabetic() && !matches!(b, b'e' | b'E'))
    {
        return None;
    }
    number.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_read_and_compared_as_in_java() {
        let test = |operator: &str, value: &str| {
            let info = format!("MQ=1.0;QD={value}");
            let cols = ["1", "10", ".", "A", "C", "30", ".", info.as_str()];
            Expression::parse(&format!("QD {operator} 2.0"))
                .unwrap()
                .matches(&cols, &[], false)
                .ok()
        };
        // Which of < <= > >= hold, as GATK 4.7.0.0 answers.
        for (values, expected) in [
            (
                &[
                    "NaN",
                    "-NaN",
                    "-Infinity",
                    "1e-320",
                    "1d",
                    "1.5f",
                    "-0.0",
                    ".5",
                ][..],
                "1100",
            ),
            (&["Infinity", "+Infinity", "1e999", "5."], "0011"),
            (&["2", "2.0", "+2.0"], "0101"),
        ] {
            for value in values {
                let found = ["<", "<=", ">", ">="].map(|o| test(o, value).unwrap() as u8);
                assert_eq!(found.map(|x| x.to_string()).concat(), expected, "{value}");
            }
        }
        for value in ["nan", "inf", "Inf", ".", "", "x"] {
            assert_eq!(test("<", value), None, "{value}");
        }
    }
}
