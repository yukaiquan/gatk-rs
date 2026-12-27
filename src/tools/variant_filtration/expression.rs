//! One `--filter-expression`: a field compared with a number, not general JEXL.
use crate::Failure;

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
                "supported expression: QUAL/QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum/DP <, <=, > or >= finite decimal; separate tokens with spaces",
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
    /// Compare the field of a record. A missing field gives `missing_fails`.
    pub fn matches(&self, cols: &[&str], missing_fails: bool) -> Result<bool, Failure> {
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
            let Some(raw) = found else {
                return Ok(missing_fails);
            };
            if raw.contains(',') {
                return Err(Failure::from(
                    "array-valued filter annotation is unsupported",
                ));
            }
            raw.parse::<f64>()
                .map_err(|_| Failure::malformed("filter annotation is not numeric"))?
        };
        if !value.is_finite() || value.is_subnormal() {
            return Err(Failure::from(
                "nonfinite/subnormal filter values are unsupported",
            ));
        }
        Ok(match self.operator.as_str() {
            "<" => value < self.threshold,
            "<=" => value <= self.threshold,
            ">" => value > self.threshold,
            ">=" => value >= self.threshold,
            _ => unreachable!(),
        })
    }
}
