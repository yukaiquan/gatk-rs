//! Filter expressions: fields compared with numbers, joined by `&&`, `||`, `!` and
//! parentheses. This is the part of JEXL that filters are written in, and it follows what
//! JEXL 2.1.1 does with it in GATK.
use crate::Failure;
use std::cmp::Ordering;

/// The longest expression and the deepest nesting.
const MAX_LENGTH: usize = 4096;
const MAX_DEPTH: usize = 64;

/// Words that JEXL does not take as the name of a field.
const RESERVED: &[&str] = &[
    "if", "else", "for", "foreach", "while", "new", "var", "empty", "size", "null", "true",
    "false", "return", "in", "and", "or", "eq", "ne", "gt", "ge", "lt", "le", "mod", "div", "not",
];

pub(super) struct Expression {
    /// The expression as given, for the header.
    pub source: String,
    root: Node,
}

enum Node {
    Compare(Comparison),
    Not(Box<Node>),
    And(Box<[Node; 2]>),
    Or(Box<[Node; 2]>),
}

struct Comparison {
    /// The number of the field among the [`Fields`].
    field: usize,
    operator: Operator,
    number: Number,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Operator {
    Less,
    LessOrEqual,
    Greater,
    GreaterOrEqual,
    Equal,
    NotEqual,
}

impl Operator {
    /// The operator for the two sides the other way round.
    fn turned(self) -> Self {
        match self {
            Self::Less => Self::Greater,
            Self::LessOrEqual => Self::GreaterOrEqual,
            Self::Greater => Self::Less,
            Self::GreaterOrEqual => Self::LessOrEqual,
            same => same,
        }
    }

    fn holds(self, order: Ordering) -> bool {
        match self {
            Self::Less => order.is_lt(),
            Self::LessOrEqual => order.is_le(),
            Self::Greater => order.is_gt(),
            Self::GreaterOrEqual => order.is_ge(),
            Self::Equal => order.is_eq(),
            Self::NotEqual => order.is_ne(),
        }
    }
}

/// A number in an expression. Whether it has a decimal point decides how it is compared.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Number {
    Integer(i64),
    Decimal(f64),
}

/// What a record or a sample has for a field.
#[derive(Clone, Copy)]
pub(super) enum Value<'a> {
    Missing,
    /// Several values, which JEXL cannot compare. That counts as missing.
    List,
    Flag,
    Text(&'a str),
    Integer(i32),
    Real(f64),
}

/// The names of the fields in all expressions, each once.
#[derive(Default)]
pub(super) struct Fields(Vec<String>);

impl Fields {
    fn number(&mut self, name: &str) -> usize {
        let known = self.0.iter().position(|n| n == name);
        known.unwrap_or_else(|| {
            self.0.push(name.to_owned());
            self.0.len() - 1
        })
    }

    pub fn names(&self) -> &[String] {
        &self.0
    }
}

impl Expression {
    pub fn parse(source: &str, fields: &mut Fields) -> Result<Self, Failure> {
        if source.len() > MAX_LENGTH || source.bytes().any(|b| b.is_ascii_control()) {
            return Err(Failure::from(
                "expression must be one bounded line without control characters",
            ));
        }
        let error = |what: String| {
            Failure::from(format!(
                "filter expression '{source}': {what}. Supported are fields compared with numbers, as in QD < 2.0, joined by &&, ||, ! and parentheses"
            ))
        };
        let tokens = tokens(source).map_err(error)?;
        let mut parser = Parser {
            tokens: &tokens,
            fields,
        };
        let root = parser.any(0).map_err(error)?;
        match parser.tokens {
            [] => Ok(Self {
                source: source.into(),
                root,
            }),
            [rest, ..] => Err(error(format!("unexpected {rest}"))),
        }
    }

    /// Whether the expression holds, with the values that `value` gives for the fields.
    /// `None` if it needs a missing one: GATK then gives up the whole expression. As in
    /// JEXL, the right side of `&&` and `||` is not looked at if the left one decides.
    pub fn matches<'a>(
        &self,
        value: &mut impl FnMut(usize) -> Result<Value<'a>, Failure>,
    ) -> Result<Option<bool>, Failure> {
        self.root.matches(value)
    }
}

impl Node {
    fn matches<'a>(
        &self,
        value: &mut impl FnMut(usize) -> Result<Value<'a>, Failure>,
    ) -> Result<Option<bool>, Failure> {
        match self {
            Self::Compare(comparison) => comparison.matches(value(comparison.field)?),
            Self::Not(node) => Ok(node.matches(value)?.map(|holds| !holds)),
            Self::And(sides) => match sides[0].matches(value)? {
                Some(true) => sides[1].matches(value),
                decided => Ok(decided),
            },
            Self::Or(sides) => match sides[0].matches(value)? {
                Some(false) => sides[1].matches(value),
                decided => Ok(decided),
            },
        }
    }
}

impl Comparison {
    /// `JexlArithmetic.compare`: an integer in the expression makes it a comparison of
    /// integers, unless the value is a real number. NaN is below every number.
    fn matches(&self, value: Value) -> Result<Option<bool>, Failure> {
        let decimal = |value: f64, number: f64| match value.partial_cmp(&number) {
            Some(order) => order,
            None if value.is_nan() => Ordering::Less,
            None => Ordering::Greater,
        };
        let order = match (value, self.number) {
            (Value::Missing | Value::List, _) => return Ok(None),
            (Value::Flag, number) => {
                let number = match number {
                    Number::Integer(n) => n as f64,
                    Number::Decimal(d) => d,
                };
                match self.operator {
                    // Any number but zero is as true as the flag.
                    Operator::Equal => return Ok(Some(number != 0.0)),
                    Operator::NotEqual => return Ok(Some(number == 0.0)),
                    _ => decimal(1.0, number),
                }
            }
            (Value::Real(value), Number::Integer(n)) => decimal(value, n as f64),
            (Value::Real(value), Number::Decimal(d)) => decimal(value, d),
            (Value::Integer(value), Number::Integer(n)) => i64::from(value).cmp(&n),
            (Value::Integer(value), Number::Decimal(d)) => decimal(value.into(), d),
            (Value::Text(text), Number::Integer(n)) => match text.parse::<i64>() {
                Ok(value) => value.cmp(&n),
                Err(_) => {
                    return Err(Failure::malformed(format!(
                        "a filter compares the value {text} with the integer {n}, which only works for integers; write it with a decimal point, {n}.0. GATK stops here too"
                    )));
                }
            },
            (Value::Text(text), Number::Decimal(d)) => match java_double(text) {
                Some(value) => decimal(value, d),
                None => {
                    return Err(Failure::malformed(format!(
                        "a filter compares the value {text} with a number; GATK stops here too"
                    )));
                }
            },
        };
        Ok(Some(self.operator.holds(order)))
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
    if (number.bytes()).any(|b| b.is_ascii_alphabetic() && !matches!(b, b'e' | b'E')) {
        return None;
    }
    number.parse().ok()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Token<'a> {
    Name(&'a str),
    Number(Number),
    Compare(Operator),
    And,
    Or,
    Not,
    Minus,
    Open,
    Close,
}

impl std::fmt::Display for Token<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(match self {
            Self::Name(name) => name,
            Self::Number(_) => "number",
            Self::Compare(_) => "comparison",
            Self::And => "&&",
            Self::Or => "||",
            Self::Not => "!",
            Self::Minus => "-",
            Self::Open => "(",
            Self::Close => ")",
        })
    }
}

fn tokens(source: &str) -> Result<Vec<Token<'_>>, String> {
    let mut tokens = Vec::new();
    let mut rest = source.trim_start_matches(' ');
    while let Some(first) = rest.chars().next() {
        let symbols = [
            ("&&", Token::And),
            ("||", Token::Or),
            ("<=", Token::Compare(Operator::LessOrEqual)),
            (">=", Token::Compare(Operator::GreaterOrEqual)),
            ("==", Token::Compare(Operator::Equal)),
            ("!=", Token::Compare(Operator::NotEqual)),
            ("<", Token::Compare(Operator::Less)),
            (">", Token::Compare(Operator::Greater)),
            ("!", Token::Not),
            ("-", Token::Minus),
            ("(", Token::Open),
            (")", Token::Close),
        ];
        let word = |c: char| c.is_ascii_alphanumeric() || c == '_';
        let (length, token) = if first.is_ascii_digit() {
            // The sign of an exponent belongs to the number.
            let mut before = ' ';
            let end = rest.find(|c: char| {
                let inside = word(c) || c == '.' || (matches!(c, '+' | '-') && before == 'e');
                before = c.to_ascii_lowercase();
                !inside
            });
            let text = &rest[..end.unwrap_or(rest.len())];
            (text.len(), Token::Number(number(text)?))
        } else if word(first) {
            let end = rest.find(|c| !word(c)).unwrap_or(rest.len());
            let token = match &rest[..end] {
                "and" => Token::And,
                "or" => Token::Or,
                "not" => Token::Not,
                "lt" => Token::Compare(Operator::Less),
                "le" => Token::Compare(Operator::LessOrEqual),
                "gt" => Token::Compare(Operator::Greater),
                "ge" => Token::Compare(Operator::GreaterOrEqual),
                "eq" => Token::Compare(Operator::Equal),
                "ne" => Token::Compare(Operator::NotEqual),
                name if RESERVED.contains(&name) => return Err(format!("unexpected {name}")),
                name => Token::Name(name),
            };
            (end, token)
        } else if let Some((text, token)) = symbols.iter().find(|(s, _)| rest.starts_with(s)) {
            (text.len(), *token)
        } else {
            return Err(format!("unexpected {first}"));
        };
        tokens.push(token);
        rest = rest[length..].trim_start_matches(' ');
    }
    Ok(tokens)
}

/// A number as JEXL reads it. One with a decimal point is a `Float` there, so it has the
/// value of that float's shortest decimal form.
fn number(text: &str) -> Result<Number, String> {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if digits(text) {
        if text.len() > 1 && text.starts_with('0') {
            return Err(format!("{text} starts with 0, which JEXL reads as octal"));
        }
        let number = text.parse().map(Number::Integer);
        return number.map_err(|_| format!("{text} is too large"));
    }
    let (mantissa, exponent) = match text.split_once(['e', 'E']) {
        Some((mantissa, exponent)) => (
            mantissa,
            exponent.strip_prefix(['+', '-']).unwrap_or(exponent),
        ),
        None => (text, "0"),
    };
    let (whole, decimals) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    if !digits(whole) || !digits(decimals) || !digits(exponent) {
        return Err(format!("{text} is not a number like 2 or 2.0"));
    }
    let float: f32 = text
        .parse()
        .map_err(|_| format!("{text} is not a number"))?;
    let shortest = float.to_string().parse();
    Ok(Number::Decimal(shortest.expect("a float is a number")))
}

struct Parser<'a, 'b> {
    /// What is left.
    tokens: &'b [Token<'a>],
    fields: &'b mut Fields,
}

impl<'a> Parser<'a, '_> {
    fn next(&mut self) -> Result<Token<'a>, String> {
        let (first, rest) = self.tokens.split_first().ok_or("it ends too early")?;
        self.tokens = rest;
        Ok(*first)
    }

    fn takes(&mut self, token: Token) -> bool {
        let found = self.tokens.first() == Some(&token);
        if found {
            self.tokens = &self.tokens[1..];
        }
        found
    }

    /// Parts joined by `||`, which binds less than `&&`.
    fn any(&mut self, depth: usize) -> Result<Node, String> {
        let mut node = self.all(depth)?;
        while self.takes(Token::Or) {
            node = Node::Or(Box::new([node, self.all(depth)?]));
        }
        Ok(node)
    }

    fn all(&mut self, depth: usize) -> Result<Node, String> {
        let mut node = self.one(depth)?;
        while self.takes(Token::And) {
            node = Node::And(Box::new([node, self.one(depth)?]));
        }
        Ok(node)
    }

    /// A comparison, or something in parentheses.
    fn one(&mut self, depth: usize) -> Result<Node, String> {
        if depth > MAX_DEPTH {
            return Err("it is nested too deeply".into());
        }
        if self.takes(Token::Not) {
            if !matches!(self.tokens, [Token::Open | Token::Not, ..]) {
                return Err("! needs parentheses, as in !(QD < 2.0)".into());
            }
            return Ok(Node::Not(Box::new(self.one(depth + 1)?)));
        }
        if self.takes(Token::Open) {
            let node = self.any(depth + 1)?;
            return match self.takes(Token::Close) {
                true => Ok(node),
                false => Err("a ) is missing".into()),
            };
        }
        let left = self.side()?;
        let operator = match self.tokens {
            [Token::Compare(operator), ..] => *operator,
            _ => return Err("a field or number stands alone, without a comparison".into()),
        };
        self.next()?;
        let (name, operator, number) = match (left, self.side()?) {
            (Side::Field(name), Side::Number(number)) => (name, operator, number),
            (Side::Number(number), Side::Field(name)) => (name, operator.turned(), number),
            _ => return Err("a comparison needs one field and one number".into()),
        };
        Ok(Node::Compare(Comparison {
            field: self.fields.number(name),
            operator,
            number,
        }))
    }

    fn side(&mut self) -> Result<Side<'a>, String> {
        let negative = self.takes(Token::Minus);
        match self.next()? {
            Token::Name(name) if !negative => Ok(Side::Field(name)),
            Token::Number(number) if !negative => Ok(Side::Number(number)),
            Token::Number(Number::Integer(n)) => Ok(Side::Number(Number::Integer(-n))),
            Token::Number(Number::Decimal(d)) => Ok(Side::Number(Number::Decimal(-d))),
            other => Err(format!("unexpected {other}")),
        }
    }
}

enum Side<'a> {
    Field(&'a str),
    Number(Number),
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The answer for one record with these values, all as text.
    fn answer(source: &str, values: &[(&str, &'static str)]) -> Result<Option<bool>, ()> {
        let mut fields = Fields::default();
        let expression = Expression::parse(source, &mut fields).map_err(|_| ())?;
        let mut value = |field: usize| {
            let found = values
                .iter()
                .find(|(name, _)| *name == fields.names()[field]);
            Ok(match found {
                Some((_, "flag")) => Value::Flag,
                Some((_, text)) if text.contains(',') => Value::List,
                Some((_, text)) => Value::Text(text),
                None => Value::Missing,
            })
        };
        expression.matches(&mut value).map_err(|_| ())
    }

    #[test]
    fn numbers_are_read_and_compared_as_in_java() {
        // Which of < <= > >= hold, as GATK 4.7.0.0 answers.
        let low = [
            "NaN",
            "-NaN",
            "-Infinity",
            "1e-320",
            "1d",
            "1.5f",
            "-0.0",
            ".5",
        ];
        for (values, expected) in [
            (&low[..], "1100"),
            (&["Infinity", "+Infinity", "1e999", "5."], "0011"),
            (&["2", "2.0", "+2.0"], "0101"),
        ] {
            for value in values {
                let test = |o| answer(&format!("QD {o} 2.0"), &[("QD", value)]);
                let found = ["<", "<=", ">", ">="].map(|o| test(o).unwrap().unwrap() as u8);
                assert_eq!(found.map(|x| x.to_string()).concat(), expected, "{value}");
            }
        }
        for value in ["nan", "inf", "Inf", ".", "x"] {
            assert_eq!(answer("QD < 2.0", &[("QD", value)]), Err(()), "{value}");
        }
    }

    #[test]
    fn expressions_give_what_jexl_gives() {
        let values = [
            ("QD", "6.5"),
            ("DP", "12"),
            ("DB", "flag"),
            ("AF", "0.1,0.2"),
        ];
        // As JEXL 2.1.1 answers for the same values.
        for (source, expected) in [
            ("QD<7.0&&DP>10", Some(true)),
            ("QD < 2.0 || DP > 10", Some(true)),
            ("QD < 7.0 || DP > 50 && MISS < 1", Some(true)),
            ("(QD < 7.0 || DP > 50) && DP < 1", Some(false)),
            ("! (QD < 7.0) || DP > 5", Some(true)),
            ("not (QD lt 7.0 and DP ge 12)", Some(false)),
            ("!!(QD < 7.0)", Some(true)),
            ("7.0 > QD && 13 >= DP", Some(true)),
            ("QD < 7.0e-1 or QD ne 6.5", Some(false)),
            ("QD < 6.5000000001", Some(false)),
            ("QD > 1.0e40", Some(false)),
            (
                "DP == 12 && DP == 12.0 && DP != -12 && DP > - 5",
                Some(true),
            ),
            ("DP < 3000000000", Some(true)),
            ("DB == 2.0 && DB < 2 && DB != 0", Some(true)),
            // A missing value ends it all, if it is looked at.
            ("MISS < 1.0 || QD < 7.0", None),
            ("QD < 7.0 || MISS < 1.0", Some(true)),
            ("QD > 7.0 && MISS < 1.0", Some(false)),
            ("QD < 7.0 && MISS < 1.0", None),
            ("!(MISS < 1.0)", None),
            ("!(AF == 1)", None),
        ] {
            assert_eq!(answer(source, &values), Ok(expected), "{source}");
        }
        // JEXL stops at the value.
        assert_eq!(answer("QD < 7", &values), Err(()));
        assert_eq!(answer("DP < 1 && QD < 7", &values), Ok(Some(false)));
    }

    #[test]
    fn other_expressions_are_refused() {
        let deep = "(".repeat(100) + "QD < 2.0" + &")".repeat(100);
        for source in [
            "",
            "QD",
            "QD <",
            "< 2.0",
            "QD < 2.",
            "QD < .5",
            "QD < 2e1",
            "QD < 2.0f",
            "QD < 010",
            "QD < +2.0",
            "QD < FS",
            "1.0 < 2.0",
            "QD < 2.0 < 3.0",
            "QD < 2.0 &&",
            "(QD < 2.0",
            "QD < 2.0)",
            "!QD < 2.0",
            "QD < 2.0 & DP > 1",
            "QD < 2.0 | DP > 1",
            "QD = 2.0",
            "QD < 2.0 AND DP > 1",
            "QD / 2 < 2.0",
            "vc.isSNP()",
            "TYPE == 'SNP'",
            "size < 2",
            "QD < 2.0\n",
            "QD < 99999999999999999999",
            "QD < -QD",
            "質 < 2.0",
            &deep,
        ] {
            assert_eq!(answer(source, &[("QD", "1")]), Err(()), "{source}");
        }
    }
}
