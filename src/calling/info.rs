//! INFO values as GATK reads them where it merges records, and FORMAT values
//! that it carries over.
use super::gvcf::{median, parse_float, parse_int};
use super::number::format_vcf_double;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Type {
    Integer,
    Float,
    /// Text and flags, which a merge leaves out.
    Other,
}

/// The types that the headers of the inputs give the INFO fields.
#[derive(Clone, Default)]
pub struct InfoTypes(Vec<(Vec<u8>, Type)>);

impl InfoTypes {
    /// Read the header lines of all inputs. A field that is Integer in one and
    /// Float in another is Float.
    pub fn read<'a>(headers: impl Iterator<Item = &'a String>) -> Self {
        let mut types: Vec<(Vec<u8>, Type)> = Vec::new();
        for line in headers {
            let Some((id, rest)) = line
                .strip_prefix("##INFO=<ID=")
                .and_then(|l| l.split_once(','))
            else {
                continue;
            };
            let named = |name: &str| {
                rest.split(',')
                    .any(|x| x.strip_prefix("Type=") == Some(name))
            };
            let t = if named("Integer") {
                Type::Integer
            } else if named("Float") {
                Type::Float
            } else {
                Type::Other
            };
            match types.iter_mut().find(|(k, _)| k == id.as_bytes()) {
                Some((_, old)) if *old == Type::Integer && t == Type::Float => *old = t,
                Some(_) => {}
                None => types.push((id.as_bytes().to_vec(), t)),
            }
        }
        Self(types)
    }

    fn get(&self, key: &[u8]) -> Option<Type> {
        self.0.iter().find(|(k, _)| k == key).map(|(_, t)| *t)
    }
}

/// The numbers of one INFO field at a site, of which the merged record gets
/// the median (GATK `addReferenceConfidenceAttributes`).
#[derive(Default)]
pub struct Numbers {
    values: Vec<f64>,
    integers: bool,
}

impl Numbers {
    /// Add a record's value. Reading stops at the first entry that is not a
    /// number of the field's type.
    pub fn add(&mut self, types: &InfoTypes, key: &[u8], value: &[u8]) {
        let declared = types.get(key);
        for (i, x) in value.split(|&b| b == b',').enumerate() {
            // GATK takes a list apart from its printed form, `[1, 2]`, where
            // the space makes every entry but the first unreadable as an integer.
            let number = match declared {
                Some(Type::Other) => None,
                Some(Type::Float) => java_double(x),
                Some(Type::Integer) => java_int(x).filter(|_| i == 0),
                None if x.contains(&b'.') => java_double(x),
                None => java_int(x).filter(|_| i == 0),
            };
            let Some(number) = number else { return };
            self.integers = match declared {
                Some(t) => t == Type::Integer,
                None => !x.contains(&b'.'),
            };
            self.values.push(number);
        }
    }

    /// The median as written, if there is any number.
    pub fn text(mut self) -> Option<Vec<u8>> {
        let m = median(&mut self.values)?;
        Some(if self.integers {
            (m as i64).to_string().into_bytes()
        } else {
            format_vcf_double(m).into_bytes()
        })
    }
}

/// Which alleles the values of a FORMAT field are for.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PerAllele {
    /// `Number=A`: one per ALT.
    Alt,
    /// `Number=R`: one per allele.
    All,
    No,
}

/// The FORMAT fields of a header.
#[derive(Clone, Default)]
pub struct FormatFields(Vec<(Vec<u8>, PerAllele)>);

impl FormatFields {
    pub fn read<'a>(header: impl Iterator<Item = &'a String>) -> Self {
        let field = |line: &String| {
            let (id, rest) = line.strip_prefix("##FORMAT=<ID=")?.split_once(',')?;
            let named = |n: &str| {
                rest.split(',')
                    .any(|x| x.strip_prefix("Number=") == Some(n))
            };
            let per = match (named("A"), named("R")) {
                (true, _) => PerAllele::Alt,
                (_, true) => PerAllele::All,
                _ => PerAllele::No,
            };
            Some((id.as_bytes().to_vec(), per))
        };
        Self(header.filter_map(field).collect())
    }

    /// The part of a value that is for the alleles `kept`, REF first. `.`
    /// stands for an allele that it says nothing of.
    pub fn subset(&self, key: &[u8], value: &[u8], kept: &[usize]) -> Vec<u8> {
        let per = self.0.iter().find(|(k, _)| k == key).map(|(_, p)| *p);
        let (kept, first) = match per.unwrap_or(PerAllele::No) {
            PerAllele::Alt => (&kept[1..], 1),
            PerAllele::All => (kept, 0),
            PerAllele::No => return value.to_vec(),
        };
        let values: Vec<&[u8]> = value.split(|&b| b == b',').collect();
        let of = |&a: &usize| values.get(a - first).copied().unwrap_or(b".");
        let some: Vec<&[u8]> = kept.iter().map(of).collect();
        some.join(&b',')
    }
}

/// A number that Java's `Integer.parseInt` reads.
fn java_int(x: &[u8]) -> Option<f64> {
    let n = i32::try_from(parse_int(x)?).ok()?;
    Some(f64::from(n))
}

/// A number that Java's `Double.parseDouble` reads: unlike Rust, only `NaN`
/// and `Infinity` as words, spelled that way.
fn java_double(x: &[u8]) -> Option<f64> {
    let number = x.strip_prefix(b"-").or(x.strip_prefix(b"+")).unwrap_or(x);
    let word = number.first().is_some_and(u8::is_ascii_alphabetic);
    if word && number != b"NaN" && number != b"Infinity" {
        return None;
    }
    // Rust reads no sign before `NaN`.
    parse_float(if number == b"NaN" { number } else { x })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn merged(key: &str, values: &[&str]) -> Option<String> {
        let header = [
            "##INFO=<ID=I,Number=1,Type=Integer,Description=\"\">",
            "##INFO=<ID=F,Number=1,Type=Float,Description=\"\">",
            "##INFO=<ID=S,Number=1,Type=String,Description=\"\">",
            "##INFO=<ID=B,Number=0,Type=Flag,Description=\"\">",
        ]
        .map(String::from);
        let types = InfoTypes::read(header.iter());
        let mut n = Numbers::default();
        for v in values {
            n.add(&types, key.as_bytes(), v.as_bytes());
        }
        n.text().map(|t| String::from_utf8(t).unwrap())
    }

    #[test]
    fn values_follow_the_type_in_the_header() {
        assert_eq!(merged("I", &["5"]).as_deref(), Some("5"));
        assert_eq!(merged("I", &["5", "7", "1", "9"]).as_deref(), Some("7"));
        assert_eq!(merged("I", &["5.5"]), None);
        assert_eq!(merged("F", &["5"]).as_deref(), Some("5.00"));
        assert_eq!(merged("F", &["NaN"]).as_deref(), Some("NaN"));
        assert_eq!(merged("F", &["nan"]), None);
        assert_eq!(merged("S", &["5"]), None);
        assert_eq!(merged("B", &["true"]), None);
        assert_eq!(merged("undeclared", &["3"]).as_deref(), Some("3"));
        assert_eq!(merged("undeclared", &["2.5"]).as_deref(), Some("2.50"));
        assert_eq!(merged("undeclared", &["x"]), None);
    }

    #[test]
    fn format_values_follow_their_alleles() {
        let header = ["##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"\">".to_owned()];
        let f = FormatFields::read(header.iter());
        let subset = |k: &[u8], v: &[u8]| f.subset(k, v, &[0, 2]);
        assert_eq!(subset(b"AF", b"0.1,0.2,0.3"), b"0.2");
        assert_eq!(subset(b"AF", b"0.1"), b".");
        assert_eq!(subset(b"XX", b"1,2"), b"1,2");
    }

    #[test]
    fn lists_merge_into_one_number() {
        assert_eq!(merged("F", &["1,3,2"]).as_deref(), Some("2.00"));
        assert_eq!(merged("I", &["1,3,2"]).as_deref(), Some("1"));
        assert_eq!(merged("F", &["1,x,2"]).as_deref(), Some("1.00"));
    }
}
