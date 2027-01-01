//! Records and header lines as HTSJDK writes them after reading them.
//!
//! GATK's tools do not copy the text of a record. INFO comes out sorted by key,
//! FILTER sorted by name, QUAL with two decimals and the alleles in capitals.
//! Files written by GATK are like that already; those of other programs are not.
use super::attributes;
use crate::Failure;
use gatk_rust::calling::number::java_fixed;
use std::{
    borrow::Cow,
    collections::{BTreeMap, HashMap, HashSet},
};

/// The fields that HTSJDK knows: a line that declares one with another Number
/// or Type is replaced.
const STANDARD: &[&str] = &[
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">",
    "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">",
    "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">",
    "##FORMAT=<ID=PQ,Number=1,Type=Float,Description=\"Read-backed phasing quality\">",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">",
    "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP Membership\">",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
    "##INFO=<ID=SB,Number=1,Type=Float,Description=\"Strand Bias\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
    "##INFO=<ID=MQ0,Number=1,Type=Integer,Description=\"Total Mapping Quality Zero Reads\">",
    "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
    "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic event\">",
];

/// What the header declares.
#[derive(Default)]
pub(crate) struct Canonical {
    info: HashMap<String, Info>,
    format: HashSet<String>,
    filters: HashSet<String>,
}

#[derive(Clone, Copy)]
struct Info {
    flag: bool,
    /// Declared with `Number=0`, so written without a value.
    valueless: bool,
}

impl Canonical {
    /// Note a `##` line and return it as it is written.
    pub fn metadata<'a>(&mut self, line: &'a str) -> Cow<'a, str> {
        let Some((kind, body)) = ["##INFO=<", "##FORMAT=<", "##FILTER=<"]
            .iter()
            .find_map(|kind| Some((*kind, line.strip_prefix(kind)?.strip_suffix('>')?)))
        else {
            return Cow::Borrowed(line);
        };
        let parts = attributes::split(body).unwrap_or_default();
        let value = |key: &str| {
            let find = |part: &&'a str| part.split_once('=').filter(|(k, _)| *k == key);
            parts.iter().find_map(find).map(|(_, v)| v)
        };
        let Some(id) = value("ID") else {
            return Cow::Borrowed(line);
        };
        if kind == "##FILTER=<" {
            self.filters.insert(id.to_owned());
            return Cow::Borrowed(line);
        }
        let start = format!("{kind}ID={id},");
        let standard = STANDARD.iter().find(|l| l.starts_with(&start));
        let same = |l: &&&str| {
            let number = value("Number").unwrap_or("");
            let ty = value("Type").unwrap_or("");
            l[start.len()..].starts_with(&format!("Number={number},Type={ty},"))
        };
        let replaced = standard.filter(|l| !same(l)).copied();
        if kind == "##INFO=<" {
            let info = match standard {
                Some(l) => Info {
                    flag: l.contains("Type=Flag"),
                    valueless: l.contains("Number=0"),
                },
                None => Info {
                    flag: value("Type") == Some("Flag"),
                    valueless: value("Number") == Some("0"),
                },
            };
            self.info.entry(id.to_owned()).or_insert(info);
        } else {
            self.format.insert(id.to_owned());
        }
        Cow::Borrowed(replaced.unwrap_or(line))
    }

    /// The columns of a record as they are written. Genotypes stay as they are.
    pub fn record<'a>(&self, cols: &[&'a str]) -> Result<Vec<Cow<'a, str>>, Failure> {
        let mut out: Vec<Cow<'a, str>> = cols.iter().map(|c| Cow::Borrowed(*c)).collect();
        if cols[3].bytes().any(|b| b.is_ascii_lowercase()) {
            out[3] = cols[3].to_ascii_uppercase().into();
        }
        if cols[4].bytes().any(|b| b.is_ascii_lowercase()) {
            let upper = |a: &str| match a.contains(['<', '[', ']', '.']) {
                true => a.to_owned(),
                false => a.to_ascii_uppercase(),
            };
            out[4] = cols[4]
                .split(',')
                .map(upper)
                .collect::<Vec<_>>()
                .join(",")
                .into();
        }
        out[5] = quality(cols[5])?;
        out[6] = self.filter(cols[6])?;
        out[7] = self.annotations(cols[7])?;
        Ok(out)
    }

    /// Whether the header declares an INFO field as a flag, if it declares it.
    pub fn is_flag(&self, name: &str) -> Option<bool> {
        self.info.get(name).map(|info| info.flag)
    }

    /// Whether the header has this FORMAT field.
    pub fn declares_format(&self, name: &str) -> bool {
        self.format.contains(name)
    }

    fn filter<'a>(&self, text: &'a str) -> Result<Cow<'a, str>, Failure> {
        if matches!(text, "." | "PASS") {
            return Ok(text.into());
        }
        let mut names: Vec<&str> = text.split(';').collect();
        if let Some(name) = names.iter().find(|n| !self.filters.contains(**n)) {
            return Err(undeclared("FILTER", name));
        }
        if names.is_sorted_by(|a, b| a < b) {
            return Ok(text.into());
        }
        names.sort_unstable();
        names.dedup();
        Ok(names.join(";").into())
    }

    fn annotations<'a>(&self, text: &'a str) -> Result<Cow<'a, str>, Failure> {
        if text == "." {
            return Ok(text.into());
        }
        // Most records are as they should be, which takes no list to see.
        let (mut same, mut last) = (true, "");
        for item in text.split(';') {
            let (key, value, shown) = self.annotation(item)?;
            same &= last < key && value == shown;
            last = key;
        }
        if same {
            return Ok(text.into());
        }
        let mut fields: BTreeMap<&str, &str> = BTreeMap::new();
        for item in text.split(';') {
            if let (key, _, Some(shown)) = self.annotation(item)? {
                fields.insert(key, shown);
            }
        }
        if fields.is_empty() {
            return Ok(".".into());
        }
        let item = |(key, value): (&&str, &&str)| match value.is_empty() {
            true => (*key).to_owned(),
            false => format!("{key}={value}"),
        };
        Ok(fields.iter().map(item).collect::<Vec<_>>().join(";").into())
    }
}

/// The INFO items of a record, by key. A flag has no value.
pub(crate) struct Annotations<'a>(Vec<(&'a str, Option<Cow<'a, str>>)>);

impl<'a> Annotations<'a> {
    /// Split the INFO column that [`Canonical::record`] returned.
    pub fn new(text: &'a str) -> Self {
        if text == "." {
            return Self(Vec::new());
        }
        let item = |item: &'a str| match item.split_once('=') {
            Some((key, value)) => (key, Some(value.into())),
            None => (item, None),
        };
        Self(text.split(';').map(item).collect())
    }

    fn place(&self, key: &str) -> Result<usize, usize> {
        self.0.binary_search_by(|(k, _)| (*k).cmp(key))
    }

    pub fn get(&self, key: &str) -> Option<&str> {
        self.0[self.place(key).ok()?].1.as_deref()
    }

    pub fn set(&mut self, key: &'a str, value: String) {
        let item = (key, Some(value.into()));
        match self.place(key) {
            Ok(at) => self.0[at] = item,
            Err(at) => self.0.insert(at, item),
        }
    }

    pub fn remove(&mut self, key: &str) {
        if let Ok(at) = self.place(key) {
            self.0.remove(at);
        }
    }

    pub fn write(&self, out: &mut Vec<u8>) {
        if self.0.is_empty() {
            out.push(b'.');
        }
        for (i, (key, value)) in self.0.iter().enumerate() {
            if i > 0 {
                out.push(b';');
            }
            out.extend_from_slice(key.as_bytes());
            if let Some(value) = value {
                out.push(b'=');
                out.extend_from_slice(value.as_bytes());
            }
        }
    }
}

type Annotation<'a> = (&'a str, Option<&'a str>, Option<&'a str>);

impl Canonical {
    /// The key of an INFO item, its value, and the value it is written with:
    /// "" for a flag, `None` if the whole item is left out.
    fn annotation<'a>(&self, item: &'a str) -> Result<Annotation<'a>, Failure> {
        let (key, value) = match item.split_once('=') {
            Some((key, value)) => (key, Some(value)),
            None => (item, None),
        };
        let info = *(self.info.get(key)).ok_or_else(|| undeclared("INFO", key))?;
        let shown = match value {
            Some("0") if info.flag => return Ok((key, value, None)),
            Some("") => ".",
            Some(value) => value,
            None if info.flag => "",
            None => ".",
        };
        let shown = if info.valueless { "" } else { shown };
        // "" for an item without "=", which is how a flag should come.
        let value = value.map_or(Some(""), |v| Some(v).filter(|v| !v.is_empty()));
        Ok((key, value, Some(shown)))
    }
}

pub(super) fn undeclared(column: &str, name: &str) -> Failure {
    Failure::from(format!(
        "{column} {name} is not declared in the header; GATK stops here too"
    ))
}

/// QUAL with two decimals, or none if both are zero.
fn quality(text: &str) -> Result<Cow<'_, str>, Failure> {
    let decimals = text.split_once('.').map(|(_, d)| d);
    let plain = |t: &str| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit());
    let leading = text.len() > 1 && text.starts_with('0') && !text.starts_with("0.");
    // Up to 13 digits survive the way through a double and back.
    if text == "."
        || (!leading
            && text.len() <= 13
            && match decimals {
                None => plain(text),
                Some(d) => d.len() == 2 && d != "00" && plain(&text.replace('.', "")),
            })
    {
        return Ok(text.into());
    }
    let value: f64 = (text.parse()).map_err(|_| Failure::malformed("invalid QUAL"))?;
    if value == -1.0 {
        return Ok(".".into());
    }
    let shown = java_fixed(value / -10.0 * -10.0, 2);
    Ok(shown
        .strip_suffix(".00")
        .unwrap_or(&shown)
        .to_owned()
        .into())
}

/// Leave ID and length in the contig lines, which `VcfUtils.updateHeaderContigLines`
/// makes from the sequence dictionary. A header without all lengths has none.
pub(crate) fn plain_contigs(text: &mut String) {
    let plain = |line: &str| {
        let body = line.strip_prefix("##contig=<")?.strip_suffix('>')?;
        let parts = attributes::split(body)?;
        let value = |key: &str| parts.iter().find_map(|p| p.strip_prefix(key));
        let (id, length) = (value("ID=")?, value("length=")?);
        Some(format!("##contig=<ID={id},length={length}>"))
    };
    let line = |line: &str| match line.starts_with("##contig=") {
        true => plain(line),
        false => Some(line.to_owned()),
    };
    if let Some(lines) = text.lines().map(line).collect::<Option<Vec<_>>>() {
        *text = lines.join("\n") + "\n";
    }
}

/// Of the lines that say the same thing, such as two `##source`, keep the first
/// in the order they are written in (`VCFUtils.smartMergeHeaders`).
pub(crate) fn merge_metadata(text: &mut String) {
    let mut seen = HashSet::new();
    let mut kept = String::with_capacity(text.len());
    for (i, line) in text.lines().enumerate() {
        let (key, body) = line.split_once('=').unwrap_or((line, ""));
        let compound = matches!(
            key,
            "##INFO" | "##FORMAT" | "##FILTER" | "##contig" | "##ALT" | "##META" | "##SAMPLE"
        );
        let id = match compound {
            true => body.split(',').next().unwrap_or(""),
            false => "",
        };
        if i == 0 || !line.starts_with("##") || seen.insert((key, id.trim_end_matches('>'))) {
            kept.push_str(line);
            kept.push('\n');
        }
    }
    *text = kept;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn declared() -> Canonical {
        let mut c = Canonical::default();
        for line in [
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">",
            "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"d\">",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"a, b\">",
            "##FILTER=<ID=b,Description=\"b\">",
            "##FILTER=<ID=a,Description=\"a\">",
        ] {
            assert_eq!(c.metadata(line), line);
        }
        c
    }

    #[test]
    fn a_record_is_written_anew() {
        let c = declared();
        let record = |cols: [&str; 8]| c.record(&cols).map(|v| v.join(" "));
        assert_eq!(
            record([
                "1",
                "2",
                ".",
                "a",
                "c,<del>",
                "1e3",
                "b;a",
                "DP=3;AF=0.1,0.2;DB"
            ])
            .unwrap(),
            "1 2 . A C,<del> 1000 a;b AF=0.1,0.2;DB;DP=3"
        );
        assert_eq!(
            record(["1", "2", ".", "A", "C", "30.00", "PASS", "DB=0"]).unwrap(),
            "1 2 . A C 30 PASS ."
        );
        assert_eq!(
            record(["1", "2", ".", "A", "C", "0.125", ".", "AF;DP="]).unwrap(),
            "1 2 . A C 0.13 . AF=.;DP=."
        );
        assert!(record(["1", "2", ".", "A", "C", ".", "c", "."]).is_err());
        assert!(record(["1", "2", ".", "A", "C", ".", ".", "XX=1"]).is_err());
    }

    #[test]
    fn annotations_stay_in_order() {
        let mut info = Annotations::new("AC=1;DB;DP=3");
        assert_eq!((info.get("AC"), info.get("DB")), (Some("1"), None));
        info.set("AN", "2".into());
        info.set("DP", "4".into());
        info.remove("AC");
        info.remove("X");
        let mut out = Vec::new();
        info.write(&mut out);
        assert_eq!(out, b"AN=2;DB;DP=4");
        out.clear();
        Annotations::new(".").write(&mut out);
        assert_eq!(out, b".");
    }

    #[test]
    fn a_canonical_record_is_not_copied() {
        let c = declared();
        let cols = ["1", "2", ".", "A", "C", "30.25", "a;b", "AF=0.5;DB;DP=3"];
        let all_borrowed = |v: Vec<Cow<str>>| v.iter().all(|c| matches!(c, Cow::Borrowed(_)));
        assert!(all_borrowed(c.record(&cols).unwrap()));
    }

    #[test]
    fn known_fields_get_their_own_declaration() {
        let mut c = Canonical::default();
        let old = "##FORMAT=<ID=AD,Number=.,Type=Integer,Description=\"Depths\">";
        assert!(c.metadata(old).contains("Number=R"));
        let other = "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">";
        assert_eq!(c.metadata(other), other);
    }

    #[test]
    fn contigs_keep_name_and_length() {
        let contigs = "##contig=<ID=1,length=9,species=\"a, b\">\n##contig=<ID=2,md5=x,length=8>\n";
        let mut text = contigs.to_owned();
        plain_contigs(&mut text);
        assert_eq!(text, "##contig=<ID=1,length=9>\n##contig=<ID=2,length=8>\n");
        let mut text = format!("{contigs}##contig=<ID=3,md5=x>\n");
        let before = text.clone();
        plain_contigs(&mut text);
        assert_eq!(text, before);
    }

    #[test]
    fn one_line_per_kind() {
        let mut text = "##fileformat=VCFv4.2\n##ALT=<ID=DEL,Description=\"x\">\n##ALT=<ID=DUP,Description=\"x\">\n##source=a\n##source=b\n#CHROM\n".to_owned();
        merge_metadata(&mut text);
        assert_eq!(text.lines().count(), 5);
        assert!(!text.contains("##source=b"));
    }
}
