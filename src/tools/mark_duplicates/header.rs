//! The SAM header as HTSJDK 5.0.0 reads and writes it.
//!
//! HTSJDK does not copy the header text of its input: it parses the lines into
//! records and writes them out again in its own order (`@HD`, `@SQ`, `@RG`,
//! `@PG`, `@CO`), with the version on `@HD` set to 1.6 because MarkDuplicates
//! clones the header. Header text is handled as Latin-1, one character per
//! byte, as HTSJDK's BAM reader does.
use super::java::JavaHashSet;
use crate::Failure;

/// The fields of one header line after its identifying tag, in their order.
pub(super) type Attributes = Vec<(String, String)>;

pub(super) fn put(attributes: &mut Attributes, key: &str, value: String) {
    match attributes.iter_mut().find(|(k, _)| k == key) {
        Some(slot) => slot.1 = value,
        None => attributes.push((key.to_owned(), value)),
    }
}

pub(super) fn get<'a>(attributes: &'a Attributes, key: &str) -> Option<&'a str> {
    attributes
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
}

fn remove(attributes: &mut Attributes, key: &str) -> Option<String> {
    let at = attributes.iter().position(|(k, _)| k == key)?;
    Some(attributes.remove(at).1)
}

#[derive(Clone, Debug)]
pub(super) struct Sequence {
    pub name: String,
    pub length: i32,
    pub attributes: Attributes,
}

impl Sequence {
    /// `SAMSequenceRecord.isSameSequence`, for sequences at one place of two lists.
    pub(super) fn same_as(&self, other: &Self) -> bool {
        if self.length != 0 && other.length != 0 && self.length != other.length {
            return false;
        }
        let md5 = |x: &Self| {
            let text = get(&x.attributes, "M5")?;
            Some(text.trim_start_matches('0').to_ascii_lowercase())
        };
        if let (Some(a), Some(b)) = (md5(self), md5(other)) {
            return a == b;
        }
        let also = |x: &Self, name: &str| {
            get(&x.attributes, "AN").is_some_and(|all| all.split(',').any(|y| y == name))
        };
        self.name == other.name || also(self, &other.name) || also(other, &self.name)
    }
}

#[derive(Clone, Debug)]
pub(super) struct Record {
    pub id: String,
    pub attributes: Attributes,
}

#[derive(Clone, Debug)]
pub(super) struct Header {
    /// `@HD`, starting with `VN`.
    pub hd: Attributes,
    pub sequences: Vec<Sequence>,
    pub read_groups: Vec<Record>,
    pub programs: Vec<Record>,
    /// Whole `@CO` lines.
    pub comments: Vec<String>,
}

/// Bytes to the characters HTSJDK makes of them.
pub(super) fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

/// Characters back to bytes, as HTSJDK writes them (the low byte of each).
pub(super) fn bytes(text: &str) -> Vec<u8> {
    text.chars().map(|c| c as u32 as u8).collect()
}

const ORDERS: [&str; 4] = ["unsorted", "queryname", "coordinate", "unknown"];
const GROUPS: [&str; 3] = ["none", "query", "reference"];

impl Header {
    /// `SAMTextHeaderCodec.decode` with strict validation. `binary` is the
    /// reference dictionary that follows the text in a BAM file.
    pub(super) fn parse(text: &str, binary: Vec<(String, i32)>) -> Result<Self, Failure> {
        let mut header = Self {
            hd: vec![("VN".into(), "1.6".into())],
            sequences: Vec::new(),
            read_groups: Vec::new(),
            programs: Vec::new(),
            comments: Vec::new(),
        };
        for line in lines(text) {
            let bad = |why: &str| Failure::malformed(format!("SAM header: {why}: {line}"));
            let fields: Vec<&str> = line.split('\t').collect();
            let kind = &fields[0][1..];
            if kind == "CO" {
                header.comments.push(line.to_owned());
                continue;
            }
            if !matches!(kind, "HD" | "SQ" | "RG" | "PG") {
                return Err(bad("unrecognized header record type"));
            }
            let mut pairs: Attributes = Vec::new();
            for field in &fields[1..] {
                let Some((key, value)) = field.split_once(':') else {
                    return Err(bad("key:value pair cannot be parsed"));
                };
                if let Some(old) = get(&pairs, key) {
                    if old != value {
                        return Err(bad("tag given twice with different values"));
                    }
                    continue;
                }
                if key.chars().count() != 2 {
                    return Err(bad("key is not two characters"));
                }
                if key == "SO" && !ORDERS.contains(&value) {
                    return Err(bad("non-conforming SO tag"));
                }
                pairs.push((key.to_owned(), value.to_owned()));
            }
            match kind {
                "HD" => {
                    if get(&pairs, "VN").is_none() {
                        return Err(bad("@HD line missing VN tag"));
                    }
                    if let Some(go) = get(&pairs, "GO")
                        && !GROUPS.contains(&go)
                    {
                        return Err(bad("non-conforming GO tag"));
                    }
                    for (k, v) in pairs {
                        put(&mut header.hd, &k, v);
                    }
                }
                "SQ" => {
                    let name =
                        remove(&mut pairs, "SN").ok_or_else(|| bad("@SQ line missing SN"))?;
                    let length =
                        remove(&mut pairs, "LN").ok_or_else(|| bad("@SQ line missing LN"))?;
                    let length = java_int(&length).ok_or_else(|| bad("@SQ LN is not a number"))?;
                    let name = match name.find([' ', '\t', '\n', '\x0b', '\x0c', '\r']) {
                        Some(at) => name[..at].to_owned(),
                        None => name,
                    };
                    header.sequences.push(Sequence {
                        name,
                        length,
                        attributes: pairs,
                    });
                }
                "RG" => {
                    let id = remove(&mut pairs, "ID").ok_or_else(|| bad("@RG line missing ID"))?;
                    if get(&pairs, "SM").is_none() {
                        return Err(bad("@RG line missing SM tag"));
                    }
                    if let Some(pi) = get(&pairs, "PI")
                        && java_int(pi).is_none()
                    {
                        return Err(bad("PI is not numeric"));
                    }
                    if get(&pairs, "DT").is_some() {
                        // HTSJDK rewrites the date in the time zone of the machine.
                        return Err(Failure::from(
                            "a read group with a DT (date) field is not supported yet",
                        ));
                    }
                    header.read_groups.push(Record {
                        id,
                        attributes: pairs,
                    });
                }
                _ => {
                    let id = remove(&mut pairs, "ID").ok_or_else(|| bad("@PG line missing ID"))?;
                    header.programs.push(Record {
                        id,
                        attributes: pairs,
                    });
                }
            }
        }
        if header.sequences.is_empty() {
            header.sequences = binary
                .into_iter()
                .map(|(name, length)| Sequence {
                    name,
                    length,
                    attributes: Vec::new(),
                })
                .collect();
        } else if header.sequences.len() != binary.len()
            || header
                .sequences
                .iter()
                .zip(&binary)
                .any(|(s, (n, l))| s.name != *n || s.length != *l)
        {
            return Err(Failure::malformed(
                "the @SQ lines and the binary reference list of the BAM disagree",
            ));
        }
        let mut ids = std::collections::HashSet::new();
        for rg in &header.read_groups {
            if !ids.insert(rg.id.as_str()) {
                return Err(Failure::malformed(format!(
                    "read group {} is defined twice in the header",
                    rg.id
                )));
            }
        }
        Ok(header)
    }

    pub(super) fn sort_order(&self) -> &str {
        get(&self.hd, "SO").unwrap_or("unsorted")
    }

    pub(super) fn set(&mut self, key: &str, value: &str) {
        put(&mut self.hd, key, value.to_owned());
    }

    pub(super) fn read_group(&self, id: &str) -> Option<&Record> {
        self.read_groups.iter().find(|r| r.id == id)
    }

    /// The library of a read group: `LB`, or HTSJDK's name for none.
    pub(super) fn library(record: &Record) -> &str {
        get(&record.attributes, "LB").unwrap_or(UNKNOWN_LIBRARY)
    }

    /// `SAMTextHeaderCodec.encode`.
    pub(super) fn text(&self) -> String {
        let mut out = String::new();
        let mut line = |kind: &str, first: Option<String>, attributes: &Attributes| {
            out.push('@');
            out.push_str(kind);
            for field in first.iter() {
                out.push('\t');
                out.push_str(field);
            }
            for (k, v) in attributes {
                out.push('\t');
                out.push_str(k);
                out.push(':');
                out.push_str(v);
            }
            out.push('\n');
        };
        line("HD", None, &self.hd);
        for s in &self.sequences {
            let first = format!("SN:{}\tLN:{}", s.name, s.length);
            line("SQ", Some(first), &s.attributes);
        }
        for r in &self.read_groups {
            line("RG", Some(format!("ID:{}", r.id)), &r.attributes);
        }
        for r in &self.programs {
            line("PG", Some(format!("ID:{}", r.id)), &r.attributes);
        }
        for c in &self.comments {
            out.push_str(c);
            out.push('\n');
        }
        out
    }

    /// `SAMFileHeader.clone`: written with version 1.6 and read back.
    pub(super) fn cloned(&self) -> Self {
        let mut copy = self.clone();
        copy.hd.retain(|(k, _)| k != "VN");
        copy.hd.insert(0, ("VN".into(), "1.6".into()));
        copy
    }

    /// `addComment`.
    pub(super) fn add_comment(&mut self, comment: &str) {
        if comment.starts_with("@CO") {
            self.comments.push(comment.to_owned());
        } else {
            self.comments.push(format!("@CO\t{comment}"));
        }
    }

    /// The `@PG` lines MarkDuplicates adds, one for each `PG` value seen on
    /// the reads (or none), and the new ID that goes with each.
    pub(super) fn chain_programs(
        &mut self,
        seen: &JavaHashSet,
        id: &str,
        version: &str,
        command_line: &str,
        name: Option<&str>,
    ) -> Vec<(Option<String>, String)> {
        let mut taken = std::collections::HashSet::new();
        for p in &self.programs {
            taken.insert(p.id.clone());
        }
        let mut counter = taken.len() as i32;
        let mut chained = Vec::new();
        for existing in seen.iter() {
            let new_id = if taken.insert(id.to_owned()) {
                counter += 1;
                id.to_owned()
            } else {
                loop {
                    let candidate = format!("{id}.{}", base36(counter));
                    counter += 1;
                    if taken.insert(candidate.clone()) {
                        break candidate;
                    }
                }
            };
            let mut attributes = vec![
                ("VN".to_owned(), version.to_owned()),
                ("CL".to_owned(), command_line.to_owned()),
            ];
            if let Some(name) = name {
                attributes.push(("PN".to_owned(), name.to_owned()));
            }
            if let Some(previous) = existing {
                attributes.push(("PP".to_owned(), previous.clone()));
            }
            self.programs.push(Record {
                id: new_id.clone(),
                attributes,
            });
            chained.push((existing.clone(), new_id));
        }
        chained
    }
}

pub(super) const UNKNOWN_LIBRARY: &str = "Unknown Library";

/// `SamFileHeaderMerger.positiveFourDigitBase36Str`.
pub(super) fn base36(mut n: i32) -> String {
    if n == 0 {
        return "0".into();
    }
    let digits = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    let mut out = Vec::new();
    while n > 0 {
        out.push(digits[(n % 36) as usize]);
        n /= 36;
    }
    out.reverse();
    String::from_utf8(out).expect("ASCII digits")
}

/// `Integer.parseInt`.
fn java_int(text: &str) -> Option<i32> {
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.parse().ok()
}

/// The lines HTSJDK reads: each must start with `@`, and the first line that
/// does not ends the header. `\n`, `\r\n` and `\r` all end a line.
fn lines(text: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut rest = text;
    while rest.starts_with('@') {
        let end = rest.find(['\n', '\r']).unwrap_or(rest.len());
        out.push(&rest[..end]);
        rest = &rest[end..];
        if let Some(r) = rest.strip_prefix("\r\n") {
            rest = r;
        } else if !rest.is_empty() {
            rest = &rest[1..];
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn writes_lines_in_htsjdk_order_with_version_first() {
        let text = "@CO\thello\n@HD\tSO:coordinate\tVN:1.4\n@RG\tSM:s\tID:a\tLB:l\n\
                    @SQ\tLN:10\tSN:c1 extra\tM5:x\n@PG\tPN:bwa\tID:bwa\n";
        let header = Header::parse(text, vec![("c1".into(), 10)]).unwrap();
        assert_eq!(
            header.cloned().text(),
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10\tM5:x\n\
             @RG\tID:a\tSM:s\tLB:l\n@PG\tID:bwa\tPN:bwa\n@CO\thello\n"
        );
        assert_eq!(
            header.text().lines().next(),
            Some("@HD\tVN:1.4\tSO:coordinate")
        );
    }

    #[test]
    fn missing_header_gets_version_and_binary_dictionary() {
        let header = Header::parse("", vec![("c".into(), 5)]).unwrap();
        assert_eq!(header.text(), "@HD\tVN:1.6\n@SQ\tSN:c\tLN:5\n");
        assert!(Header::parse("@XY\ta:b\n", vec![]).is_err());
        assert!(Header::parse("@RG\tID:a\n", vec![]).is_err());
    }

    #[test]
    fn new_program_ids_avoid_taken_ones() {
        let mut header = Header::parse("@PG\tID:MarkDuplicates\n", vec![]).unwrap();
        let mut seen = JavaHashSet::default();
        seen.insert(None);
        seen.insert(Some("MarkDuplicates".into()));
        let chained =
            header.chain_programs(&seen, "MarkDuplicates", "v", "c", Some("MarkDuplicates"));
        assert_eq!(chained[0], (None, "MarkDuplicates.1".into()));
        assert_eq!(chained[1].1, "MarkDuplicates.2");
        assert_eq!(base36(36 * 36 + 1), "101");
    }
}
