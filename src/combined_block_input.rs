//! Offline combined-gVCF boundary parser. No source admission, AF or GT inference.
//! The caller must supply a window from the current audited Session request.
use crate::{mixed_ploidy_input::Sample, reference_session::RecordWindow};
type Result<T> = std::result::Result<T, String>;
#[derive(Debug, PartialEq, Eq)]
pub enum Kind {
    ReferenceBlock,
    Variant,
    DeletionShadow,
}
#[derive(Debug, PartialEq, Eq)]
pub enum Evidence {
    Uncovered,
    Reference,
    Allelic,
}
#[derive(Debug)]
pub struct Entry {
    pub format: Sample,
    pub dp: u32,
    pub min_dp: Option<u32>,
    pub gq: u32,
    pub evidence: Evidence,
}
#[derive(Debug)]
pub struct Record {
    pub reference: String,
    pub alternates: Vec<String>,
    pub pos: u64,
    pub end: u64,
    pub kind: Kind,
    pub samples: Vec<Entry>,
}
#[derive(Debug)]
pub struct Combined {
    pub names: Vec<String>,
    pub ploidies: Vec<usize>,
    pub records: Vec<Record>,
}
fn scalar(keys: &[&str], vals: &[&str], name: &str) -> Result<Option<u32>> {
    let v = keys
        .iter()
        .position(|k| *k == name)
        .and_then(|i| vals.get(i))
        .copied()
        .unwrap_or(".");
    if v == "." {
        Ok(None)
    } else {
        v.parse().map(Some).map_err(|_| format!("invalid {name}"))
    }
}
pub fn parse(text: &str, window: &RecordWindow, start: u64, end: u64) -> Result<Combined> {
    parse_profile(text, window, start, end, false, false, false)
}
/// Explicit development interoperability profile: END may be omitted for a
/// one-base NON_REF reference record, as emitted by Broad CombineGVCFs.
pub fn parse_with_singletons(
    text: &str,
    window: &RecordWindow,
    start: u64,
    end: u64,
) -> Result<Combined> {
    parse_profile(text, window, start, end, true, false, false)
}
/// Internal output validation only for exact-replayed diploid distinct-SNP pair.
pub(crate) fn parse_distinct_output(
    text: &str,
    window: &RecordWindow,
    start: u64,
    end: u64,
) -> Result<Combined> {
    let parsed = parse_profile(text, window, start, end, true, true, false)?;
    if parsed.ploidies != [2, 2]
        || parsed
            .records
            .iter()
            .filter(|r| r.kind == Kind::Variant)
            .count()
            != 1
    {
        return Err("distinct output requires diploid pair and one site".into());
    }
    Ok(parsed)
}
/// Internal insertion merge output validator only; no Genotype source admission.
pub(crate) fn parse_insertion_output(
    text: &str,
    window: &RecordWindow,
    start: u64,
    end: u64,
) -> Result<Combined> {
    let parsed = parse_profile(text, window, start, end, true, false, true)?;
    let variants: Vec<_> = parsed
        .records
        .iter()
        .filter(|r| r.kind == Kind::Variant)
        .collect();
    if parsed.ploidies != [6, 6]
        || variants.len() != 1
        || parsed
            .records
            .iter()
            .any(|r| r.alternates.iter().any(|a| a == "*"))
        || variants[0].reference.len() != 1
        || variants[0].alternates.len() != 2
        || !(2..=3).contains(&variants[0].alternates[0].len())
        || !variants[0].alternates[0].starts_with(&variants[0].reference)
        || variants[0].end != variants[0].pos
    {
        return Err("six-ploid single insertion output required".into());
    }
    Ok(parsed)
}
fn parse_profile(
    text: &str,
    window: &RecordWindow,
    start: u64,
    end: u64,
    singletons: bool,
    distinct: bool,
    insertion: bool,
) -> Result<Combined> {
    if text.len() > 1 << 20 || start == 0 || end < start || end - start >= 4096 {
        return Err("combined text/window budget".into());
    }
    let mut names = None;
    let mut records = Vec::new();
    let mut ploidies = Vec::new();
    let mut deletion_end = Vec::new();
    let mut next = start;
    let mut headers = 0;
    for line in text.lines() {
        if line.len() > 65536 {
            return Err("combined line budget".into());
        }
        if line.starts_with('#') {
            headers += 1;
            if headers > 128 || !records.is_empty() {
                return Err("header budget/order".into());
            }
            if line.starts_with("#CHROM\t") {
                if names.is_some() {
                    return Err("duplicate column header".into());
                }
                let columns: Vec<_> = line.split('\t').collect();
                if columns.len() < 10
                    || columns.len() > 12
                    || columns[..9]
                        != [
                            "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                        ]
                {
                    return Err("combined columns/sample budget".into());
                }
                let n: Vec<_> = columns[9..].iter().map(|s| s.to_string()).collect();
                for (i, s) in n.iter().enumerate() {
                    if s.is_empty() || n[..i].contains(s) {
                        return Err("duplicate/empty sample".into());
                    }
                }
                deletion_end = vec![0; n.len()];
                names = Some(n);
            }
            continue;
        }
        let n = names.as_ref().ok_or("missing column header")?;
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 9 + n.len() || records.len() >= 64 {
            return Err("record width/count budget".into());
        }
        let pos: u64 = f[1].parse().map_err(|_| "invalid POS")?;
        if pos != next {
            return Err("record gap, overlap or order mismatch".into());
        }
        let mut stop = None;
        for item in f[7].split(';') {
            if item == "END" {
                return Err("END without value".into());
            }
            if let Some(v) = item.strip_prefix("END=") {
                if stop.is_some() {
                    return Err("duplicate END".into());
                }
                stop = Some(v.parse::<u64>().map_err(|_| "invalid END")?);
            }
        }
        window
            .validate(f[0], pos, f[3].as_bytes(), stop)
            .map_err(|e| e.to_string())?;
        let alts: Vec<_> = f[4].split(',').collect();
        if alts.last() != Some(&"<NON_REF>") || alts.len() > 3 {
            return Err("NON_REF/allele contract".into());
        }
        for (i, a) in alts.iter().enumerate() {
            if alts[..i].contains(a) {
                return Err("duplicate ALT".into());
            }
        }
        let star = alts.iter().position(|a| *a == "*").map(|i| i + 1);
        if alts
            .iter()
            .filter(|a| **a != "*" && **a != "<NON_REF>")
            .count()
            > if distinct { 2 } else { 1 }
        {
            return Err("one concrete ALT per record required".into());
        }
        if distinct
            && alts != ["<NON_REF>"]
            && (f[3].len() != 1 || alts.len() != 3 || star.is_some())
        {
            return Err("distinct output requires two concrete SNP ALTs".into());
        }
        let mut del = None;
        for (i, a) in alts.iter().enumerate() {
            if *a == "*" || *a == "<NON_REF>" {
                continue;
            }
            if f[3].len() > 1 && a.len() == 1 && f[3].starts_with(a) {
                if del.is_some() || f[3].len() > 9 {
                    return Err("deletion shape budget".into());
                }
                del = Some(i + 1);
            } else if insertion
                && f[3].len() == 1
                && (2..=3).contains(&a.len())
                && a.starts_with(f[3])
                && a.bytes().all(|b| b"ACGT".contains(&b))
            {
                // An insertion consumes its anchor only and never starts a deletion shadow.
                continue;
            } else if f[3].len() != 1
                || a.len() != 1
                || !b"ACGT".contains(&a.as_bytes()[0])
                || *a == f[3]
            {
                return Err("unsupported concrete allele".into());
            }
        }
        let kind = if alts == ["<NON_REF>"] {
            Kind::ReferenceBlock
        } else if alts == ["*", "<NON_REF>"] {
            Kind::DeletionShadow
        } else {
            Kind::Variant
        };
        if (stop.is_some() && kind != Kind::ReferenceBlock)
            || (kind == Kind::ReferenceBlock
                && (f[3].len() != 1 || (stop.is_none() && !singletons)))
        {
            return Err("END only on single-base reference block".into());
        }
        if star.is_some() && !deletion_end.iter().any(|&e| e >= pos) {
            return Err("orphan deletion star".into());
        }
        if star.is_none() && deletion_end.iter().any(|&e| e >= pos) {
            return Err("missing deletion shadow".into());
        }
        let keys: Vec<_> = f[8].split(':').collect();
        let mut samples = Vec::new();
        for (i, value) in f[9..].iter().enumerate() {
            let sample = Sample::parse(f[8], value, alts.len() + 1).map_err(str::to_string)?;
            if sample.gt.iter().any(Option::is_some) {
                return Err("combined GT must remain no-call".into());
            }
            if records.is_empty() {
                ploidies.push(sample.ploidy);
            } else if sample.ploidy != ploidies[i] {
                return Err("sample ploidy changed across records".into());
            }
            let vals: Vec<_> = value.split(':').collect();
            let dp = scalar(&keys, &vals, "DP")?.ok_or("missing DP")?;
            let gq = scalar(&keys, &vals, "GQ")?.ok_or("missing GQ")?;
            let min_dp = scalar(&keys, &vals, "MIN_DP")?;
            if min_dp.is_some_and(|m| m > dp) || gq > 99 {
                return Err("invalid depth/GQ relation".into());
            }
            let pl = sample
                .pl
                .as_ref()
                .ok_or("missing PL unsupported by block contract")?;
            if dp > 1_000_000
                || pl.iter().any(|&p| p > 1_000_000)
                || sample
                    .ad
                    .as_ref()
                    .is_some_and(|a| a.iter().any(|&v| v > 1_000_000))
            {
                return Err("sample count budget".into());
            }
            let evidence = if dp == 0 {
                if gq != 0
                    || min_dp != Some(0)
                    || pl.iter().any(|&v| v != 0)
                    || sample
                        .ad
                        .as_ref()
                        .is_some_and(|a| a.iter().any(|&v| v != 0))
                {
                    return Err("inconsistent uncovered evidence".into());
                }
                Evidence::Uncovered
            } else if sample.ad.is_none() {
                if min_dp.is_none_or(|v| v == 0) || pl[0] != 0 || !pl[1..].iter().any(|&v| v > 0) {
                    return Err("unsupported reference evidence".into());
                }
                Evidence::Reference
            } else {
                Evidence::Allelic
            };
            if kind == Kind::ReferenceBlock && evidence == Evidence::Allelic {
                return Err("AD-bearing block not covered".into());
            }
            if let Some(j) = star {
                let support = sample.ad.as_ref().is_some_and(|a| a[j] > 0);
                if support != (deletion_end[i] >= pos) {
                    return Err("star support differs from preceding deletion sample".into());
                }
            }
            if let Some(j) = del
                && sample.ad.as_ref().is_some_and(|a| a[j] > 0)
            {
                deletion_end[i] = pos
                    .checked_add(f[3].len() as u64 - 1)
                    .ok_or("deletion end overflow")?;
            }
            samples.push(Entry {
                format: sample,
                dp,
                min_dp,
                gq,
                evidence,
            });
        }
        let last = stop.unwrap_or(pos);
        next = last.checked_add(1).ok_or("record end overflow")?;
        records.push(Record {
            reference: f[3].to_owned(),
            alternates: alts.iter().map(|a| a.to_string()).collect(),
            pos,
            end: last,
            kind,
            samples,
        });
    }
    if records.is_empty() || next != end.checked_add(1).ok_or("window end overflow")? {
        return Err("incomplete window coverage".into());
    }
    Ok(Combined {
        names: names.ok_or("missing header")?,
        ploidies,
        records,
    })
}
