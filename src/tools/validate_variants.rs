//! Bounded local REF/IDS/ALLELES/CHR_COUNTS validation.
use crate::{
    Failure,
    vcf::scan::{VcfEvent, visit_vcf},
};
use std::{
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
const LIMIT: u64 = 64 * 1024 * 1024;

pub fn run(args: &[String]) -> Result<(), Failure> {
    let mut input = None;
    let mut stream = None;
    let mut reference_path = None;
    let mut known_path = None;
    let mut excluded = HashSet::new();
    let mut skip_filtered = None;
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        i += 1;
        let value = if key == "--do-not-validate-filtered-records"
            && args.get(i).is_none_or(|x| x.starts_with('-'))
        {
            "true"
        } else {
            let value = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing validation argument"))?;
            i += 1;
            value.as_str()
        };
        match key {
            "--rust-stream-output" => {
                let flag = match value {
                    "true" => true,
                    "false" => false,
                    _ => return Err(Failure::cli("stream requires true/false")),
                };
                if stream.replace(flag).is_some() {
                    return Err(Failure::cli("duplicate stream option"));
                }
            }
            "-V" | "--variant" => {
                if input.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate input"));
                }
            }
            "--dbsnp" => {
                if known_path.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate known-site resource"));
                }
            }
            "-R" | "--reference" => {
                if reference_path.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate reference"));
                }
            }
            "-Xtype" | "--validation-type-to-exclude" => {
                if !["REF", "IDS", "ALLELES", "CHR_COUNTS"].contains(&value) {
                    return Err(Failure::cli(
                        "supported exclusions: REF IDS ALLELES CHR_COUNTS; ALL is unsupported",
                    ));
                }
                excluded.insert(value.to_owned());
            }
            "--do-not-validate-filtered-records" => {
                let flag = match value {
                    "true" => true,
                    "false" => false,
                    _ => return Err(Failure::cli("expected boolean")),
                };
                if skip_filtered.replace(flag).is_some() {
                    return Err(Failure::cli("duplicate filter option"));
                }
            }
            _ => {
                return Err(Failure::cli(format!(
                    "unsupported ValidateVariants option: {key}"
                )));
            }
        }
    }
    if reference_path.is_none()
        && (!excluded.contains("REF") || (known_path.is_none() && !excluded.contains("IDS")))
    {
        return Err(Failure::cli(
            "supply -R or explicitly exclude REF; without reference or known sites explicitly exclude REF and IDS",
        ));
    }
    if excluded.contains("ALLELES")
        && excluded.contains("CHR_COUNTS")
        && (reference_path.is_none() || excluded.contains("REF"))
        && (known_path.is_none() || excluded.contains("IDS"))
    {
        return Err(Failure::cli(
            "at least one available validation category must remain enabled",
        ));
    }
    let input = input.ok_or_else(|| Failure::cli("missing -V"))?;
    let mut reference = reference_path
        .as_deref()
        .map(crate::reference::Reference::open)
        .transpose()?;
    let reference_dictionary: HashMap<_, _> = reference
        .as_ref()
        .map(|r| {
            r.entries
                .iter()
                .enumerate()
                .map(|(i, e)| (e.name.clone(), (i, e.length)))
                .collect()
        })
        .unwrap_or_default();
    let mut known = known_path.as_deref().map(KnownSites::load).transpose()?;
    if let Some(known) = &known {
        for (name, length) in &known.dictionary {
            if reference.is_some()
                && reference_dictionary
                    .get(name)
                    .is_none_or(|(_, n)| *n != *length as u64)
            {
                return Err(Failure::from("known-site/reference dictionaries disagree"));
            }
        }
    }
    let mut vcf_dictionary = HashMap::new();
    let prepared = if stream == Some(true) {
        crate::vcf::input::prepare_stream_scan(&input, false)?
    } else {
        crate::vcf::input::prepare(&input, false, false)?
    };
    let reader = crate::vcf::stage::Lines::new(prepared.reader);
    let mut header_bytes = 0usize;
    let mut definitions = HashSet::new();
    visit_vcf(reader, None, None, |event| {
        match event {
            VcfEvent::Metadata(line) => {
                header_bytes += line.len() + 1;
                if header_bytes > 8 * 1024 * 1024 {
                    return Err("validation header exceeds 8 MiB budget".into());
                }
                if (reference.is_some() || known.is_some()) && line.starts_with("##contig=") {
                    crate::interval::add_contig(line, &mut vcf_dictionary)?;
                }
                if let Some(body) = line.strip_prefix("##FORMAT=<ID=") {
                    let id = body.split(',').next().unwrap_or("");
                    definitions.insert(id.to_owned());
                }
            }
            VcfEvent::Header(cols) => {
                for (name, length) in &vcf_dictionary {
                    if reference.is_some()
                        && reference_dictionary
                            .get(name)
                            .is_none_or(|(_, n)| *n != *length as u64)
                    {
                        return Err(Failure::from("VCF/reference dictionaries disagree"));
                    }
                }
                if let Some(known) = &known {
                    for (name, length) in &vcf_dictionary {
                        if known.dictionary.get(name).is_some_and(|n| n != length) {
                            return Err(Failure::from("VCF/known-site dictionaries disagree"));
                        }
                    }
                }
                if cols.len() > 9 {
                    let names = &cols[9..];
                    let mut unique = HashSet::new();
                    if names.len() > 128
                        || names.iter().any(|n| !unique.insert(*n))
                        || !definitions.contains("GT")
                    {
                        return Err(Failure::from(
                            "validation supports at most 128 unique samples with declared GT",
                        ));
                    }
                }
            }
            VcfEvent::Record(cols) => validate_record(
                cols,
                &excluded,
                skip_filtered.unwrap_or(false),
                reference.as_mut(),
                &reference_dictionary,
                known.as_mut(),
            )?,
        }
        Ok(())
    })?;
    eprintln!(
        "Validated {} only; {}no files written",
        ["REF", "IDS", "ALLELES", "CHR_COUNTS"]
            .into_iter()
            .filter(|k| !excluded.contains(*k)
                && (*k != "REF" || reference.is_some())
                && (*k != "IDS" || known.is_some()))
            .collect::<Vec<_>>()
            .join("/"),
        if known.is_none() {
            "IDS not performed (no dbSNP); "
        } else {
            ""
        }
    );
    Ok(())
}

fn validate_record(
    cols: &[&str],
    excluded: &HashSet<String>,
    skip_filtered: bool,
    reference: Option<&mut crate::reference::Reference>,
    reference_dictionary: &HashMap<String, (usize, u64)>,
    known: Option<&mut KnownSites>,
) -> Result<(), Failure> {
    let alternates: Vec<_> = if cols[4] == "." {
        Vec::new()
    } else {
        cols[4].split(',').collect()
    };
    if alternates.len() > 2
        || std::iter::once(cols[3])
            .chain(alternates.iter().copied())
            .any(|a| a.len() > 1000 || !a.bytes().all(|b| b"ACGTN".contains(&b)))
    {
        return Err(Failure::from(
            "validation supports uppercase concrete alleles, at most two ALT, <=1000 bases; no symbolic/gVCF/star alleles",
        ));
    }
    let mut info = HashMap::new();
    if cols[7] != "." {
        for item in cols[7].split(';') {
            let (key, value) = item.split_once('=').unwrap_or((item, ""));
            if info.insert(key, value).is_some() {
                return Err(Failure::malformed("duplicate INFO is unsupported"));
            }
        }
    }
    let mut observed = vec![false; alternates.len() + 1];
    observed[0] = true;
    let mut counts = vec![0_i32; alternates.len() + 1];
    let has_genotypes = cols.len() > 9;
    if has_genotypes {
        let keys: Vec<_> = cols[8].split(':').collect();
        let mut unique = HashSet::new();
        if keys.first() != Some(&"GT")
            || keys
                .iter()
                .any(|k| !["GT", "FT", "DP", "AD", "GQ", "PL"].contains(k) || !unique.insert(*k))
        {
            return Err(Failure::from(
                "validation supports unique GT-first GT/FT/DP/AD/GQ/PL fields",
            ));
        }
        for sample in &cols[9..] {
            let values: Vec<_> = sample.split(':').collect();
            if values.len() > keys.len() {
                return Err(Failure::malformed("too many genotype values"));
            }
            let gt = values[0].as_bytes();
            if gt.len() != 3 || !b"/|".contains(&gt[1]) {
                return Err(Failure::from(
                    "validation supports explicit diploid GT only",
                ));
            }
            let filter = keys
                .iter()
                .position(|k| *k == "FT")
                .and_then(|i| values.get(i))
                .copied()
                .unwrap_or(".");
            if ![".", "PASS"].contains(&filter)
                && filter.split(';').any(|label| {
                    label.is_empty()
                        || label == "PASS"
                        || !label.as_bytes()[0].is_ascii_alphabetic()
                        || !label
                            .bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
                })
            {
                return Err(Failure::from(
                    "validation supports simple FT identifiers, PASS or dot",
                ));
            }
            let filtered = ![".", "PASS"].contains(&filter);
            for a in [gt[0], gt[2]] {
                if a == b'.' {
                    continue;
                }
                if !(b'0'..b'0' + observed.len() as u8).contains(&a) {
                    return Err(Failure::malformed(
                        "genotype allele outside record allele set",
                    ));
                }
                let index = usize::from(a - b'0');
                observed[index] = true;
                if !filtered {
                    counts[index] += 1;
                }
            }
        }
    }
    // Validate the supported shape even when semantic validation is skipped.
    if skip_filtered && !matches!(cols[6], "PASS" | ".") {
        return Ok(());
    }
    let fail = |kind: &str, message: &str| {
        Failure::from(format!(
            "{kind} validation failed at {}:{}: {message}",
            cols[0], cols[1]
        ))
    };
    if let Some(reference) = reference {
        let (idx, length) = reference_dictionary
            .get(cols[0])
            .ok_or_else(|| fail("REF", "contig not in reference"))?;
        let start = cols[1]
            .parse::<u64>()
            .map_err(|_| Failure::malformed("invalid position"))?;
        let end = start
            .checked_add(cols[3].len() as u64 - 1)
            .ok_or_else(|| fail("REF", "coordinate overflow"))?;
        if end > *length {
            return Err(Failure::malformed(format!(
                "REF query extends beyond contig {}:{}",
                cols[0], start
            )));
        }
        if !excluded.contains("REF") && reference.fetch(*idx, start, end)? != cols[3].as_bytes() {
            return Err(fail("REF", "VCF REF does not match FASTA"));
        }
    }
    if !excluded.contains("IDS")
        && let Some(known) = known
    {
        let query_ids = ids(cols[2])?;
        let start = cols[1]
            .parse::<u32>()
            .map_err(|_| Failure::malformed("invalid position"))?;
        if info.contains_key("END") {
            return Err(Failure::from(
                "IDS validation does not support INFO/END spans",
            ));
        }
        let end = start
            .checked_add(cols[3].len() as u32 - 1)
            .ok_or("known-site query overflow")?;
        let found = known.overlapping(cols[0], start, end)?;
        // GATK skips IDS if there are no overlapping resource IDs, but a dot
        // ID on an overlapping resource record is a nonempty set.
        if !found.is_empty()
            && query_ids
                .iter()
                .any(|id| id.starts_with("rs") && !found.contains(id.as_str()))
        {
            return Err(fail(
                "IDS",
                "rs ID not present in overlapping known-site records",
            ));
        }
    }
    if !excluded.contains("ALLELES") && has_genotypes && observed.iter().any(|v| !v) {
        return Err(fail("ALLELES", "ALT is not observed in any genotype"));
    }
    if !excluded.contains("CHR_COUNTS") {
        for key in ["AC", "AF"] {
            if let Some(value) = info.get(key)
                && value.split(',').count() != alternates.len().max(1)
            {
                return Err(fail(
                    "CHR_COUNTS",
                    "AC/AF cardinality differs from ALT count",
                ));
            }
        }
        if has_genotypes {
            if let Some(value) = info.get("AN")
                && integer(value)? != counts.iter().sum::<i32>()
            {
                return Err(fail(
                    "CHR_COUNTS",
                    "AN differs from unfiltered called chromosome count",
                ));
            }
            if let Some(value) = info.get("AC") {
                for (value, expected) in value.split(',').zip(counts.iter().skip(1)) {
                    if integer(value)? != *expected {
                        return Err(fail(
                            "CHR_COUNTS",
                            "AC differs from unfiltered called ALT count",
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}
fn integer(value: &str) -> Result<i32, Failure> {
    let n = value
        .parse::<i32>()
        .map_err(|_| Failure::malformed("AC/AN requires nonnegative integer"))?;
    if n < 0 || n.to_string() != value {
        return Err(Failure::malformed(
            "AC/AN requires canonical nonnegative integer",
        ));
    }
    Ok(n)
}

struct KnownRecord {
    start: u32,
    end: u32,
    prefix_end: u32,
    ids: Vec<String>,
}
struct KnownSites {
    records: HashMap<String, Vec<KnownRecord>>,
    dictionary: HashMap<String, i32>,
    work: usize,
}
fn ids(value: &str) -> Result<Vec<String>, Failure> {
    if value.len() > 4096 || !value.is_ascii() || value.bytes().any(|b| b.is_ascii_whitespace()) {
        return Err(Failure::from(
            "IDS requires ASCII identifiers totaling <=4096 bytes",
        ));
    }
    let ids: Vec<_> = value.split(';').map(str::to_owned).collect();
    if ids.len() > 128 || ids.iter().any(String::is_empty) {
        return Err(Failure::from(
            "IDS supports 1..128 nonempty semicolon-separated identifiers",
        ));
    }
    Ok(ids)
}
impl KnownSites {
    fn load(path: &std::path::Path) -> Result<Self, Failure> {
        let prepared = crate::vcf::input::prepare(path, true, false)?;
        let mut data = Vec::new();
        prepared
            .reader
            .take(LIMIT + 1)
            .read_to_end(&mut data)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        if data.len() as u64 > LIMIT {
            return Err("known-site VCF exceeds 64 MiB".into());
        }
        let mut result = Self {
            records: HashMap::new(),
            dictionary: HashMap::new(),
            work: 0,
        };
        let mut count = 0;
        visit_vcf(
            BufReader::new(Cursor::new(data)),
            None,
            prepared.plain_counts.as_ref(),
            |event| {
                match event {
                    VcfEvent::Metadata(line) if line.starts_with("##contig=") => {
                        crate::interval::add_contig(line, &mut result.dictionary)?
                    }
                    VcfEvent::Header(cols) if cols.len() != 8 => {
                        return Err("known-site resource must be sites-only VCF".into());
                    }
                    VcfEvent::Record(cols) => {
                        count += 1;
                        if count > 100_000 {
                            return Err("known-site resource exceeds 100000 records".into());
                        }
                        if cols[7].split(';').any(|x| x.starts_with("END="))
                            || cols[4].split(',').count() > 2
                            || std::iter::once(cols[3])
                                .chain(cols[4].split(',').filter(|x| *x != "."))
                                .any(|a| {
                                    a.len() > 1000 || !a.bytes().all(|b| b"ACGTN".contains(&b))
                                })
                        {
                            return Err("known-site resource requires <=2 concrete ALT, alleles <=1000 bases, no END/symbolic/star".into());
                        }
                        let start = cols[1]
                            .parse::<u32>()
                            .map_err(|_| Failure::malformed("invalid known-site position"))?;
                        let end = start
                            .checked_add(cols[3].len() as u32 - 1)
                            .ok_or("known-site span overflow")?;
                        if result
                            .dictionary
                            .get(cols[0])
                            .is_none_or(|n| end > *n as u32)
                        {
                            return Err("known-site record outside declared dictionary".into());
                        }
                        result
                            .records
                            .entry(cols[0].to_owned())
                            .or_default()
                            .push(KnownRecord {
                                start,
                                end,
                                prefix_end: 0,
                                ids: ids(cols[2])?,
                            });
                    }
                    _ => {}
                }
                Ok(())
            },
        )?;
        for records in result.records.values_mut() {
            records.sort_by_key(|r| r.start);
            let mut max_end = 0;
            for r in records {
                max_end = max_end.max(r.end);
                r.prefix_end = max_end;
            }
        }
        Ok(result)
    }
    fn overlapping(
        &mut self,
        contig: &str,
        start: u32,
        end: u32,
    ) -> Result<HashSet<&str>, Failure> {
        let mut ids = HashSet::new();
        if let Some(records) = self.records.get(contig) {
            let stop = records.partition_point(|r| r.start <= end);
            for r in records[..stop].iter().rev() {
                if r.prefix_end < start {
                    break;
                }
                self.work += 1;
                if self.work > 1_000_000 {
                    return Err("known-site overlap work exceeds 1000000 candidates".into());
                }
                if r.end >= start {
                    ids.extend(r.ids.iter().map(String::as_str));
                }
            }
        }
        Ok(ids)
    }
}
