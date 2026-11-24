//! Bounded local REF/ALLELES/CHR_COUNTS validation; no dbSNP validation.
use crate::{Failure, VcfEvent, visit_vcf};
use std::{
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
const LIMIT: u64 = 64 * 1024 * 1024;

pub fn run(args: &[String]) -> Result<(), Failure> {
    let mut input = None;
    let mut reference_path = None;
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
            "-V" | "--variant" => {
                if input.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate input"));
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
    if reference_path.is_none() && (!excluded.contains("REF") || !excluded.contains("IDS")) {
        return Err(Failure::cli(
            "supply -R for REF validation, or explicitly exclude REF and IDS without a reference; dbSNP is not implemented",
        ));
    }
    if excluded.contains("ALLELES")
        && excluded.contains("CHR_COUNTS")
        && (reference_path.is_none() || excluded.contains("REF"))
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
    let mut vcf_dictionary = HashMap::new();
    let prepared = crate::vcf_input::prepare(&input, false, false)?;
    let mut data = Vec::new();
    prepared
        .reader
        .take(LIMIT + 1)
        .read_to_end(&mut data)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    if data.len() as u64 > LIMIT {
        return Err(Failure::from(
            "validation exceeds 64 MiB decoded-input budget",
        ));
    }
    let mut definitions = HashSet::new();
    visit_vcf(BufReader::new(Cursor::new(data)), None, None, |event| {
        match event {
            VcfEvent::Metadata(line) => {
                if reference.is_some() && line.starts_with("##contig=") {
                    crate::interval::add_contig(line, &mut vcf_dictionary)?;
                }
                if let Some(body) = line.strip_prefix("##FORMAT=<ID=") {
                    let id = body.split(',').next().unwrap_or("");
                    definitions.insert(id.to_owned());
                }
            }
            VcfEvent::Header(cols) => {
                for (name, length) in &vcf_dictionary {
                    if reference_dictionary
                        .get(name)
                        .is_none_or(|(_, n)| *n != *length as u64)
                    {
                        return Err(Failure::from("VCF/reference dictionaries disagree"));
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
            )?,
        }
        Ok(())
    })?;
    eprintln!(
        "Validated {} only; IDS not performed (no dbSNP); no files written",
        ["REF", "ALLELES", "CHR_COUNTS"]
            .into_iter()
            .filter(|k| !excluded.contains(*k) && (*k != "REF" || reference.is_some()))
            .collect::<Vec<_>>()
            .join("/")
    );
    Ok(())
}

fn validate_record(
    cols: &[&str],
    excluded: &HashSet<String>,
    skip_filtered: bool,
    reference: Option<&mut crate::reference::Reference>,
    reference_dictionary: &HashMap<String, (usize, u64)>,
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
