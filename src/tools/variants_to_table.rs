//! Standard-field and textual INFO subset of GATK VariantsToTable.
use crate::vcf::genotype::genotype_values;
use crate::{
    Failure,
    vcf::scan::{VcfEvent, visit_vcf},
};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{BufRead, BufReader, Cursor, Read, Write},
};

const MAX_TABLE: usize = 64 * 1024 * 1024;

pub fn run(args: &[String]) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let mut fields = Vec::new();
    let mut genotype_fields = Vec::new();
    let mut allele_depth_fields = Vec::new();
    let mut show_filtered = false;
    let mut error_missing = false;
    let mut split_multi = false;
    let mut moltenize = false;
    let mut stream_output = false;
    let mut regions = Vec::new();
    let mut interval_groups = Vec::new();
    let mut intersection = None;
    let mut exclusions = Vec::new();
    let mut exclusion_padding = None;
    let mut padding = None;
    let mut i = 0;
    while i < args.len() {
        let option = args[i].as_str();
        if matches!(args[i].as_str(), "-isr" | "--interval-set-rule") {
            if intersection.is_some() {
                return Err(Failure::cli("duplicate interval set rule"));
            }
            i += 1;
            intersection = Some(match args.get(i).map(String::as_str) {
                Some("UNION") => false,
                Some("INTERSECTION") => true,
                _ => {
                    return Err(Failure::cli(
                        "interval set rule must be UNION or INTERSECTION",
                    ));
                }
            });
            i += 1;
            continue;
        }

        if matches!(option, "-L" | "--intervals" | "-XL" | "--exclude-intervals") {
            let destination = if matches!(option, "-XL" | "--exclude-intervals") {
                &mut exclusions
            } else {
                &mut regions
            };
            i += 1;
            let parsed = crate::interval::from_argument(
                args.get(i)
                    .ok_or_else(|| Failure::cli("missing interval value"))?,
            )?;
            if matches!(option, "-L" | "--intervals") {
                interval_groups.push(parsed.clone());
            }
            destination.extend(parsed);
            i += 1;
            continue;
        }
        if matches!(
            option,
            "-ip" | "--interval-padding" | "-ixp" | "--interval-exclusion-padding"
        ) {
            let destination = if matches!(option, "-ixp" | "--interval-exclusion-padding") {
                &mut exclusion_padding
            } else {
                &mut padding
            };
            if destination.is_some() {
                return Err(Failure::cli("duplicate interval padding argument"));
            }
            i += 1;
            *destination = Some(
                args.get(i)
                    .ok_or_else(|| Failure::cli("missing interval padding"))?
                    .parse::<i32>()
                    .map_err(|_| {
                        Failure::cli("interval padding must be a signed 32-bit integer")
                    })?,
            );
            i += 1;
            continue;
        }
        if matches!(
            option,
            "--show-filtered"
                | "--rust-stream-output"
                | "-raw"
                | "--error-if-missing-data"
                | "-EMD"
                | "--split-multi-allelic"
                | "-SMA"
                | "--moltenize"
                | "-moltenize"
        ) {
            let flag = if option == "--rust-stream-output" {
                &mut stream_output
            } else if matches!(option, "--show-filtered" | "-raw") {
                &mut show_filtered
            } else if matches!(option, "--split-multi-allelic" | "-SMA") {
                &mut split_multi
            } else if matches!(option, "--moltenize" | "-moltenize") {
                &mut moltenize
            } else {
                &mut error_missing
            };
            *flag = true;
            if let Some(value) = args
                .get(i + 1)
                .filter(|v| matches!(v.as_str(), "true" | "false"))
            {
                *flag = value == "true";
                i += 1;
            }
        } else {
            if !matches!(
                option,
                "-V" | "--variant"
                    | "-O"
                    | "--output"
                    | "-F"
                    | "--fields"
                    | "-GF"
                    | "--genotype-fields"
                    | "-ASGF"
                    | "--asGenotypeFieldsToTake"
            ) {
                return Err(Failure::cli(format!(
                    "unsupported VariantsToTable argument: {option}"
                )));
            }
            i += 1;
            let value = args
                .get(i)
                .filter(|v| !v.starts_with('-'))
                .ok_or_else(|| Failure::cli(format!("missing value for {option}")))?;
            match option {
                "-ASGF" | "--asGenotypeFieldsToTake" => {
                    if value != "AD" {
                        return Err(Failure::cli(
                            "allele-specific genotype export currently supports AD only",
                        ));
                    }
                    allele_depth_fields.push(value.as_str());
                }
                "-GF" | "--genotype-fields" => {
                    if !valid_key(value) {
                        return Err(Failure::cli(format!("unsupported genotype field: {value}")));
                    }
                    genotype_fields.push(value.as_str());
                }
                "-F" | "--fields" => {
                    if !(valid_key(value)
                        || value
                            .strip_suffix('*')
                            .is_some_and(|prefix| prefix.is_empty() || valid_key(prefix)))
                    {
                        return Err(Failure::cli(format!("unsupported table field: {value}")));
                    }
                    fields.push(value.as_str());
                }
                _ => {
                    let dest = if matches!(option, "-V" | "--variant") {
                        &mut input
                    } else {
                        &mut output
                    };
                    if dest.replace(value).is_some() {
                        return Err(Failure::cli(format!("duplicate argument: {option}")));
                    }
                }
            }
        }
        i += 1;
    }
    let input = input.ok_or_else(|| Failure::cli("missing required argument: --variant / -V"))?;
    let output = output.ok_or_else(|| Failure::cli("missing required argument: --output / -O"))?;
    let mut stream = if stream_output {
        let destination = std::path::Path::new(output);
        if destination.extension().is_none_or(|e| e != "tsv") {
            return Err(Failure::cli(
                "streamed table requires a new plain .tsv destination",
            ));
        }
        Some(crate::vcf::stage::Stage::new(destination)?)
    } else {
        None
    };
    let allele_depth_start = if allele_depth_fields.is_empty() {
        None
    } else {
        if !split_multi || moltenize {
            return Err(Failure::cli(
                "-ASGF AD requires --split-multi-allelic true and does not support moltenize",
            ));
        }
        let start = genotype_fields.len();
        genotype_fields.extend(allele_depth_fields);
        Some(start)
    };
    let automatic = fields.is_empty() && genotype_fields.is_empty();
    let path = std::path::Path::new(input);
    let region = if regions.is_empty() && exclusions.is_empty() {
        None
    } else {
        Some(
            crate::interval::IntervalSet::new(regions)
                .with_intersection(interval_groups, intersection.unwrap_or(false))
                .with_padding(padding.unwrap_or(0))
                .with_exclusions(exclusions, exclusion_padding.unwrap_or(0)),
        )
    };
    let mut prepared = if stream_output {
        crate::vcf::input::prepare_stream_scan(path, region.is_some())?
    } else {
        crate::vcf::input::prepare(path, region.is_some(), false)?
    };
    if stream_output {
        prepared.reader = Box::new(crate::vcf::stage::Lines::new(prepared.reader));
    }
    let discovered = if automatic {
        let selection = discover_fields(prepared.reader)?;
        prepared.reader = selection.reader;
        Some((selection.sites, selection.genotypes))
    } else {
        None
    };
    if let Some((sites, genotypes)) = &discovered {
        fields = sites.iter().map(String::as_str).collect();
        genotype_fields = genotypes.iter().map(String::as_str).collect();
    }
    if stream_output && fields.len() + genotype_fields.len() > 1024 {
        return Err(
            "streamed table supports at most 1024 requested columns/fields before sample expansion"
                .into(),
        );
    }
    let requested_genotype_fields: HashSet<_> = genotype_fields.iter().copied().collect();
    let mut table = String::new();
    let mut samples = Vec::new();
    let mut record_id = 0i64;
    let wants_sample_name = fields.contains(&"SAMPLE_NAME");
    let mut first_sample_name = None;
    let mut info_types = HashMap::new();
    let mut header_bytes = 0usize;
    visit_vcf(
        prepared.reader,
        region.as_ref(),
        prepared.plain_counts.as_ref(),
        |event| {
            let cols = match event {
                VcfEvent::Metadata(line) => {
                    if stream_output {
                        header_bytes += line.len() + 1;
                        if header_bytes > 8 * 1024 * 1024 {
                            return Err("streamed table metadata exceeds 8 MiB".into());
                        }
                    }
                    return info_header(line, &mut info_types).map(|_| ());
                }
                VcfEvent::Header(cols) => {
                    if stream_output
                        && cols.len().saturating_sub(9) > crate::vcf::stage::MAX_SAMPLES
                    {
                        return Err(format!(
                            "streamed table supports at most {} samples",
                            crate::vcf::stage::MAX_SAMPLES
                        )
                        .into());
                    }
                    if wants_sample_name || fields.iter().any(|f| summary_field(f)) {
                        let mut names = std::collections::HashSet::new();
                        if cols.iter().skip(9).any(|s| !names.insert(*s)) {
                            return Err(
                                "duplicate sample names are unsupported for summaries".into()
                            );
                        }
                    }
                    if wants_sample_name {
                        first_sample_name = cols.get(9).map(|s| s.to_string());
                    }
                    let mut header = fields.iter().map(|s| s.to_string()).collect::<Vec<_>>();
                    if !genotype_fields.is_empty() {
                        samples = cols
                            .iter()
                            .enumerate()
                            .skip(9)
                            .map(|(i, s)| (s.to_string(), i))
                            .collect();
                        if samples.iter().any(|(name, _)| !name.is_ascii()) {
                            return Err(
                                "non-ASCII sample names are unsupported for genotype export".into(),
                            );
                        }
                        samples.sort_by(|a, b| a.0.cmp(&b.0));
                        if samples.windows(2).any(|w| w[0].0 == w[1].0) {
                            return Err("duplicate sample names are unsupported".into());
                        }
                        if stream_output {
                            let bytes: usize = header.iter().map(|s| s.len() + 1).sum::<usize>()
                                + samples
                                    .iter()
                                    .map(|(name, _)| {
                                        genotype_fields
                                            .iter()
                                            .map(|field| name.len() + field.len() + 2)
                                            .sum::<usize>()
                                    })
                                    .sum::<usize>();
                            if bytes > MAX_TABLE {
                                return Err("streamed expanded header exceeds 64 MiB".into());
                            }
                        }
                        for (name, _) in &samples {
                            for field in &genotype_fields {
                                header.push(format!("{}.{field}", name.replace(' ', "_")));
                            }
                        }
                        if samples.is_empty() && fields.is_empty() {
                            return Err("There are no samples and no fields".into());
                        }
                    }
                    table = if moltenize {
                        "RecordID\tSample\tVariable\tValue".to_owned()
                    } else {
                        header.join("\t")
                    };
                    table.push('\n');
                    if table.len() > MAX_TABLE {
                        return Err("table exceeds supported 64 MiB output limit".into());
                    }
                    if let Some(stage) = stream.as_mut() {
                        stage.write(table.as_bytes())?;
                        table.clear();
                    }
                    return Ok(());
                }
                VcfEvent::Record(cols) => cols,
            };
            let annotations = info_values(cols[7], &info_types)?;
            // Breakend display normalization needs additional upstream characterization.
            if cols[4].contains(['[', ']'])
                || cols[4]
                    .split(',')
                    .any(|a| a != "." && (a.starts_with('.') || a.ends_with('.')))
            {
                return Err("VariantsToTable breakend alleles are unsupported".into());
            }
            if !show_filtered && !matches!(cols[6], "PASS" | ".") {
                return Ok(());
            }
            let filters = if fields.contains(&"FILTER") {
                crate::vcf::filter_order::display(cols[6])?
            } else {
                String::new()
            };
            if moltenize {
                record_id = record_id
                    .checked_add(1)
                    .ok_or_else(|| Failure::from("molten record identifier overflow"))?;
            }
            let properties = if fields
                .iter()
                .any(|f| matches!(*f, "TYPE" | "EVENTLENGTH" | "TRANSITION" | "MULTI-ALLELIC"))
            {
                Some(crate::vcf::properties::Properties::from_alleles(
                    cols[3], cols[4],
                )?)
            } else {
                None
            };
            let summary = if fields.iter().any(|f| summary_field(f) && *f != "NSAMPLES") {
                Some(genotype_summary(cols)?)
            } else {
                None
            };
            if wants_sample_name {
                if first_sample_name.is_none() {
                    return Err(Failure::malformed("SAMPLE_NAME requires a sample"));
                }
                // The original getter forces decoding of every sample, in header order.
                for column in 9..cols.len() {
                    genotype_values(cols, column, None)?;
                }
            }
            let row_start = table.len();
            for (i, field) in fields.iter().enumerate() {
                if i > 0 {
                    table.push('\t');
                }
                match *field {
                    "SAMPLE_NAME" => {
                        table.push_str(first_sample_name.as_deref().expect("validated sample"))
                    }
                    "CHROM" => table.push_str(cols[0]),
                    "POS" => table.push_str(
                        &cols[1]
                            .parse::<i32>()
                            .expect("validated position")
                            .to_string(),
                    ),
                    "ID" => table.push_str(cols[2]),
                    "REF" => table.push_str(&cols[3].to_ascii_uppercase()),
                    "ALT" => table.push_str(
                        &cols[4]
                            .split(',')
                            .map(|a| {
                                if a.starts_with('<') {
                                    a.to_owned()
                                } else {
                                    a.to_ascii_uppercase()
                                }
                            })
                            .collect::<Vec<_>>()
                            .join(","),
                    ),
                    "QUAL" => table.push_str(&crate::vcf::quality::display(cols[5])?),
                    "FILTER" => table.push_str(&filters),
                    "NSAMPLES" => table.push_str(&cols.len().saturating_sub(9).to_string()),
                    "HET" | "HOM-REF" | "HOM-VAR" | "NO-CALL" | "VAR" | "NCALLED" => {
                        let counts = summary.as_ref().expect("requested summary");
                        let value = match *field {
                            "HET" => counts[0],
                            "HOM-REF" => counts[1],
                            "HOM-VAR" => counts[2],
                            "NO-CALL" => counts[3],
                            "VAR" => counts[0] + counts[2],
                            "NCALLED" => cols.len().saturating_sub(9) - counts[3],
                            _ => unreachable!(),
                        };
                        table.push_str(&value.to_string());
                    }
                    "TYPE" => {
                        table.push_str(properties.as_ref().expect("requested properties").kind)
                    }
                    "EVENTLENGTH" => table.push_str(
                        &properties
                            .as_ref()
                            .expect("requested properties")
                            .event_length
                            .to_string(),
                    ),
                    "TRANSITION" => table.push_str(
                        &properties
                            .as_ref()
                            .expect("requested properties")
                            .transition
                            .to_string(),
                    ),
                    "MULTI-ALLELIC" => table.push_str(
                        if properties
                            .as_ref()
                            .expect("requested properties")
                            .multiallelic
                        {
                            "true"
                        } else {
                            "false"
                        },
                    ),
                    _ if field.ends_with('*') => {
                        table.push_str(&wildcard_value(&annotations, &field[..field.len() - 1])?);
                    }
                    _ => match annotations.get(*field) {
                        Some(value) => table.push_str(value),
                        None if error_missing => {
                            return Err(Failure::from(format!(
                                "Missing field {field} at {}:{}",
                                cols[0], cols[1]
                            )));
                        }
                        None => table.push_str("NA"),
                    },
                }
                if table.len() >= MAX_TABLE {
                    return Err("table exceeds supported 64 MiB output limit".into());
                }
            }
            if !genotype_fields.is_empty() && !samples.is_empty() {
                let mut first = fields.is_empty();
                for (_, column) in &samples {
                    let values = genotype_values(cols, *column, Some(&requested_genotype_fields))?;
                    for field in &genotype_fields {
                        if !first {
                            table.push('\t');
                        }
                        first = false;
                        match values.get(*field) {
                            Some(value) => table.push_str(value),
                            None if error_missing => {
                                return Err(format!(
                                    "Missing genotype field {field} at {}:{}",
                                    cols[0], cols[1]
                                )
                                .into());
                            }
                            None => table.push_str("NA"),
                        }
                        if table.len() >= MAX_TABLE {
                            return Err("table exceeds supported 64 MiB output limit".into());
                        }
                    }
                }
            }
            table.push('\n');
            if split_multi {
                split_row(
                    &mut table,
                    row_start,
                    cols[4],
                    &fields,
                    &genotype_fields,
                    allele_depth_start,
                )?;
            }
            if moltenize {
                molten_rows(
                    &mut table,
                    row_start,
                    record_id,
                    &fields,
                    &genotype_fields,
                    &samples,
                )?;
            }
            if let Some(stage) = stream.as_mut() {
                if table.len() > MAX_TABLE {
                    return Err("streamed record group exceeds 64 MiB".into());
                }
                stage.write(table.as_bytes())?;
                table.clear();
            }
            Ok(())
        },
    )?;
    if let Some(stage) = stream {
        return stage.finish_table(std::path::Path::new(output));
    }
    // Input/validation errors never truncate an existing destination. I/O write errors can.
    File::create(output)
        .and_then(|mut f| f.write_all(table.as_bytes()))
        .map_err(|e| Failure::from(format!("cannot write {output}: {e}")))
}

// Bound and replay the header so automatic selection uses the same validated stream.
struct DiscoveredFields {
    reader: Box<dyn BufRead>,
    sites: Vec<String>,
    genotypes: Vec<String>,
}

fn discover_fields(mut reader: Box<dyn BufRead>) -> Result<DiscoveredFields, Failure> {
    const MAX_HEADER: usize = 8 * 1024 * 1024;
    let mut prefix = Vec::new();
    let mut fields = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]
        .map(str::to_owned)
        .to_vec();
    let mut types = HashMap::new();
    let mut format_types = HashMap::new();
    let mut genotypes = Vec::new();
    loop {
        let mut line = Vec::new();
        let n = reader
            .by_ref()
            .take((MAX_HEADER - prefix.len() + 1) as u64)
            .read_until(b'\n', &mut line)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        if n == 0 {
            return Err("missing VCF header during automatic discovery".into());
        }
        if prefix.len() + n > MAX_HEADER {
            return Err("automatic VCF header exceeds 8 MiB limit".into());
        }
        let text = std::str::from_utf8(&line)
            .map_err(|_| Failure::malformed("non-UTF8 VCF header"))?
            .trim_end_matches(['\r', '\n']);
        if let Some(id) = info_header(text, &mut types)? {
            fields.push(id);
        }
        if let Some(id) = schema_header(text, "##FORMAT=", &mut format_types)? {
            if id == "GT" {
                genotypes.insert(0, id);
            } else {
                genotypes.push(id);
            }
        }
        let done = text.starts_with("#CHROM\t");
        if done {
            if text.split('\t').count() <= 9 {
                genotypes.clear();
            } else if genotypes.iter().any(|id| id == "GL")
                && !genotypes.iter().any(|id| id == "PL")
            {
                // HTSJDK repairs legacy GL headers by appending a PL definition.
                genotypes.push("PL".into());
            }
        }
        if !done && !text.starts_with("##") {
            return Err("missing or malformed VCF header".into());
        }
        prefix.extend_from_slice(&line);
        if done {
            break;
        }
    }
    Ok(DiscoveredFields {
        reader: Box::new(BufReader::new(Cursor::new(prefix).chain(reader))),
        sites: fields,
        genotypes,
    })
}

fn valid_key(key: &str) -> bool {
    !key.is_empty()
        && key
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}

// Parse only the INFO schema needed to distinguish bare flags from bare non-flags.
// Numbers and other values remain textual, matching the oracle's lazy decoding.
fn info_header(line: &str, types: &mut HashMap<String, bool>) -> Result<Option<String>, Failure> {
    schema_header(line, "##INFO=", types)
}

fn schema_header(
    line: &str,
    prefix: &str,
    types: &mut HashMap<String, bool>,
) -> Result<Option<String>, Failure> {
    let Some(body) = line.strip_prefix(prefix) else {
        return Ok(None);
    };
    let label = if prefix == "##INFO=" {
        "INFO"
    } else {
        "FORMAT"
    };
    let unsupported = || Failure::from(format!("unsupported or malformed {label} header"));
    let body = body
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .ok_or_else(unsupported)?;
    let (mut quoted, mut escaped, mut start) = (false, false, 0);
    let mut attributes = HashMap::new();
    for (i, ch) in body
        .char_indices()
        .chain(std::iter::once((body.len(), ',')))
    {
        if escaped {
            escaped = false;
            continue;
        }
        if quoted && ch == '\\' {
            escaped = true;
            continue;
        }
        if ch == '"' {
            quoted = !quoted;
        }
        if ch == ',' && !quoted {
            let (key, value) = body[start..i].split_once('=').ok_or_else(unsupported)?;
            if attributes.insert(key, value).is_some() {
                return Err(unsupported());
            }
            start = i + 1;
        }
    }
    if quoted || escaped {
        return Err(unsupported());
    }
    let id = *attributes.get("ID").ok_or_else(unsupported)?;
    let kind = *attributes.get("Type").ok_or_else(unsupported)?;
    let number = *attributes.get("Number").ok_or_else(unsupported)?;
    if !valid_key(id)
        || !attributes.contains_key("Description")
        || !matches!(kind, "Flag" | "Integer" | "Float" | "String" | "Character")
        || !(matches!(number, "." | "A" | "R" | "G") || number.parse::<u32>().is_ok())
        || (kind == "Flag" && (number != "0" || label == "FORMAT"))
        || types.len() >= 4096
    {
        return Err(unsupported());
    }
    if types.insert(id.to_owned(), kind == "Flag").is_some() {
        return Err(format!("duplicate {label} header definitions are unsupported").into());
    }
    Ok(Some(id.to_owned()))
}

fn info_values<'a>(
    info: &'a str,
    types: &HashMap<String, bool>,
) -> Result<HashMap<&'a str, &'a str>, Failure> {
    if info.bytes().any(|b| b.is_ascii_whitespace()) {
        return Err(Failure::malformed("whitespace in INFO field"));
    }
    let mut values = HashMap::new();
    if info == "." {
        return Ok(values);
    }
    for entry in info.split(';').filter(|s| !s.is_empty()) {
        let (key, value) = match entry.split_once('=') {
            Some((key, "0")) if types.get(key) == Some(&true) => continue,
            Some((key, "")) => (key, "."),
            Some(pair) => pair,
            None => (
                entry,
                if types.get(entry) == Some(&false) {
                    "."
                } else {
                    "true"
                },
            ),
        };
        if !valid_key(key) {
            return Err(Failure::from("unsupported INFO key syntax"));
        }
        values.insert(key, value);
    }
    Ok(values)
}

// Wildcard results are sorted scalar strings, unlike exact INFO list values.
fn wildcard_value(values: &HashMap<&str, &str>, prefix: &str) -> Result<String, Failure> {
    let mut matched = Vec::new();
    for (key, value) in values {
        if key.starts_with(prefix) {
            if matched.len() == 100_000 {
                return Err("INFO wildcard exceeds supported 100000 matching-key limit".into());
            }
            matched.push(if value.contains(',') {
                format!("[{}]", value.replace(',', ", "))
            } else {
                value.to_string()
            });
        }
    }
    matched.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    matched.dedup();
    Ok(if matched.is_empty() {
        "NA".into()
    } else {
        matched.join(",")
    })
}

// Match the command's observed runtime list-length rule, not VCF Number=A/R semantics.
fn split_row(
    table: &mut String,
    start: usize,
    alt: &str,
    fields: &[&str],
    genotype_fields: &[&str],
    allele_depth_start: Option<usize>,
) -> Result<(), Failure> {
    let row = table.split_off(start);
    let cells = row
        .strip_suffix('\n')
        .expect("completed row")
        .split('\t')
        .collect::<Vec<_>>();
    let alternatives = if alt == "." {
        Vec::new()
    } else {
        if alt.split(',').any(|a| a == ".") {
            return Err("mixed missing ALT alleles are unsupported for split output".into());
        }
        alt.split(',')
            .map(|a| {
                if a.starts_with('<') {
                    a.to_owned()
                } else {
                    a.to_ascii_uppercase()
                }
            })
            .collect::<Vec<_>>()
    };
    let fragments = cells
        .iter()
        .map(|cell| cell.split(',').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let is_allele_depth = |i: usize| {
        i >= fields.len()
            && allele_depth_start
                .is_some_and(|start| (i - fields.len()) % genotype_fields.len() >= start)
    };
    for (i, cell) in cells.iter().enumerate() {
        if is_allele_depth(i) && *cell != "NA" && fragments[i].len() != alternatives.len() + 1 {
            return Err("-ASGF AD requires one reference depth plus one depth per ALT".into());
        }
    }
    for (allele_index, alternative) in alternatives.iter().enumerate() {
        for (i, cell) in cells.iter().enumerate() {
            if i > 0 {
                table.push('\t');
            }
            let field = if i < fields.len() {
                fields[i]
            } else {
                genotype_fields[(i - fields.len()) % genotype_fields.len()]
            };
            let list = if i < fields.len() {
                !field.ends_with('*')
                    && !matches!(
                        field,
                        "CHROM" | "POS" | "ID" | "REF" | "ALT" | "FILTER" | "SAMPLE_NAME"
                    )
            } else {
                matches!(field, "AD" | "PL")
            };
            if is_allele_depth(i) {
                if *cell == "NA" {
                    table.push_str("NA");
                } else {
                    table.push_str(fragments[i][0]);
                    table.push(',');
                    table.push_str(fragments[i][allele_index + 1]);
                }
            } else if i < fields.len() && field == "ALT" {
                table.push_str(alternative);
            } else if list && cell.contains(',') && fragments[i].len() == alternatives.len() {
                table.push_str(fragments[i][allele_index]);
            } else {
                table.push_str(cell);
            }
            if table.len() >= MAX_TABLE {
                return Err("table exceeds supported 64 MiB output limit".into());
            }
        }
        table.push('\n');
    }
    Ok(())
}

fn molten_rows(
    table: &mut String,
    start: usize,
    record_id: i64,
    fields: &[&str],
    genotype_fields: &[&str],
    samples: &[(String, usize)],
) -> Result<(), Failure> {
    let rows = table.split_off(start);
    for row in rows.split_terminator('\n') {
        for (column, value) in row.split('\t').enumerate() {
            let (sample, field) = if column < fields.len() {
                ("site".to_owned(), fields[column])
            } else {
                let offset = column - fields.len();
                (
                    samples[offset / genotype_fields.len()].0.replace(' ', "_"),
                    genotype_fields[offset % genotype_fields.len()],
                )
            };
            table.push_str(&format!("{record_id}\t{sample}\t{field}\t{value}\n"));
            if table.len() > MAX_TABLE {
                return Err("table exceeds supported 64 MiB output limit".into());
            }
        }
    }
    Ok(())
}

fn summary_field(field: &str) -> bool {
    matches!(
        field,
        "HET" | "HOM-REF" | "HOM-VAR" | "NO-CALL" | "VAR" | "NSAMPLES" | "NCALLED"
    )
}

// HET, HOM_REF, HOM_VAR, NO_CALL. Mixed/unavailable calls contribute to none.
fn genotype_summary(cols: &[&str]) -> Result<[usize; 4], Failure> {
    let mut counts = [0; 4];
    if cols.len() > 9 && cols[8].split(':').filter(|key| *key == "GT").count() > 1 {
        return Err("duplicate GT fields are unsupported for summaries".into());
    }
    for column in 9..cols.len() {
        // Reuse decoding checks even when only aggregate values are requested.
        genotype_values(cols, column, None)?;
        if cols[8].split(':').next() != Some("GT") {
            continue;
        }
        let gt = cols[column].split(':').next().expect("sample value");
        let mut alleles = gt.split(['/', '|']).peekable();
        let first = *alleles.peek().expect("genotype value");
        let mut missing = 0;
        let mut called = 0;
        let mut heterozygous = false;
        let first_index = first.parse::<usize>().ok();
        for allele in alleles {
            if allele == "." {
                missing += 1;
            } else {
                called += 1;
                if allele.parse::<usize>().ok() != first_index {
                    heterozygous = true;
                }
            }
        }
        if called == 0 {
            counts[3] += 1;
        } else if missing == 0 {
            if heterozygous {
                counts[0] += 1;
            } else if first_index == Some(0) {
                counts[1] += 1;
            } else {
                counts[2] += 1;
            }
        }
    }
    Ok(counts)
}
