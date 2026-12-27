//! Independently authored bounded hard filters, not a general JEXL interpreter.
mod genotype;

use crate::{
    Failure,
    vcf::scan::{VcfEvent, visit_vcf},
};
use std::{
    collections::{BTreeSet, HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
const LIMIT: usize = 64 * 1024 * 1024;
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
struct Expression {
    field: String,
    operator: String,
    threshold: f64,
    source: String,
}
impl Expression {
    fn parse(source: &str) -> Result<Self, Failure> {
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
    fn matches(&self, cols: &[&str], missing_fails: bool) -> Result<bool, Failure> {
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
// Split only unquoted commas, retaining quoted descriptions with escaped quotes.
fn attributes(line: &str, prefix: &str) -> Result<HashMap<String, String>, Failure> {
    let body = line
        .strip_prefix(prefix)
        .and_then(|x| x.strip_suffix('>'))
        .ok_or_else(|| Failure::from("invalid annotation header"))?;
    let (mut quoted, mut escaped, mut start) = (false, false, 0);
    let mut parts = Vec::new();
    for (i, c) in body.char_indices() {
        if escaped {
            escaped = false;
            continue;
        }
        if quoted && c == '\\' {
            escaped = true;
            continue;
        }
        if c == '"' {
            quoted = !quoted;
        }
        if c == ',' && !quoted {
            parts.push(&body[start..i]);
            start = i + 1;
        }
    }
    if quoted || escaped {
        return Err(Failure::from("unterminated annotation header"));
    }
    parts.push(&body[start..]);
    let mut result = HashMap::new();
    for part in parts {
        let (key, value) = part
            .split_once('=')
            .ok_or_else(|| Failure::from("invalid header attribute"))?;
        if result.insert(key.to_owned(), value.to_owned()).is_some() {
            return Err(Failure::from("duplicate header attribute"));
        }
    }
    Ok(result)
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let (mut index, mut provenance) = (None, None);
    let (mut invalidate, mut missing_fails, mut invert) = (None, None, None);
    let (mut expressions, mut names) = (Vec::new(), Vec::new());
    let mut genotype = genotype::Filters {
        expressions: Vec::new(),
        names: Vec::new(),
        invert: false,
    };
    let mut genotype_invert_seen = false;
    let mut stream_output = None;
    let mut i = 0;
    while i < args.len() {
        let key = &args[i];
        i += 1;
        if key == "--rust-stream-output" {
            let value = match args.get(i).map(String::as_str) {
                Some("true") => true,
                Some("false") => false,
                _ => return Err(Failure::cli("stream output requires true/false")),
            };
            i += 1;
            if stream_output.replace(value).is_some() {
                return Err(Failure::cli("duplicate stream output option"));
            }
            continue;
        }
        if matches!(
            key.as_str(),
            "--genotype-filter-expression"
                | "--genotype-filter-name"
                | "--invert-genotype-filter-expression"
        ) {
            let v = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing genotype filter argument"))?;
            i += 1;
            match key.as_str() {
                "--genotype-filter-expression" => genotype.expressions.push(v.clone()),
                "--genotype-filter-name" => genotype.names.push(v.clone()),
                _ => {
                    if genotype_invert_seen {
                        return Err(Failure::cli("duplicate genotype inversion"));
                    }
                    genotype_invert_seen = true;
                    genotype.invert = match v.as_str() {
                        "true" => true,
                        "false" => false,
                        _ => return Err(Failure::cli("expected boolean")),
                    };
                }
            }
            continue;
        }
        if matches!(
            key.as_str(),
            "--invalidate-previous-filters"
                | "--missing-values-evaluate-as-failing"
                | "--invert-filter-expression"
        ) {
            let flag = match args.get(i).map(String::as_str) {
                Some("true") => {
                    i += 1;
                    true
                }
                Some("false") => {
                    i += 1;
                    false
                }
                _ => true,
            };
            let slot = match key.as_str() {
                "--invalidate-previous-filters" => &mut invalidate,
                "--missing-values-evaluate-as-failing" => &mut missing_fails,
                _ => &mut invert,
            };
            if slot.replace(flag).is_some() {
                return Err(Failure::cli("duplicate filter policy option"));
            }
            continue;
        }
        if !matches!(
            key.as_str(),
            "-V" | "--variant"
                | "-O"
                | "--output"
                | "-filter"
                | "--filter-expression"
                | "--filter-name"
                | "-OVI"
                | "--create-output-variant-index"
                | "--add-output-vcf-command-line"
        ) {
            return Err(Failure::cli(format!(
                "unsupported VariantFiltration option: {key}"
            )));
        }
        let value = args
            .get(i)
            .ok_or_else(|| Failure::cli("missing argument"))?;
        i += 1;
        match key.as_str() {
            "-V" | "--variant" | "-O" | "--output" => {
                let slot = if matches!(key.as_str(), "-V" | "--variant") {
                    &mut input
                } else {
                    &mut output
                };
                if slot.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate path"));
                }
            }
            "-filter" | "--filter-expression" => expressions.push(Expression::parse(value)?),
            "--filter-name" => {
                if value.is_empty()
                    || value.len() > 128
                    || matches!(value.as_str(), "PASS" | ".")
                    || !value
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                {
                    return Err(Failure::from(
                        "filter name must be a nonreserved ASCII identifier (at most 128 bytes)",
                    ));
                }
                names.push(value.clone());
            }
            _ => {
                let flag = match value.to_ascii_lowercase().as_str() {
                    "false" => false,
                    "true" => true,
                    _ => return Err(Failure::cli("expected boolean")),
                };
                let slot = if key == "--add-output-vcf-command-line" {
                    &mut provenance
                } else {
                    &mut index
                };
                if slot.replace(flag).is_some() {
                    return Err(Failure::cli("duplicate boolean option"));
                }
            }
        }
        if expressions.len() > 128 || names.len() > 128 {
            return Err(Failure::from("at most 128 filters are supported"));
        }
    }
    genotype.validate()?;
    if (expressions.is_empty() && genotype.expressions.is_empty())
        || expressions.len() != names.len()
    {
        return Err(Failure::from(
            "provide equally many filter expressions and names (at least one)",
        ));
    }
    if names.iter().collect::<HashSet<_>>().len() != names.len() {
        return Err(Failure::from("duplicate filter names are unsupported"));
    }
    if index != Some(false) || provenance != Some(false) {
        return Err(Failure::cli(
            "this slice requires -OVI false --add-output-vcf-command-line false",
        ));
    }
    if genotype_invert_seen && genotype.expressions.is_empty() {
        return Err(Failure::cli(
            "genotype inversion requires genotype expressions",
        ));
    }
    if genotype.names.iter().any(|n| names.contains(n)) {
        return Err("site and genotype filter names must differ".into());
    }
    if stream_output == Some(true)
        && (genotype.expressions.is_empty()
            || !expressions.is_empty()
            || invalidate.is_some()
            || missing_fails.is_some()
            || invert.is_some()
            || genotype_invert_seen
            || genotype
                .expressions
                .iter()
                .any(|e| !matches!(e.split_ascii_whitespace().next(), Some("DP" | "GQ"))))
    {
        return Err(Failure::cli(
            "streamed filtration supports only existing DP/GQ genotype comparisons with default policies",
        ));
    }
    let input = input.ok_or_else(|| Failure::cli("missing -V"))?;
    let output = output.ok_or_else(|| Failure::cli("missing -O"))?;
    crate::vcf::output::validate(&input, &output)?;
    let mut stream = if stream_output == Some(true) {
        Some(crate::vcf::stage::Stage::new(&output)?)
    } else {
        None
    };
    let mut prepared = if stream.is_some() {
        crate::vcf::input::prepare_stream_scan(&input, false)?
    } else {
        crate::vcf::input::prepare(&input, false, false)?
    };
    if stream.is_some() {
        prepared.reader = Box::new(crate::vcf::stage::Lines::new(prepared.reader));
    }
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut result = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let (mut schema, mut filters) = (HashMap::new(), HashSet::new());
    let mut genotype_definitions = HashSet::new();
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    visit_vcf(reader, None, None, |event| {
        let flush = !matches!(event, VcfEvent::Metadata(_));
        match event {
            VcfEvent::Metadata(line) => {
                if line.starts_with("##INFO=<") {
                    let a = attributes(line, "##INFO=<")?;
                    let id = a
                        .get("ID")
                        .ok_or_else(|| Failure::from("INFO header missing ID"))?;
                    if schema
                        .insert(
                            id.clone(),
                            (a.get("Number").cloned(), a.get("Type").cloned()),
                        )
                        .is_some()
                    {
                        return Err(Failure::from("duplicate INFO declarations are unsupported"));
                    }
                }
                if line.starts_with("##FILTER=<") {
                    let a = attributes(line, "##FILTER=<")?;
                    let id = a
                        .get("ID")
                        .ok_or_else(|| Failure::from("FILTER header missing ID"))?;
                    if names.contains(id)
                        || genotype.names.contains(id)
                        || !filters.insert(id.clone())
                    {
                        return Err(Failure::from(
                            "duplicate or colliding FILTER definitions are unsupported",
                        ));
                    }
                }
                if !genotype.expressions.is_empty() && line.starts_with("##FORMAT=<") {
                    let a = attributes(line, "##FORMAT=<")?;
                    let id = a.get("ID").map(String::as_str).unwrap_or("");
                    if !genotype_definitions.insert(id.to_owned()) {
                        return Err("duplicate genotype FORMAT declaration".into());
                    }
                    let (kind, number) = match id {
                        "GT" | "FT" => ("String", "1"),
                        "AD" => ("Integer", "R"),
                        "PL" => ("Integer", "G"),
                        "DP" | "GQ" => ("Integer", "1"),
                        _ => {
                            return Err(
                                "genotype filter schema supports GT/AD/DP/FT/GQ/PL only".into()
                            );
                        }
                    };
                    if a.get("Type").map(String::as_str) != Some(kind)
                        || (a.get("Number").map(String::as_str) != Some(number)
                            && !(id == "FT" && a.get("Number").map(String::as_str) == Some(".")))
                    {
                        return Err("invalid genotype FORMAT schema".into());
                    }
                    if id == "FT" {
                        return Ok(());
                    }
                }
                result.push_str(line);
                result.push('\n');
            }
            VcfEvent::Header(cols) => {
                if stream.is_some() && !(10..=137).contains(&cols.len()) {
                    return Err("streamed genotype filtration requires 1-128 samples".into());
                }
                crate::vcf::output::samples(cols)?;
                if !genotype.expressions.is_empty()
                    && let Some((number, kind)) = schema.get("DP")
                    && (number.as_deref() != Some("1") || kind.as_deref() != Some("Integer"))
                {
                    return Err("genotype fallback INFO/DP requires Number=1 Type=Integer".into());
                }
                for (name, expr) in names.iter().zip(&expressions) {
                    if expr.field != "QUAL" {
                        // Absent declarations/attributes are treated as missing by the oracle.
                        if let Some((number, kind)) = schema.get(&expr.field)
                            && (number.as_deref() != Some("1")
                                || !matches!(kind.as_deref(), Some("Float" | "Integer")))
                        {
                            return Err(Failure::from(
                                "filtered INFO must declare Number=1, Type=Float or Integer",
                            ));
                        }
                    }
                    result.push_str(&format!(
                        "##FILTER=<ID={name},Description=\"{}\">\n",
                        format_args!(
                            "{}{}",
                            if invert.unwrap_or(false) {
                                "Inverse of: "
                            } else {
                                ""
                            },
                            expr.source
                        )
                    ));
                }
                if !genotype.expressions.is_empty() {
                    result.push_str("##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n");
                    for (e, n) in genotype.expressions.iter().zip(&genotype.names) {
                        result.push_str(&format!("##FILTER=<ID={n},Description=\"{e}\">\n"));
                    }
                }
                result.push_str(&cols.join("\t"));
                result.push('\n');
                crate::vcf::output::order_metadata(&mut result);
            }
            VcfEvent::Record(cols) => {
                if !genotype.expressions.is_empty()
                    && (cols.len() < 10
                        || cols[8]
                            .split(':')
                            .any(|k| !genotype_definitions.contains(k)))
                {
                    return Err("genotype record FORMAT requires declarations".into());
                }
                if !genotype.expressions.is_empty()
                    && cols[7]
                        .split(';')
                        .any(|x| x == "DP" || x.starts_with("DP="))
                    && !schema.contains_key("DP")
                {
                    return Err("genotype fallback INFO/DP requires declaration".into());
                }
                let mut tags = BTreeSet::new();
                if !matches!(cols[6], "." | "PASS") {
                    for tag in cols[6].split(';') {
                        if !filters.contains(tag) || matches!(tag, "PASS" | ".") {
                            return Err(Failure::from("undeclared or invalid input FILTER tag"));
                        }
                        if !invalidate.unwrap_or(false) {
                            tags.insert(tag.to_owned());
                        }
                    }
                }
                for (name, expr) in names.iter().zip(&expressions) {
                    if expr.field != "QUAL"
                        && !schema.contains_key(&expr.field)
                        && cols[7]
                            .split(';')
                            .any(|item| item.split('=').next() == Some(expr.field.as_str()))
                    {
                        return Err(Failure::from(
                            "filtered annotation is present without a declaration",
                        ));
                    }
                    if expr.matches(cols, missing_fails.unwrap_or(false))?
                        != invert.unwrap_or(false)
                    {
                        tags.insert(name.clone());
                    }
                }
                let filter = if tags.is_empty() {
                    if invalidate.unwrap_or(false) {
                        ".".into()
                    } else {
                        "PASS".into()
                    }
                } else {
                    tags.into_iter().collect::<Vec<_>>().join(";")
                };
                let mut row = cols.to_vec();
                row[6] = &filter;
                if genotype.expressions.is_empty() {
                    result.push_str(&row.join("\t"));
                } else {
                    result.push_str(&genotype.record(&row, missing_fails.unwrap_or(false))?);
                }
                result.push('\n');
            }
        }
        if let Some(stage) = stream.as_mut() {
            if result.len() > 8 * 1024 * 1024 {
                return Err("stream filtration header/record exceeds 8 MiB".into());
            }
            if flush {
                stage.write(result.as_bytes())?;
                result.clear();
            }
        } else if result.len() > LIMIT {
            return Err(Failure::from("filtered VCF exceeds 64 MiB output limit"));
        }
        Ok(())
    })?;
    if let Some(stage) = stream {
        return stage.finish(&input, &output);
    }
    crate::vcf::output::publish(&output, &result)
}
