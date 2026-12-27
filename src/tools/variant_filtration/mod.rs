//! VariantFiltration: name the filters that sites and genotypes fail.
mod expression;
mod genotype;

use crate::{
    Failure,
    options::{boolean, once},
    vcf::{
        self, attributes,
        canonical::Canonical,
        scan::{VcfEvent, visit_vcf},
        stage::{Lines, Stage},
    },
};
use expression::Expression;
use std::{
    collections::{BTreeSet, HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};

const LIMIT: usize = 64 * 1024 * 1024;
const STREAM_LIMIT: usize = 8 * 1024 * 1024;

struct Options {
    input: PathBuf,
    output: PathBuf,
    /// The site filters: name and expression.
    filters: Vec<(String, Expression)>,
    genotype: genotype::Filters,
    /// `--invalidate-previous-filters`
    invalidate: bool,
    /// `--missing-values-evaluate-as-failing`
    missing_fails: bool,
    /// `--invert-filter-expression`
    invert: bool,
    stream: bool,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut stream) = (None, None, None);
        let (mut index, mut provenance) = (None, None);
        let (mut invalidate, mut missing_fails, mut invert) = (None, None, None);
        let (mut expressions, mut names) = (Vec::new(), Vec::new());
        let mut genotype = genotype::Filters::default();
        let mut genotype_invert = None;
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            let value = args.get(i + 1).map(String::as_str);
            i += 2;
            let policy = match key {
                "--invalidate-previous-filters" => Some(&mut invalidate),
                "--missing-values-evaluate-as-failing" => Some(&mut missing_fails),
                "--invert-filter-expression" => Some(&mut invert),
                _ => None,
            };
            if let Some(slot) = policy {
                // The value may be left out.
                if !matches!(value, Some("true" | "false")) {
                    i -= 1;
                }
                once(
                    slot,
                    value != Some("false"),
                    "duplicate filter policy option",
                )?;
                continue;
            }
            let missing = match key {
                "--rust-stream-output" => "stream output requires true/false",
                "--genotype-filter-expression"
                | "--genotype-filter-name"
                | "--invert-genotype-filter-expression" => "missing genotype filter argument",
                "-V"
                | "--variant"
                | "-O"
                | "--output"
                | "-filter"
                | "--filter-expression"
                | "--filter-name"
                | "-OVI"
                | "--create-output-variant-index"
                | "--add-output-vcf-command-line" => "missing argument",
                _ => {
                    return Err(Failure::cli(format!(
                        "unsupported VariantFiltration option: {key}"
                    )));
                }
            };
            let value = value.ok_or_else(|| Failure::cli(missing))?;
            match key {
                "-V" | "--variant" => once(&mut input, PathBuf::from(value), "duplicate path")?,
                "-O" | "--output" => once(&mut output, PathBuf::from(value), "duplicate path")?,
                "-filter" | "--filter-expression" => expressions.push(Expression::parse(value)?),
                "--filter-name" => names.push(filter_name(value)?),
                "--genotype-filter-expression" => genotype.expressions.push(value.to_owned()),
                "--genotype-filter-name" => genotype.names.push(value.to_owned()),
                "--invert-genotype-filter-expression" => {
                    if genotype_invert.is_some() {
                        return Err(Failure::cli("duplicate genotype inversion"));
                    }
                    genotype_invert = Some(strict_boolean(value, "expected boolean")?);
                }
                "--rust-stream-output" => {
                    let flag = strict_boolean(value, missing)?;
                    once(&mut stream, flag, "duplicate stream output option")?;
                }
                "--add-output-vcf-command-line" => {
                    once(&mut provenance, boolean(value)?, "duplicate boolean option")?;
                }
                _ => once(&mut index, boolean(value)?, "duplicate boolean option")?,
            }
            if expressions.len() > 128 || names.len() > 128 {
                return Err(Failure::from("at most 128 filters are supported"));
            }
        }
        genotype.invert = genotype_invert.unwrap_or(false);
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
        if genotype_invert.is_some() && genotype.expressions.is_empty() {
            return Err(Failure::cli(
                "genotype inversion requires genotype expressions",
            ));
        }
        if genotype.names.iter().any(|n| names.contains(n)) {
            return Err("site and genotype filter names must differ".into());
        }
        let policies = [invalidate, missing_fails, invert, genotype_invert];
        if stream == Some(true)
            && (!expressions.is_empty()
                || policies.iter().any(Option::is_some)
                || !genotype.compares_only_numbers())
        {
            return Err(Failure::cli(
                "streamed filtration supports only existing DP/GQ genotype comparisons with default policies",
            ));
        }
        Ok(Self {
            input: input.ok_or_else(|| Failure::cli("missing -V"))?,
            output: output.ok_or_else(|| Failure::cli("missing -O"))?,
            filters: names.into_iter().zip(expressions).collect(),
            genotype,
            invalidate: invalidate.unwrap_or(false),
            missing_fails: missing_fails.unwrap_or(false),
            invert: invert.unwrap_or(false),
            stream: stream.unwrap_or(false),
        })
    }
}

fn strict_boolean(value: &str, error: &str) -> Result<bool, Failure> {
    match value {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(Failure::cli(error)),
    }
}

fn filter_name(value: &str) -> Result<String, Failure> {
    if value.is_empty()
        || value.len() > 128
        || matches!(value, "PASS" | ".")
        || !value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
    {
        return Err(Failure::from(
            "filter name must be a nonreserved ASCII identifier (at most 128 bytes)",
        ));
    }
    Ok(value.to_owned())
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    vcf::output::validate(&options.input, &options.output)?;
    let mut stage = options
        .stream
        .then(|| Stage::new(&options.output))
        .transpose()?;
    let mut prepared = if options.stream {
        let mut prepared = vcf::input::prepare_stream_scan(&options.input, false)?;
        prepared.reader = Box::new(Lines::new(prepared.reader));
        prepared
    } else {
        vcf::input::prepare(&options.input, false, false)?
    };
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut result = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    let mut filtration = Filtration::new(&options);
    visit_vcf(reader, None, None, |event| {
        let flush = !matches!(event, VcfEvent::Metadata(_));
        match event {
            VcfEvent::Metadata(line) => {
                let line = filtration.canonical.metadata(line);
                if filtration.metadata(&line)? {
                    result.push_str(&line);
                    result.push('\n');
                }
            }
            VcfEvent::Header(cols) => filtration.header(cols, &mut result)?,
            VcfEvent::Record(cols) => {
                result.push_str(&filtration.record(cols)?);
                result.push('\n');
            }
        }
        if let Some(stage) = &mut stage {
            if result.len() > STREAM_LIMIT {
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
    match stage {
        Some(stage) => stage.finish(&options.input, &options.output),
        None => vcf::output::publish(&options.output, &result),
    }
}

/// What the header has declared so far.
struct Filtration<'a> {
    options: &'a Options,
    /// `Number` and `Type` of each INFO field.
    info: HashMap<String, (Option<String>, Option<String>)>,
    filters: HashSet<String>,
    /// FORMAT fields, with genotype filters only.
    format: HashSet<String>,
    canonical: Canonical,
}

impl<'a> Filtration<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            options,
            info: HashMap::new(),
            filters: HashSet::new(),
            format: HashSet::new(),
            canonical: Canonical::default(),
        }
    }

    fn filters_genotypes(&self) -> bool {
        !self.options.genotype.expressions.is_empty()
    }

    /// Note a declaration. Return whether the line stays in the header.
    fn metadata(&mut self, line: &str) -> Result<bool, Failure> {
        if let Some(body) = line.strip_prefix("##INFO=<") {
            let mut a = parse_attributes(body)?;
            let id = a
                .remove("ID")
                .ok_or_else(|| Failure::from("INFO header missing ID"))?;
            let kind = (a.remove("Number"), a.remove("Type"));
            if self.info.insert(id, kind).is_some() {
                return Err(Failure::from("duplicate INFO declarations are unsupported"));
            }
        } else if let Some(body) = line.strip_prefix("##FILTER=<") {
            let id = parse_attributes(body)?
                .remove("ID")
                .ok_or_else(|| Failure::from("FILTER header missing ID"))?;
            if self.options.filters.iter().any(|(name, _)| *name == id)
                || self.options.genotype.names.contains(&id)
                || !self.filters.insert(id)
            {
                return Err(Failure::from(
                    "duplicate or colliding FILTER definitions are unsupported",
                ));
            }
        } else if self.filters_genotypes()
            && let Some(body) = line.strip_prefix("##FORMAT=<")
        {
            // The FT declaration is written anew.
            return Ok(self.format_declaration(&parse_attributes(body)?)? != "FT");
        }
        Ok(true)
    }

    fn format_declaration<'b>(
        &mut self,
        attributes: &'b HashMap<String, String>,
    ) -> Result<&'b str, Failure> {
        let get = |key: &str| attributes.get(key).map(String::as_str);
        let id = get("ID").unwrap_or("");
        if !self.format.insert(id.to_owned()) {
            return Err("duplicate genotype FORMAT declaration".into());
        }
        let (kind, number) = match id {
            "GT" | "FT" => ("String", "1"),
            "AD" => ("Integer", "R"),
            "PL" => ("Integer", "G"),
            "DP" | "GQ" => ("Integer", "1"),
            _ => return Err("genotype filter schema supports GT/AD/DP/FT/GQ/PL only".into()),
        };
        let any_number = id == "FT" && get("Number") == Some(".");
        if get("Type") != Some(kind) || (get("Number") != Some(number) && !any_number) {
            return Err("invalid genotype FORMAT schema".into());
        }
        Ok(id)
    }

    /// Complete the header in `text`, which holds the metadata lines so far.
    fn header(&self, cols: &[&str], text: &mut String) -> Result<(), Failure> {
        if self.options.stream && !(10..=137).contains(&cols.len()) {
            return Err("streamed genotype filtration requires 1-128 samples".into());
        }
        vcf::output::samples(cols)?;
        if self.filters_genotypes() && !self.declared("DP", &["Integer"]) {
            return Err("genotype fallback INFO/DP requires Number=1 Type=Integer".into());
        }
        let note = if self.options.invert {
            "Inverse of: "
        } else {
            ""
        };
        for (name, expr) in &self.options.filters {
            if expr.field != "QUAL" && !self.declared(&expr.field, &["Float", "Integer"]) {
                return Err(Failure::from(
                    "filtered INFO must declare Number=1, Type=Float or Integer",
                ));
            }
            text.push_str(&format!(
                "##FILTER=<ID={name},Description=\"{note}{}\">\n",
                expr.source
            ));
        }
        if self.filters_genotypes() {
            text.push_str(
                "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n",
            );
            let genotype = &self.options.genotype;
            for (e, n) in genotype.expressions.iter().zip(&genotype.names) {
                text.push_str(&format!("##FILTER=<ID={n},Description=\"{e}\">\n"));
            }
        }
        text.push_str(&cols.join("\t"));
        text.push('\n');
        vcf::output::order_metadata(text);
        Ok(())
    }

    /// Whether an INFO field is a single value of one of `kinds`.
    /// GATK treats a field without a declaration as missing, so that is fine too.
    fn declared(&self, field: &str, kinds: &[&str]) -> bool {
        self.info.get(field).is_none_or(|(number, kind)| {
            number.as_deref() == Some("1")
                && kind.as_deref().is_some_and(|kind| kinds.contains(&kind))
        })
    }

    fn record(&self, cols: &[&str]) -> Result<String, Failure> {
        let present = |field: &str| {
            cols[7]
                .split(';')
                .any(|item| item.split('=').next() == Some(field))
        };
        if self.filters_genotypes() {
            if cols.len() < 10 || cols[8].split(':').any(|k| !self.format.contains(k)) {
                return Err("genotype record FORMAT requires declarations".into());
            }
            if present("DP") && !self.info.contains_key("DP") {
                return Err("genotype fallback INFO/DP requires declaration".into());
            }
        }
        let mut tags = self.previous_filters(cols[6])?;
        for (name, expr) in &self.options.filters {
            if expr.field != "QUAL" && !self.info.contains_key(&expr.field) && present(&expr.field)
            {
                return Err(Failure::from(
                    "filtered annotation is present without a declaration",
                ));
            }
            if expr.matches(cols, self.options.missing_fails)? != self.options.invert {
                tags.insert(name);
            }
        }
        let filter = if !tags.is_empty() {
            tags.into_iter().collect::<Vec<_>>().join(";")
        } else if self.options.invalidate {
            ".".into()
        } else {
            "PASS".into()
        };
        let mut row = cols.to_vec();
        row[6] = ".";
        let row = self.canonical.record(&row)?;
        let mut row: Vec<&str> = row.iter().map(|c| &**c).collect();
        row[6] = &filter;
        if self.filters_genotypes() {
            self.options
                .genotype
                .record(&row, self.options.missing_fails)
        } else {
            Ok(row.join("\t"))
        }
    }

    /// The filters of the input record that stay.
    fn previous_filters<'b>(&self, filter: &'b str) -> Result<BTreeSet<&'b str>, Failure>
    where
        'a: 'b,
    {
        let mut tags = BTreeSet::new();
        if !matches!(filter, "." | "PASS") {
            for tag in filter.split(';') {
                if !self.filters.contains(tag) || matches!(tag, "PASS" | ".") {
                    return Err(Failure::from("undeclared or invalid input FILTER tag"));
                }
                if !self.options.invalidate {
                    tags.insert(tag);
                }
            }
        }
        Ok(tags)
    }
}

/// The attributes of a header line after its `<`.
fn parse_attributes(line: &str) -> Result<HashMap<String, String>, Failure> {
    let body = line
        .strip_suffix('>')
        .ok_or_else(|| Failure::from("invalid annotation header"))?;
    let parts =
        attributes::split(body).ok_or_else(|| Failure::from("unterminated annotation header"))?;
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
