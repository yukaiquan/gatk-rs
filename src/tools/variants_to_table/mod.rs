//! VariantsToTable: standard fields, INFO and genotype fields as tab-separated text.
mod rows;
mod schema;

use crate::{
    Failure,
    interval::IntervalSet,
    options::{IntervalOptions, once},
    vcf::{
        self,
        genotype::{Plain, genotype_values},
        properties::Properties,
        scan::{VcfEvent, visit_vcf},
        stage::{Lines, MAX_SAMPLES, Stage},
    },
};
use gatk_rust::calling::files;
use std::{
    collections::{HashMap, HashSet},
    io::{BufWriter, Write},
    path::Path,
};

/// Of a header or the rows of a record, with `--rust-stream-output true`.
const MAX_STREAMED: usize = 64 * 1024 * 1024;
const MAX_STREAMED_HEADER: usize = 8 * 1024 * 1024;

struct Options {
    input: String,
    output: String,
    fields: Vec<String>,
    genotype_fields: Vec<String>,
    /// Where the `-ASGF` fields start in `genotype_fields`.
    allele_depth_start: Option<usize>,
    show_filtered: bool,
    error_missing: bool,
    split_multi: bool,
    moltenize: bool,
    stream: bool,
    region: Option<IntervalSet>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output) = (None, None);
        let (mut fields, mut genotype_fields) = (Vec::new(), Vec::new());
        let mut allele_depth_fields = Vec::new();
        let (mut show_filtered, mut error_missing) = (false, false);
        let (mut split_multi, mut moltenize, mut stream) = (false, false, false);
        // Options for a VCF output, which a table is not: GATK takes them and
        // writes the same table.
        let mut no_effect = false;
        let mut intervals = IntervalOptions::default();
        let mut i = 0;
        while i < args.len() {
            if intervals.take(args, &mut i)? {
                continue;
            }
            let option = args[i].as_str();
            i += 1;
            let flag = match option {
                "--rust-stream-output" => Some(&mut stream),
                "--show-filtered" | "-raw" => Some(&mut show_filtered),
                "--split-multi-allelic" | "-SMA" => Some(&mut split_multi),
                "--moltenize" | "-moltenize" => Some(&mut moltenize),
                "--error-if-missing-data" | "-EMD" => Some(&mut error_missing),
                "-OVI"
                | "--create-output-variant-index"
                | "-OVM"
                | "--create-output-variant-md5"
                | "--add-output-vcf-command-line"
                | "--sites-only-vcf-output" => Some(&mut no_effect),
                _ => None,
            };
            if let Some(flag) = flag {
                let value = args
                    .get(i)
                    .filter(|v| matches!(v.as_str(), "true" | "false"));
                *flag = value.is_none_or(|v| v == "true");
                i += usize::from(value.is_some());
                continue;
            }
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
                    | "-R"
                    | "--reference"
            ) {
                return Err(Failure::cli(format!(
                    "unsupported VariantsToTable argument: {option}"
                )));
            }
            let value = args
                .get(i)
                .filter(|v| !v.starts_with('-'))
                .ok_or_else(|| Failure::cli(format!("missing value for {option}")))?
                .clone();
            i += 1;
            let duplicate = format!("duplicate argument: {option}");
            match option {
                "-V" | "--variant" => once(&mut input, value, &duplicate)?,
                "-O" | "--output" => once(&mut output, value, &duplicate)?,
                // GATK opens the reference, but the table does not show it.
                "-R" | "--reference" => {
                    if !Path::new(&value).is_file() {
                        return Err(Failure::cli(format!("reference not found: {value}")));
                    }
                }
                "-ASGF" | "--asGenotypeFieldsToTake" => {
                    if value != "AD" {
                        return Err(Failure::cli(
                            "allele-specific genotype export currently supports AD only",
                        ));
                    }
                    allele_depth_fields.push(value);
                }
                "-GF" | "--genotype-fields" => {
                    if !schema::valid_key(&value) {
                        return Err(Failure::cli(format!("unsupported genotype field: {value}")));
                    }
                    genotype_fields.push(value);
                }
                _ => {
                    let key = value.strip_suffix('*');
                    if !(schema::valid_key(&value)
                        || key.is_some_and(|k| k.is_empty() || schema::valid_key(k)))
                    {
                        return Err(Failure::cli(format!("unsupported table field: {value}")));
                    }
                    fields.push(value);
                }
            }
        }
        let input =
            input.ok_or_else(|| Failure::cli("missing required argument: --variant / -V"))?;
        let output =
            output.ok_or_else(|| Failure::cli("missing required argument: --output / -O"))?;
        if stream && Path::new(&output).extension().is_none_or(|e| e != "tsv") {
            return Err(Failure::cli(
                "streamed table requires a new plain .tsv destination",
            ));
        }
        if !allele_depth_fields.is_empty() && (!split_multi || moltenize) {
            return Err(Failure::cli(
                "-ASGF AD requires --split-multi-allelic true and does not support moltenize",
            ));
        }
        let allele_depth_start = (!allele_depth_fields.is_empty()).then_some(genotype_fields.len());
        genotype_fields.extend(allele_depth_fields);
        Ok(Self {
            input,
            output,
            fields,
            genotype_fields,
            allele_depth_start,
            show_filtered,
            error_missing,
            split_multi,
            moltenize,
            stream,
            region: intervals.finish(),
        })
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let mut options = Options::parse(args)?;
    let output = Path::new(&options.output).to_owned();
    let mut stage = options.stream.then(|| Stage::new(&output)).transpose()?;
    let input = Path::new(&options.input);
    let mut prepared = if options.stream {
        let mut prepared = vcf::input::prepare_stream_scan(input, options.region.is_some())?;
        prepared.reader = Box::new(Lines::new(prepared.reader));
        prepared
    } else {
        vcf::input::prepare(input, options.region.is_some(), false)?
    };
    if options.fields.is_empty() && options.genotype_fields.is_empty() {
        let discovered = schema::discover_fields(prepared.reader)?;
        prepared.reader = discovered.reader;
        options.fields = discovered.sites;
        options.genotype_fields = discovered.genotypes;
    }
    if options.stream && options.fields.len() + options.genotype_fields.len() > 1024 {
        return Err(
            "streamed table supports at most 1024 requested columns/fields before sample expansion"
                .into(),
        );
    }
    let mut table = Table::new(&options);
    // A file of this name stays as it is if the input turns out to be wrong.
    let mut file = match options.stream {
        true => None,
        false => {
            let (output, file) = files::Output::replacing(&output)?;
            Some((output, BufWriter::with_capacity(1 << 16, file)))
        }
    };
    visit_vcf(
        prepared.reader,
        options.region.as_ref(),
        prepared.plain_counts.as_ref(),
        |event| {
            match event {
                VcfEvent::Metadata(line) => table.metadata(line)?,
                VcfEvent::Header(cols) => table.header(cols)?,
                VcfEvent::Record(cols) => table.record(cols)?,
            }
            if let Some(stage) = &mut stage {
                if table.text.len() > MAX_STREAMED {
                    return Err("streamed record group exceeds 64 MiB".into());
                }
                stage.write(table.text.as_bytes())?;
            } else if let Some((output, file)) = &mut file {
                output.named(file.write_all(table.text.as_bytes()))?;
            }
            table.text.clear();
            Ok(())
        },
    )?;
    if let Some(stage) = stage {
        return stage.finish(&output);
    }
    if let Some((output, mut file)) = file {
        output.named(file.flush())?;
        output.publish()?;
    }
    Ok(())
}

/// The table under construction. `text` holds what came of the current line.
struct Table<'a> {
    options: &'a Options,
    text: String,
    /// `genotype_fields` without duplicates: what to decode of a genotype.
    requested: HashSet<&'a str>,
    wants_sample_name: bool,
    info_types: HashMap<String, bool>,
    header_bytes: usize,
    /// Name and column of each sample, by name; empty without genotype fields.
    samples: Vec<(String, usize)>,
    first_sample: Option<String>,
    record_id: i64,
}

/// Values of a record that several fields share, computed only if one of them is asked for.
struct Derived {
    filters: String,
    properties: Option<Properties>,
    summary: Option<GenotypeSummary>,
}

impl<'a> Table<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            options,
            text: String::new(),
            requested: options.genotype_fields.iter().map(String::as_str).collect(),
            wants_sample_name: options.fields.iter().any(|f| f == "SAMPLE_NAME"),
            info_types: HashMap::new(),
            header_bytes: 0,
            samples: Vec::new(),
            first_sample: None,
            record_id: 0,
        }
    }

    fn metadata(&mut self, line: &str) -> Result<(), Failure> {
        self.header_bytes += line.len() + 1;
        if self.options.stream && self.header_bytes > MAX_STREAMED_HEADER {
            return Err("streamed table metadata exceeds 8 MiB".into());
        }
        schema::info_header(line, &mut self.info_types).map(|_| ())
    }

    fn header(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let Options {
            fields,
            genotype_fields,
            ..
        } = self.options;
        if self.options.stream && cols.len().saturating_sub(9) > MAX_SAMPLES {
            return Err(format!("streamed table supports at most {MAX_SAMPLES} samples").into());
        }
        if self.wants_sample_name || fields.iter().any(|f| summary_field(f)) {
            let mut names = HashSet::new();
            if cols.iter().skip(9).any(|s| !names.insert(*s)) {
                return Err("duplicate sample names are unsupported for summaries".into());
            }
        }
        self.first_sample = cols.get(9).map(|s| s.to_string());
        let mut header = fields.clone();
        if !genotype_fields.is_empty() {
            self.find_samples(cols)?;
            if self.options.stream {
                self.check_expanded_header()?;
            }
            for (name, _) in &self.samples {
                let name = name.replace(' ', "_");
                header.extend(
                    genotype_fields
                        .iter()
                        .map(|field| format!("{name}.{field}")),
                );
            }
        }
        self.text = if self.options.moltenize {
            "RecordID\tSample\tVariable\tValue".to_owned()
        } else {
            header.join("\t")
        };
        self.text.push('\n');
        Ok(())
    }

    fn find_samples(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let samples = cols.iter().enumerate().skip(9);
        self.samples = samples.map(|(i, s)| (s.to_string(), i)).collect();
        if self.samples.iter().any(|(name, _)| !name.is_ascii()) {
            return Err("non-ASCII sample names are unsupported for genotype export".into());
        }
        self.samples.sort_by(|a, b| a.0.cmp(&b.0));
        if self.samples.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err("duplicate sample names are unsupported".into());
        }
        if self.samples.is_empty() && self.options.fields.is_empty() {
            return Err("There are no samples and no fields".into());
        }
        Ok(())
    }

    /// Check the size of the header before building it.
    fn check_expanded_header(&self) -> Result<(), Failure> {
        let site: usize = self.options.fields.iter().map(|s| s.len() + 1).sum();
        let genotype_fields = &self.options.genotype_fields;
        let names: usize = self.samples.iter().map(|(name, _)| name.len() + 2).sum();
        let suffixes: usize = genotype_fields.iter().map(String::len).sum();
        if site + names * genotype_fields.len() + suffixes * self.samples.len() > MAX_STREAMED {
            return Err("streamed expanded header exceeds 64 MiB".into());
        }
        Ok(())
    }

    fn record(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let options = self.options;
        let annotations = schema::info_values(cols[7], &self.info_types)?;
        // Breakend display normalization needs additional upstream characterization.
        if cols[4].contains(['[', ']'])
            || cols[4]
                .split(',')
                .any(|a| a != "." && (a.starts_with('.') || a.ends_with('.')))
        {
            return Err("VariantsToTable breakend alleles are unsupported".into());
        }
        if !options.show_filtered && !matches!(cols[6], "PASS" | ".") {
            return Ok(());
        }
        let derived = self.derive(cols)?;
        self.record_id += 1;
        let start = self.text.len();
        for (i, field) in options.fields.iter().enumerate() {
            if i > 0 {
                self.text.push('\t');
            }
            self.site_value(field, cols, &annotations, &derived)?;
        }
        self.genotype_values(cols)?;
        self.text.push('\n');
        if options.split_multi {
            rows::split_row(
                &mut self.text,
                start,
                cols[4],
                &options.fields,
                &options.genotype_fields,
                options.allele_depth_start,
            )?;
        }
        if options.moltenize {
            rows::molten_rows(
                &mut self.text,
                start,
                self.record_id,
                &options.fields,
                &options.genotype_fields,
                &self.samples,
            )?;
        }
        Ok(())
    }

    fn derive(&self, cols: &[&str]) -> Result<Derived, Failure> {
        let wants = |test: fn(&str) -> bool| self.options.fields.iter().any(|f| test(f));
        let filters = if wants(|f| f == "FILTER") {
            vcf::filter_order::display(cols[6])?
        } else {
            String::new()
        };
        let properties = wants(property_field)
            .then(|| Properties::from_alleles(cols[3], cols[4]))
            .transpose()?;
        let summary = wants(|f| summary_field(f) && f != "NSAMPLES")
            .then(|| GenotypeSummary::of(cols))
            .transpose()?;
        if self.wants_sample_name {
            if self.first_sample.is_none() {
                return Err(Failure::malformed("SAMPLE_NAME requires a sample"));
            }
            // The original getter forces decoding of every sample, in header order.
            let plain = Plain::new(cols);
            let mut found = Vec::new();
            for column in 9..cols.len() {
                check_genotype(cols, column, plain.as_ref(), &mut found)?;
            }
        }
        Ok(Derived {
            filters,
            properties,
            summary,
        })
    }

    /// Append the value of one site field.
    fn site_value(
        &mut self,
        field: &str,
        cols: &[&str],
        annotations: &HashMap<&str, &str>,
        derived: &Derived,
    ) -> Result<(), Failure> {
        let samples = cols.len().saturating_sub(9);
        let summary = || derived.summary.as_ref().expect("requested summary");
        let properties = || derived.properties.as_ref().expect("requested properties");
        let value = match field {
            "SAMPLE_NAME" => self.first_sample.clone().expect("validated sample"),
            "CHROM" => cols[0].to_owned(),
            "POS" => {
                let position: i32 = cols[1].parse().expect("validated position");
                position.to_string()
            }
            "ID" => cols[2].to_owned(),
            "REF" => cols[3].to_ascii_uppercase(),
            "ALT" => cols[4].split(',').map(allele).collect::<Vec<_>>().join(","),
            "QUAL" => vcf::quality::display(cols[5])?,
            "FILTER" => derived.filters.clone(),
            "NSAMPLES" => samples.to_string(),
            "HET" => summary().het.to_string(),
            "HOM-REF" => summary().hom_ref.to_string(),
            "HOM-VAR" => summary().hom_var.to_string(),
            "NO-CALL" => summary().no_call.to_string(),
            "VAR" => (summary().het + summary().hom_var).to_string(),
            "NCALLED" => (samples - summary().no_call).to_string(),
            "TYPE" => properties().kind.to_owned(),
            "EVENTLENGTH" => properties().event_length.to_string(),
            "TRANSITION" => properties().transition.to_string(),
            "MULTI-ALLELIC" => properties().multiallelic.to_string(),
            _ => match (field.strip_suffix('*'), annotations.get(field)) {
                (Some(prefix), _) => schema::wildcard_value(annotations, prefix)?,
                (None, Some(value)) => (*value).to_owned(),
                (None, None) if self.options.error_missing => {
                    return Err(Failure::from(format!(
                        "Missing field {field} at {}:{}",
                        cols[0], cols[1]
                    )));
                }
                (None, None) => "NA".to_owned(),
            },
        };
        self.text.push_str(&value);
        Ok(())
    }

    /// Append the genotype fields of every sample.
    fn genotype_values(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let mut first = self.options.fields.is_empty();
        let plain = Plain::new(cols);
        // Where the value of each field is among the keys of the record.
        let place = |field: &String| (plain.as_ref()?.keys.iter()).position(|k| k == field);
        let places: Vec<Option<usize>> = self.options.genotype_fields.iter().map(place).collect();
        let mut found = Vec::new();
        for (_, column) in &self.samples {
            if let Some(plain) = &plain
                && plain.read(cols[*column], &mut found)
                && !self.options.error_missing
            {
                for (field, place) in self.options.genotype_fields.iter().zip(&places) {
                    if !first {
                        self.text.push('\t');
                    }
                    first = false;
                    match place.and_then(|i| found[i]) {
                        Some(call) if field == "GT" => plain.show_call(call, &mut self.text),
                        Some(value) => self.text.push_str(value),
                        None => self.text.push_str("NA"),
                    }
                }
                continue;
            }
            let values = genotype_values(cols, *column, Some(&self.requested))?;
            for field in &self.options.genotype_fields {
                if !first {
                    self.text.push('\t');
                }
                first = false;
                match values.get(field.as_str()) {
                    Some(value) => self.text.push_str(value),
                    None if self.options.error_missing => {
                        return Err(format!(
                            "Missing genotype field {field} at {}:{}",
                            cols[0], cols[1]
                        )
                        .into());
                    }
                    None => self.text.push_str("NA"),
                }
            }
        }
        Ok(())
    }
}

/// The errors that decoding a genotype would give.
fn check_genotype<'a>(
    cols: &[&'a str],
    column: usize,
    plain: Option<&Plain>,
    found: &mut Vec<Option<&'a str>>,
) -> Result<(), Failure> {
    match plain {
        Some(plain) if plain.read(cols[column], found) => Ok(()),
        _ => genotype_values(cols, column, None).map(|_| ()),
    }
}

/// An ALT allele as GATK prints it: bases in upper case, symbolic alleles as they are.
fn allele(alt: &str) -> String {
    if alt.starts_with('<') {
        alt.to_owned()
    } else {
        alt.to_ascii_uppercase()
    }
}

fn property_field(field: &str) -> bool {
    matches!(
        field,
        "TYPE" | "EVENTLENGTH" | "TRANSITION" | "MULTI-ALLELIC"
    )
}

fn summary_field(field: &str) -> bool {
    matches!(
        field,
        "HET" | "HOM-REF" | "HOM-VAR" | "NO-CALL" | "VAR" | "NSAMPLES" | "NCALLED"
    )
}

/// How many samples have each kind of genotype. Mixed and unavailable calls count for none.
#[derive(Default)]
struct GenotypeSummary {
    het: usize,
    hom_ref: usize,
    hom_var: usize,
    no_call: usize,
}

impl GenotypeSummary {
    fn of(cols: &[&str]) -> Result<Self, Failure> {
        let mut summary = Self::default();
        if cols.len() > 9 && cols[8].split(':').filter(|key| *key == "GT").count() > 1 {
            return Err("duplicate GT fields are unsupported for summaries".into());
        }
        let plain = Plain::new(cols);
        let mut found = Vec::new();
        for column in 9..cols.len() {
            // Reuse decoding checks even when only aggregate values are requested.
            check_genotype(cols, column, plain.as_ref(), &mut found)?;
            if cols[8].split(':').next() == Some("GT") {
                let gt = cols[column].split(':').next().expect("sample value");
                summary.add(gt);
            }
        }
        Ok(summary)
    }

    fn add(&mut self, gt: &str) {
        let alleles: Vec<_> = gt.split(['/', '|']).collect();
        let missing = alleles.iter().filter(|a| **a == ".").count();
        if missing == alleles.len() {
            self.no_call += 1;
        } else if missing == 0 {
            let indices: Vec<_> = alleles.iter().map(|a| a.parse::<usize>().ok()).collect();
            if indices.iter().any(|a| *a != indices[0]) {
                self.het += 1;
            } else if indices[0] == Some(0) {
                self.hom_ref += 1;
            } else {
                self.hom_var += 1;
            }
        }
    }
}
