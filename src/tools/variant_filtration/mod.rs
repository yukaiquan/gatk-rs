//! VariantFiltration: name the filters that sites and genotypes fail.
mod expression;
mod genotype;
mod site;

use crate::{
    Failure, interval,
    options::{boolean, once},
    reference,
    vcf::{
        self, attributes,
        canonical::{Annotations, Canonical},
        genotypes::Genotypes,
        output::{COUNTS, Output, info_line, provenance, sample_names},
        scan::{VcfEvent, record_end, visit_vcf},
        stage::Lines,
    },
};
use expression::{Expression, Fields};
use site::Site;
use std::{
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};

struct Options {
    input: PathBuf,
    output: PathBuf,
    filters: Filters,
    genotype: Filters,
    /// `--invalidate-previous-filters`
    invalidate: bool,
    /// `--missing-values-evaluate-as-failing`
    missing_fails: bool,
    /// `--set-filtered-genotype-to-no-call`
    uncall: bool,
    /// Only its contigs are looked at, as in GATK.
    reference: Option<PathBuf>,
    stream: bool,
    /// Write an index beside a compressed output.
    index: bool,
    /// The header lines that name this command, unless they are not wanted.
    provenance: Vec<String>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut stream) = (None, None, None);
        let (mut index, mut command_line) = (None, None);
        let (mut invalidate, mut missing_fails, mut invert) = (None, None, None);
        let (mut uncall, mut reference) = (None, None);
        let (mut expressions, mut names) = (Vec::new(), Vec::new());
        let (mut genotype_expressions, mut genotype_names) = (Vec::new(), Vec::new());
        let mut genotype_invert = None;
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            let value = args.get(i + 1).map(String::as_str);
            i += 2;
            let policy = match key {
                "--invalidate-previous-filters" => Some(&mut invalidate),
                "--missing-values-evaluate-as-failing" => Some(&mut missing_fails),
                "-invfilter" | "--invert-filter-expression" => Some(&mut invert),
                "--set-filtered-genotype-to-no-call" => Some(&mut uncall),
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
                "-G-filter"
                | "--genotype-filter-expression"
                | "-G-filter-name"
                | "--genotype-filter-name"
                | "-invG-filter"
                | "--invert-genotype-filter-expression" => "missing genotype filter argument",
                "-R"
                | "--reference"
                | "-V"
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
                "-R" | "--reference" => {
                    once(&mut reference, PathBuf::from(value), "duplicate reference")?;
                }
                "-V" | "--variant" => once(&mut input, PathBuf::from(value), "duplicate path")?,
                "-O" | "--output" => once(&mut output, PathBuf::from(value), "duplicate path")?,
                "-filter" | "--filter-expression" => expressions.push(value),
                "--filter-name" => names.push(filter_name(value)?),
                "-G-filter" | "--genotype-filter-expression" => genotype_expressions.push(value),
                "-G-filter-name" | "--genotype-filter-name" => {
                    genotype_names.push(genotype::filter_name(value)?)
                }
                "-invG-filter" | "--invert-genotype-filter-expression" => {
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
                    once(
                        &mut command_line,
                        boolean(value)?,
                        "duplicate boolean option",
                    )?;
                }
                _ => once(&mut index, boolean(value)?, "duplicate boolean option")?,
            }
            if expressions.len() > 128 || names.len() > 128 {
                return Err(Failure::from("at most 128 filters are supported"));
            }
        }
        if genotype_expressions.len() != genotype_names.len() || genotype_names.len() > 128 {
            return Err("genotype expressions/names must pair, maximum 128".into());
        }
        let nothing = expressions.is_empty() && genotype_expressions.is_empty();
        if (nothing && uncall != Some(true)) || expressions.len() != names.len() {
            return Err(Failure::from(
                "provide equally many filter expressions and names (at least one)",
            ));
        }
        if genotype_invert.is_some() && genotype_expressions.is_empty() {
            return Err(Failure::cli(
                "genotype inversion requires genotype expressions",
            ));
        }
        let mut unique = HashSet::new();
        if !names
            .iter()
            .chain(&genotype_names)
            .all(|n| unique.insert(n))
        {
            return Err("all filter names must differ".into());
        }
        Ok(Self {
            input: input.ok_or_else(|| Failure::cli("missing -V"))?,
            output: output.ok_or_else(|| Failure::cli("missing -O"))?,
            filters: Filters::new(names, &expressions, invert, site::check_name)?,
            genotype: Filters::new(
                genotype_names,
                &genotype_expressions,
                genotype_invert,
                genotype::check_name,
            )?,
            invalidate: invalidate.unwrap_or(false),
            missing_fails: missing_fails.unwrap_or(false),
            uncall: uncall.unwrap_or(false),
            reference,
            stream: stream.unwrap_or(false),
            index: index.unwrap_or(true),
            provenance: match command_line {
                Some(false) => Vec::new(),
                _ => provenance("VariantFiltration", args).into(),
            },
        })
    }
}

/// The filters for sites or for genotypes.
struct Filters {
    /// Name and expression.
    list: Vec<(String, Expression)>,
    /// The fields in the expressions.
    fields: Fields,
    /// Whether what does not fit an expression is marked.
    invert: bool,
}

impl Filters {
    fn new(
        names: Vec<String>,
        expressions: &[&str],
        invert: Option<bool>,
        check_name: impl Fn(&str) -> Result<(), Failure>,
    ) -> Result<Self, Failure> {
        let mut fields = Fields::default();
        let mut list = Vec::new();
        for (name, expression) in names.into_iter().zip(expressions) {
            list.push((name, Expression::parse(expression, &mut fields)?));
        }
        fields.names().iter().try_for_each(|n| check_name(n))?;
        Ok(Self {
            list,
            fields,
            invert: invert.unwrap_or(false),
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
    vcf::output::validate_paths(&options.input, &options.output, options.index)?;
    let mut out = Output::create(&options.output, options.stream)?;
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
    let mut header = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    let mut filtration = Filtration::new(&options);
    let mut line = Vec::new();
    visit_vcf(reader, None, None, |event| match event {
        VcfEvent::Metadata(text) => {
            let text = filtration.canonical.metadata(text);
            header.push_str(&text);
            header.push('\n');
            filtration.metadata(&text)
        }
        VcfEvent::Header(cols) => {
            filtration.header(cols, &mut header)?;
            out.header(&header, options.index)
        }
        VcfEvent::Record(cols) => {
            line.clear();
            filtration.record(cols, &mut line)?;
            let start = (cols[1].parse()).map_err(|_| Failure::malformed("invalid position"))?;
            out.record(cols[0], start, record_end(cols, start)?, &line)
        }
    })?;
    out.finish(&options.input)
}

/// What the header has declared so far.
struct Filtration<'a> {
    options: &'a Options,
    /// `Number` and `Type` of each INFO field.
    info: HashMap<String, (Option<String>, Option<String>)>,
    filters: HashSet<String>,
    canonical: Canonical,
    /// The sample columns.
    samples: Vec<usize>,
    /// Contig lengths, with a reference.
    dictionary: HashMap<String, i32>,
    /// Whether the genotypes are read and written anew instead of copied.
    rewrite: bool,
}

impl<'a> Filtration<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            options,
            info: HashMap::new(),
            filters: HashSet::new(),
            canonical: Canonical::default(),
            samples: Vec::new(),
            dictionary: HashMap::new(),
            rewrite: false,
        }
    }

    fn filters_genotypes(&self) -> bool {
        !self.options.genotype.list.is_empty()
    }

    /// Note a declaration.
    fn metadata(&mut self, line: &str) -> Result<(), Failure> {
        if let Some(body) = line.strip_prefix("##INFO=<") {
            let mut a = parse_attributes(body)?;
            let id = a
                .remove("ID")
                .ok_or_else(|| Failure::from("INFO header missing ID"))?;
            let kind = (a.remove("Number"), a.remove("Type"));
            // GenotypeGVCFs can declare a field twice; the first line counts, as in HTSJDK.
            self.info.entry(id).or_insert(kind);
        } else if let Some(body) = line.strip_prefix("##FILTER=<") {
            let id = parse_attributes(body)?
                .remove("ID")
                .ok_or_else(|| Failure::from("FILTER header missing ID"))?;
            self.filters.insert(id);
        } else if self.options.reference.is_some() && line.starts_with("##contig=") {
            interval::add_contig(line, &mut self.dictionary)?;
        }
        Ok(())
    }

    /// Complete the header in `text`, which holds the metadata lines so far.
    fn header(&mut self, cols: &[&str], text: &mut String) -> Result<(), Failure> {
        sample_names(cols)?;
        if let Some(path) = &self.options.reference {
            reference::contigs_for(path, &self.dictionary)?;
        }
        self.samples = (9..cols.len()).collect();
        // HTSJDK also reads all genotypes if the samples are not in order.
        self.rewrite = !self.samples.is_empty()
            && (self.filters_genotypes() || self.options.uncall || !cols[9..].is_sorted());
        // GATK words it by the inversion of the site filters for both kinds.
        let note = if self.options.filters.invert {
            "Inverse of: "
        } else {
            ""
        };
        let mut declare = |filters: &Filters| {
            for (name, expression) in &filters.list {
                let source = &expression.source;
                let line = format!("##FILTER=<ID={name},Description=\"{note}{source}\">\n");
                text.push_str(&line);
            }
        };
        declare(&self.options.filters);
        declare(&self.options.genotype);
        if self.options.uncall {
            // The new counts: AC, AF and AN.
            for field in &COUNTS[..3] {
                text.push_str(&info_line(*field));
                text.push('\n');
            }
        }
        if self.filters_genotypes() {
            // An input that words it differently keeps its own beside it.
            text.push_str(
                "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n",
            );
        }
        for line in &self.options.provenance {
            text.push_str(line);
            text.push('\n');
        }
        text.push_str(&cols.join("\t"));
        text.push('\n');
        vcf::output::order_metadata(text);
        Ok(())
    }

    /// Whether an INFO field is a flag, if it is declared.
    fn is_flag(&self, field: &str) -> Option<bool> {
        let (_, kind) = self.info.get(field)?;
        Some(kind.as_deref() == Some("Flag"))
    }

    /// Append the record with its filters to `out` as a line.
    fn record(&self, cols: &[&str], out: &mut Vec<u8>) -> Result<(), Failure> {
        let before = self.previous_filters(cols[6])?;
        let mut failed = before.clone();
        let is_flag = |field: &str| self.is_flag(field);
        let filters = &self.options.filters;
        let site = Site::new(cols, &before, filters.fields.names(), &is_flag);
        for (name, expression) in &filters.list {
            let holds = expression.matches(&mut |field| site.value(field))?;
            if holds.unwrap_or(self.options.missing_fails) != filters.invert {
                failed.push(name);
            }
        }
        failed.sort_unstable();
        failed.dedup();
        let mut row = cols.to_vec();
        row[6] = ".";
        let row = self.canonical.record(&row)?;
        let mut info = None;
        let genotypes = match self.rewrite {
            true => Some(self.genotypes(cols, &before, &row[7], &mut info)?),
            false => None,
        };
        let copied = if self.rewrite { 8 } else { row.len() };
        for (i, column) in row[..copied].iter().enumerate() {
            if i > 0 {
                out.push(b'\t');
            }
            match (i, &info) {
                (6, _) if !failed.is_empty() => out.extend_from_slice(failed.join(";").as_bytes()),
                (6, _) if self.options.invalidate => out.push(b'.'),
                (6, _) => out.extend_from_slice(b"PASS"),
                (7, Some(info)) => info.write(out),
                _ => out.extend_from_slice(column.as_bytes()),
            }
        }
        if let Some(genotypes) = genotypes {
            genotypes.write(out, |name| {
                name == "FT" && self.filters_genotypes() || self.canonical.declares_format(name)
            })?;
        }
        out.push(b'\n');
        Ok(())
    }

    /// The genotypes of the record with their filters. If calls are taken back for them,
    /// `counted` gets the INFO column with the new counts.
    fn genotypes<'b>(
        &'b self,
        cols: &[&'b str],
        filters: &[&str],
        info: &'b str,
        counted: &mut Option<Annotations<'b>>,
    ) -> Result<Genotypes<'b>, Failure> {
        let allele_count = match cols[4] {
            "." => 1,
            alternate => 1 + alternate.split(',').count(),
        };
        let mut genotypes = Genotypes::read(cols, &self.samples, allele_count)?;
        if self.filters_genotypes() {
            let own = &self.options.genotype;
            let is_flag = |field: &str| self.is_flag(field);
            let site = Site::new(cols, filters, own.fields.names(), &is_flag);
            genotype::apply(own, &mut genotypes, &site, self.options.missing_fails)?;
        }
        if self.options.uncall {
            let mut info = Annotations::new(info);
            genotypes.uncall_filtered(allele_count, &mut info);
            *counted = Some(info);
        }
        Ok(genotypes)
    }

    /// The filters of the input record that stay.
    fn previous_filters<'b>(&self, filter: &'b str) -> Result<Vec<&'b str>, Failure>
    where
        'a: 'b,
    {
        if matches!(filter, "." | "PASS") {
            return Ok(Vec::new());
        }
        let mut tags = Vec::new();
        for tag in filter.split(';') {
            if !self.filters.contains(tag) || matches!(tag, "PASS" | ".") {
                return Err(Failure::from("undeclared or invalid input FILTER tag"));
            }
            if !self.options.invalidate {
                tags.push(tag);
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

#[cfg(test)]
mod tests {
    use std::{fs, io::Write};

    /// Both tools once refused to write more than 64 MiB.
    #[test]
    fn output_has_no_size_limit() {
        let dir = std::env::temp_dir().join(format!("gatkrs-large-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
        let (input, filtered, selected) = (path("in.vcf"), path("f.vcf"), path("s.vcf"));
        let mut file = std::io::BufWriter::new(fs::File::create(&input).unwrap());
        write!(
            file,
            "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"x\">\n##contig=<ID=1,length=9999>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n"
        )
        .unwrap();
        let note = "x".repeat(64 * 1024);
        for position in 1..=1100 {
            let quality = position % 60;
            writeln!(
                file,
                "1\t{position}\t.\tA\tC\t{quality}\t.\tNOTE={note}\tGT\t0/1\t1/1"
            )
            .unwrap();
        }
        file.into_inner().unwrap();
        let filter = ["--filter-expression", "QUAL < 30.0", "--filter-name", "low"];
        let command = |from: &str, to: &str, options: &[&str]| -> Vec<String> {
            let paths = ["-V", from, "-O", to];
            (paths.iter().chain(options))
                .map(|a| a.to_string())
                .collect()
        };
        super::run(&command(&input, &filtered, &filter)).unwrap();
        crate::tools::select_variants::run(&command(&filtered, &selected, &["-sn", "b"])).unwrap();
        for output in [&filtered, &selected] {
            let text = fs::read_to_string(output).unwrap();
            assert!(text.len() > 64 * 1024 * 1024);
            let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(records.len(), 1100);
            assert_eq!(
                records.iter().filter(|r| r.contains("\tlow\t")).count(),
                560
            );
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
