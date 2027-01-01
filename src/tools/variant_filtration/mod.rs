//! VariantFiltration: name the filters that sites and genotypes fail.
mod genotype;

use super::jexl::{
    expression::{Expression, Fields, Trouble},
    sample,
    site::{Record, Site, SiteFields},
};
use crate::{
    Failure, interval,
    interval::IntervalSet,
    options::{IntervalOptions, boolean, once},
    reference,
    vcf::{
        self, attributes,
        canonical::{Annotations, Canonical},
        genotypes::Genotypes,
        output::{COUNTS, Output, info_line, provenance, sample_names},
        properties::Properties,
        scan::{VcfEvent, record_end, visit_vcf},
        stage::Lines,
    },
};
use std::{
    collections::{HashMap, HashSet, VecDeque},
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
    region: Option<IntervalSet>,
    md5: bool,
    sites_only: bool,
    /// `--cluster-size` and `--cluster-window-size`, if the window is at least 1.
    cluster: Option<(usize, i32)>,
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
        let mut intervals = IntervalOptions::default();
        let (mut md5, mut sites_only) = (None, None);
        let (mut cluster_size, mut cluster_window) = (None, None);
        let mut i = 0;
        while i < args.len() {
            if intervals.take(args, &mut i)? {
                continue;
            }
            let key = args[i].as_str();
            let value = args.get(i + 1).map(String::as_str);
            i += 2;
            let policy = match key {
                "--invalidate-previous-filters" => Some(&mut invalidate),
                "--missing-values-evaluate-as-failing" => Some(&mut missing_fails),
                "-invfilter" | "--invert-filter-expression" => Some(&mut invert),
                "--set-filtered-genotype-to-no-call" => Some(&mut uncall),
                "-OVM" | "--create-output-variant-md5" => Some(&mut md5),
                "--sites-only-vcf-output" => Some(&mut sites_only),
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
                | "--add-output-vcf-command-line"
                | "-cluster"
                | "--cluster-size"
                | "-window"
                | "--cluster-window-size" => "missing argument",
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
                "-cluster" | "--cluster-size" | "-window" | "--cluster-window-size" => {
                    let n: i32 = value.parse().map_err(|_| {
                        Failure::cli(format!("{key} must be a signed 32-bit integer"))
                    })?;
                    let slot = match key {
                        "-cluster" | "--cluster-size" => &mut cluster_size,
                        _ => &mut cluster_window,
                    };
                    once(slot, n, "duplicate cluster option")?;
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
        // As in GATK, no filter at all is allowed too: the records are copied.
        if expressions.len() != names.len() {
            return Err(Failure::from(
                "provide equally many filter expressions and names",
            ));
        }
        if genotype_invert.is_some() && genotype_expressions.is_empty() {
            return Err(Failure::cli(
                "genotype inversion requires genotype expressions",
            ));
        }
        let cluster_size = cluster_size.unwrap_or(3);
        if cluster_size <= 1 {
            return Err(Failure::cli(
                "--cluster-size: values lower than 2 are not allowed",
            ));
        }
        let cluster_window = cluster_window.unwrap_or(0);
        let mut unique = HashSet::new();
        if !names
            .iter()
            .chain(&genotype_names)
            .all(|n| unique.insert(n))
        {
            return Err("all filter names must differ".into());
        }
        let genotype = Filters::new(genotype_names, &genotype_expressions, genotype_invert)?;
        sample::check_names(genotype.fields.names())?;
        Ok(Self {
            input: input.ok_or_else(|| Failure::cli("missing -V"))?,
            output: output.ok_or_else(|| Failure::cli("missing -O"))?,
            filters: Filters::new(names, &expressions, invert)?,
            genotype,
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
            region: intervals.finish(),
            md5: md5.unwrap_or(false),
            sites_only: sites_only.unwrap_or(false),
            cluster: (cluster_window >= 1).then_some((cluster_size as usize, cluster_window)),
        })
    }
}

/// The filters for sites or for genotypes.
struct Filters {
    /// Name and expression.
    list: Vec<(String, Expression)>,
    /// The fields in the expressions, and what they are of a site.
    fields: Fields,
    site: SiteFields,
    /// Whether what does not fit an expression is marked.
    invert: bool,
}

impl Filters {
    fn new(
        names: Vec<String>,
        expressions: &[&str],
        invert: Option<bool>,
    ) -> Result<Self, Failure> {
        let mut fields = Fields::default();
        let mut list = Vec::new();
        for (name, expression) in names.into_iter().zip(expressions) {
            list.push((name, Expression::parse(expression, &mut fields)?));
        }
        let site = SiteFields::new(fields.names())?;
        if let Some(name) = site.about_genotypes(fields.names()) {
            return Err(format!("filter expressions with {name} are not supported").into());
        }
        Ok(Self {
            list,
            fields,
            site,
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
    let located = options.region.is_some();
    let mut prepared = if options.stream {
        let mut prepared = vcf::input::prepare_stream_scan(&options.input, located)?;
        prepared.reader = Box::new(Lines::new(prepared.reader));
        prepared
    } else {
        vcf::input::prepare(&options.input, located, false)?
    };
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut header = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    let mut filtration = Filtration::new(&options);
    let mut clusters = options
        .cluster
        .map(|(size, window)| Clusters::new(size, window));
    let mut line = Vec::new();
    visit_vcf(
        reader,
        None,
        prepared.plain_counts.as_ref(),
        |event| match event {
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
                let chosen = match &filtration.region {
                    Some(region) => super::select_variants::interval_match(
                        cols,
                        region,
                        &filtration.dictionary,
                    )?,
                    None => true,
                };
                match &mut clusters {
                    None if chosen => filtration.write(cols, false, &mut line, &mut out),
                    None => Ok(()),
                    Some(clusters) => {
                        clusters.arrive(cols, chosen, &filtration, &mut line, &mut out)
                    }
                }
            }
        },
    )?;
    if let Some(clusters) = &mut clusters {
        clusters.flush(None, &filtration, &mut line, &mut out)?;
    }
    out.finish(&options.input)?;
    if options.md5 {
        vcf::output::write_md5(&options.output)?;
    }
    Ok(())
}

/// The records that wait until the SNPs on their right are known, for
/// `--cluster-window-size` (`VariantFiltration.areClusteredSNPs`).
struct Clusters {
    size: usize,
    window: i32,
    contig: String,
    /// The records still to write, with their position and whether they are SNPs.
    pending: VecDeque<(String, i32, bool)>,
    /// The positions of the SNPs of the contig that a pending record may need, also
    /// those outside the intervals.
    snps: VecDeque<i32>,
}

impl Clusters {
    fn new(size: usize, window: i32) -> Self {
        Self {
            size,
            window,
            contig: String::new(),
            pending: VecDeque::new(),
            snps: VecDeque::new(),
        }
    }

    fn arrive(
        &mut self,
        cols: &[&str],
        chosen: bool,
        filtration: &Filtration,
        line: &mut Vec<u8>,
        out: &mut Output,
    ) -> Result<(), Failure> {
        let position: i32 =
            (cols[1].parse()).map_err(|_| Failure::malformed("invalid position"))?;
        if cols[0] != self.contig {
            self.flush(None, filtration, line, out)?;
            self.snps.clear();
            self.contig = cols[0].to_owned();
        }
        self.flush(Some(position), filtration, line, out)?;
        let snp = Properties::from_alleles(cols[3], cols[4])?.kind == "SNP";
        if snp {
            self.snps.push_back(position);
        }
        if chosen {
            self.pending.push_back((cols.join("\t"), position, snp));
        }
        let oldest = self.pending.front().map_or(position, |p| p.1);
        while self
            .snps
            .front()
            .is_some_and(|&p| i64::from(p) < i64::from(oldest) - i64::from(self.window))
        {
            self.snps.pop_front();
        }
        Ok(())
    }

    /// Write the pending records that no record from `position` on can change, or all.
    fn flush(
        &mut self,
        position: Option<i32>,
        filtration: &Filtration,
        line: &mut Vec<u8>,
        out: &mut Output,
    ) -> Result<(), Failure> {
        let window = i64::from(self.window);
        while let Some((text, at, snp)) = self.pending.front() {
            if position.is_some_and(|p| i64::from(*at) + window >= i64::from(p)) {
                break;
            }
            let clustered = *snp && self.clustered(*at);
            let cols: Vec<&str> = text.split('\t').collect();
            filtration.write(&cols, clustered, line, out)?;
            self.pending.pop_front();
        }
        Ok(())
    }

    /// Whether `size` SNPs within `window` of the one at `current` lie closer together than
    /// the window, the first of them not after `current`.
    fn clustered(&self, current: i32) -> bool {
        let (current, window) = (i64::from(current), i64::from(self.window));
        let near: Vec<i64> = (self.snps.iter())
            .map(|&p| i64::from(p))
            .filter(|&p| p >= current - window && p <= current + window)
            .collect();
        if near.len() < self.size {
            return false;
        }
        let n = self.size - 1;
        let mut first = 0;
        while near[first] <= current && first + n < near.len() {
            if near[first + n] - near[first] < window {
                return true;
            }
            first += 1;
        }
        false
    }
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
    /// The intervals, on the contigs of the header.
    region: Option<IntervalSet>,
}

impl<'a> Filtration<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            region: None,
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
        } else if (self.options.reference.is_some() || self.options.region.is_some())
            && line.starts_with("##contig=")
        {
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
        if let Some(region) = &self.options.region {
            self.region = Some(region.resolve(&self.dictionary)?);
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
        if self.options.cluster.is_some() {
            text.push_str("##FILTER=<ID=SnpCluster,Description=\"SNPs found in clusters\">\n");
        }
        let mut declare = |filters: &Filters| {
            for (name, expression) in &filters.list {
                let source = expression.source.replace('"', "\\\"");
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
        let shown = if self.options.sites_only {
            &cols[..8]
        } else {
            cols
        };
        text.push_str(&shown.join("\t"));
        text.push('\n');
        vcf::output::order_metadata(text);
        Ok(())
    }

    /// Whether an INFO field is a flag, if it is declared.
    fn is_flag(&self, field: &str) -> Option<bool> {
        let (_, kind) = self.info.get(field)?;
        Some(kind.as_deref() == Some("Flag"))
    }

    /// Write the record to `out`; `clustered` adds the filter of SNP clusters.
    fn write(
        &self,
        cols: &[&str],
        clustered: bool,
        line: &mut Vec<u8>,
        out: &mut Output,
    ) -> Result<(), Failure> {
        line.clear();
        self.record(cols, clustered, line)?;
        if self.options.sites_only
            && let Some(at) = line.iter().enumerate().filter(|(_, b)| **b == b'\t').nth(7)
        {
            line.truncate(at.0);
            line.push(b'\n');
        }
        let start = (cols[1].parse()).map_err(|_| Failure::malformed("invalid position"))?;
        out.record(cols[0], start, record_end(cols, start)?, line)
    }

    /// Append the record with its filters to `out` as a line.
    fn record(&self, cols: &[&str], clustered: bool, out: &mut Vec<u8>) -> Result<(), Failure> {
        let before = self.previous_filters(cols[6])?;
        let mut failed = before.clone();
        if clustered {
            failed.push("SnpCluster");
        }
        let is_flag = |field: &str| self.is_flag(field);
        let filters = &self.options.filters;
        let site = Site::new(record(cols, &before)?, &filters.site, &is_flag, &|| {
            Ok(None)
        });
        for (name, expression) in &filters.list {
            let holds = expression.matches(Trouble::CountsAsMissing, &mut |x| site.value(x))?;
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
            let site = Site::new(record(cols, filters)?, &own.site, &is_flag, &|| Ok(None));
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

/// The record as the expressions see it.
fn record<'a>(cols: &[&'a str], filters: &'a [&'a str]) -> Result<Record<'a>, Failure> {
    Ok(Record {
        contig: cols[0],
        start: (cols[1].parse()).map_err(|_| Failure::malformed("invalid position"))?,
        reference: cols[3],
        alternate: cols[4],
        quality: cols[5],
        info: cols[7],
        filters,
        changed: &[],
    })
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
mod cluster_tests {
    use super::Clusters;

    fn clusters(size: usize, window: i32, snps: &[i32]) -> Clusters {
        let mut c = Clusters::new(size, window);
        c.snps.extend(snps);
        c
    }

    /// As GATK's `areClusteredSNPs`: a run that starts at or before the SNP counts,
    /// even if it ends before it.
    #[test]
    fn snps_close_together() {
        assert!(clusters(3, 10, &[91, 92, 93, 100]).clustered(100));
        assert!(!clusters(3, 10, &[80, 90, 100]).clustered(100));
        assert!(clusters(2, 10, &[100, 109]).clustered(100));
        assert!(!clusters(2, 10, &[100, 110]).clustered(100));
        assert!(!clusters(3, 10, &[100, 101]).clustered(100));
    }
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
