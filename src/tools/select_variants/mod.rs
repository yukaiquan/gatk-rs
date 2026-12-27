//! SelectVariants: choose sites, samples and intervals of a VCF.
mod criteria;
mod ids;
mod split;
mod subset;
mod trim;

use crate::{
    Failure,
    interval::{self, IntervalSet},
    options::{boolean, once},
    reference::Reference,
    vcf::{
        self,
        canonical::{Canonical, merge_metadata, plain_contigs},
        properties::Properties,
        scan::{VcfEvent, visit_vcf},
        stage::{Lines, Stage},
    },
};
use criteria::{Criteria, TYPES};
use ids::IdSet;
use std::{
    borrow::Cow,
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
use subset::Subset;

const LIMIT: usize = 64 * 1024 * 1024;
const STREAM_LIMIT: usize = 8 * 1024 * 1024;

#[cfg(test)]
thread_local! { static SCANS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) }; }

pub fn run(args: &[String]) -> Result<(), Failure> {
    if args.iter().any(|s| s == "--rust-split-types") {
        return split::split_types(args);
    }
    select(args, None)
}

/// The options that are on or off. The first group may stand without a value.
const FLAGS: &[&str] = &[
    "--exclude-filtered",
    "--sites-only-vcf-output",
    "--exclude-non-variants",
    "--ignore-non-ref-in-types",
    "--keep-original-ac",
    "--keep-original-dp",
    "--remove-unused-alternates",
    "--rust-stream-output",
    "--set-filtered-gt-to-nocall",
];
const VALUED_FLAGS: &[&str] = &[
    "-OVI",
    "--create-output-variant-index",
    "--add-output-vcf-command-line",
];

struct Options {
    input: PathBuf,
    output: PathBuf,
    /// The opened reference and its absolute path.
    reference: Option<(Reference, PathBuf)>,
    region: Option<IntervalSet>,
    samples: HashSet<String>,
    criteria: Criteria,
    sites_only: bool,
    keep_ac: bool,
    keep_dp: bool,
    remove_unused: bool,
    filtered_nocall: bool,
    stream: bool,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut reference) = (None, None, None);
        let (mut include, mut exclude) = (HashSet::new(), HashSet::new());
        let (mut regions, mut exclusions) = (Vec::new(), Vec::new());
        let (mut keep_ids, mut remove_ids) = (IdSet::default(), IdSet::default());
        let (mut min_indel, mut max_indel) = (None, None);
        let mut samples = HashSet::new();
        let mut alleles = None;
        let mut flags = HashMap::new();
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            i += 1;
            let is_flag = FLAGS.contains(&key) || VALUED_FLAGS.contains(&key);
            if !is_flag && !takes_value(key) {
                return Err(Failure::cli(format!(
                    "unsupported SelectVariants option: {key}"
                )));
            }
            let bare = FLAGS.contains(&key) && args.get(i).is_none_or(|v| v.starts_with('-'));
            let value = if bare {
                "true"
            } else {
                i += 1;
                args.get(i - 1)
                    .ok_or_else(|| Failure::cli("missing selection argument"))?
            };
            if is_flag {
                let name = if key == "--create-output-variant-index" {
                    "-OVI"
                } else {
                    key
                };
                if flags.insert(name, boolean(value)?).is_some() {
                    return Err(Failure::cli("duplicate boolean option"));
                }
                continue;
            }
            match key {
                "-R" | "--reference" => {
                    once(&mut reference, PathBuf::from(value), "duplicate reference")?;
                }
                "-V" | "--variant" => once(&mut input, PathBuf::from(value), "duplicate path")?,
                "-O" | "--output" => once(&mut output, PathBuf::from(value), "duplicate path")?,
                "-L" | "--intervals" => regions.extend(interval::from_argument(value)?),
                "-XL" | "--exclude-intervals" => {
                    exclusions.extend(interval::from_argument(value)?);
                }
                "-sn" | "--sample-name" => {
                    samples.insert(value.to_owned());
                }
                "-ids" | "--keep-ids" => keep_ids.add_argument(value)?,
                "-xl-ids" | "--exclude-ids" => remove_ids.add_argument(value)?,
                "-select-type" | "--select-type-to-include" => {
                    include.insert(variant_type(value)?);
                }
                "-xl-select-type" | "--select-type-to-exclude" => {
                    exclude.insert(variant_type(value)?);
                }
                "--min-indel-size" | "--max-indel-size" => {
                    let size: i32 = value
                        .parse()
                        .map_err(|_| Failure::cli("indel size must be a signed 32-bit integer"))?;
                    let slot = if key == "--min-indel-size" {
                        &mut min_indel
                    } else {
                        &mut max_indel
                    };
                    once(slot, size, "duplicate indel-size option")?;
                }
                _ => {
                    let error = "invalid or duplicate allele restriction";
                    if !["ALL", "BIALLELIC", "MULTIALLELIC"].contains(&value) {
                        return Err(Failure::cli(error));
                    }
                    once(&mut alleles, value.to_owned(), error)?;
                }
            }
        }
        let on = |name: &str| flags.get(name) == Some(&true);
        let has_intervals = !regions.is_empty() || !exclusions.is_empty();
        check_combination(
            &flags,
            !samples.is_empty(),
            reference.is_some(),
            has_intervals,
        )?;
        let reference = reference
            .map(|path| Ok::<_, Failure>((Reference::open(&path)?, plain_path(&path)?)))
            .transpose()?;
        let input = input.ok_or_else(|| Failure::cli("missing -V"))?;
        let output = output.ok_or_else(|| Failure::cli("missing -O"))?;
        if ["-OVI", "--add-output-vcf-command-line"]
            .iter()
            .any(|name| flags.get(name) != Some(&false))
        {
            return Err(Failure::cli(
                "this slice requires -OVI false --add-output-vcf-command-line false",
            ));
        }
        if include.is_empty() {
            include.extend(TYPES.iter().map(|s| (*s).to_owned()));
        }
        include.retain(|kind| !exclude.contains(kind));
        Ok(Self {
            input,
            output,
            reference,
            region: has_intervals.then(|| IntervalSet::new(regions).with_exclusions(exclusions, 0)),
            samples,
            criteria: Criteria {
                kinds: include,
                ignore_non_ref: on("--ignore-non-ref-in-types"),
                indel_size: (min_indel.unwrap_or(0), max_indel.unwrap_or(i32::MAX)),
                keep_ids,
                remove_ids,
                exclude_filtered: on("--exclude-filtered"),
                exclude_non_variants: on("--exclude-non-variants"),
                alleles,
            },
            sites_only: on("--sites-only-vcf-output"),
            keep_ac: on("--keep-original-ac"),
            keep_dp: on("--keep-original-dp"),
            remove_unused: on("--remove-unused-alternates"),
            filtered_nocall: on("--set-filtered-gt-to-nocall"),
            stream: on("--rust-stream-output"),
        })
    }

    /// Checks that need the file system.
    fn check_paths(&self) -> Result<(), Failure> {
        vcf::output::validate(&self.input, &self.output)?;
        let name = self.input.file_name().and_then(|s| s.to_str());
        if !self.samples.is_empty()
            && !name.is_some_and(|s| s.ends_with(".vcf") || s.ends_with(".vcf.gz"))
        {
            return Err(Failure::cli(
                "sample subset input must end in .vcf or .vcf.gz",
            ));
        }
        Ok(())
    }
}

fn takes_value(key: &str) -> bool {
    matches!(
        key,
        "-R" | "--reference"
            | "-V"
            | "--variant"
            | "-O"
            | "--output"
            | "-select-type"
            | "--select-type-to-include"
            | "-xl-select-type"
            | "--select-type-to-exclude"
            | "-sn"
            | "--sample-name"
            | "-L"
            | "--intervals"
            | "-XL"
            | "--exclude-intervals"
            | "--restrict-alleles-to"
            | "--min-indel-size"
            | "--max-indel-size"
            | "-ids"
            | "--keep-ids"
            | "-xl-ids"
            | "--exclude-ids"
    )
}

fn variant_type(value: &str) -> Result<String, Failure> {
    if TYPES.contains(&value) {
        Ok(value.to_owned())
    } else {
        Err(Failure::cli("unknown variant type"))
    }
}

/// Refuse options that do not work together yet.
fn check_combination(
    flags: &HashMap<&str, bool>,
    samples: bool,
    reference: bool,
    intervals: bool,
) -> Result<(), Failure> {
    let sites_only = flags.get("--sites-only-vcf-output") == Some(&true);
    let variants_only = flags.get("--exclude-non-variants") == Some(&true);
    if variants_only && !sites_only {
        return Err(Failure::cli(
            "--exclude-non-variants currently requires --sites-only-vcf-output true; genotype re-encoding is unsupported",
        ));
    }
    let subset_flags = [
        "--keep-original-ac",
        "--keep-original-dp",
        "--remove-unused-alternates",
        "--set-filtered-gt-to-nocall",
    ];
    if !samples && subset_flags.iter().any(|name| flags.contains_key(name)) {
        return Err(Failure::cli(
            "subset annotation/conversion flags require -sn in this slice",
        ));
    }
    if samples && sites_only {
        return Err(Failure::cli(
            "sample subset cannot yet combine with sites-only or nonvariant exclusion",
        ));
    }
    if reference && (samples || intervals) {
        return Err(Failure::cli(
            "-R currently supports whole-file site selection only; no subset or interval combinations",
        ));
    }
    Ok(())
}

/// Run one selection. `indels` also receives the header and every INDEL record of the input.
fn select(args: &[String], mut indels: Option<&mut Stage>) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    options.check_paths()?;
    let mut selection = Selection::new(&options);
    let mut stage = options
        .stream
        .then(|| Stage::new(&options.output))
        .transpose()?;
    let trims = options.remove_unused && !options.samples.is_empty();
    let mut window = (stage.is_some() && trims).then(trim::Window::default);
    let mut projection = trim::Projection::default();
    let mut prepared = if options.stream {
        let mut prepared =
            vcf::input::prepare_stream_scan(&options.input, options.region.is_some())?;
        prepared.reader = Box::new(Lines::new(prepared.reader));
        prepared
    } else {
        vcf::input::prepare(&options.input, options.region.is_some(), false)?
    };
    #[cfg(test)]
    SCANS.with(|c| c.set(c.get() + 1));
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut result = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    visit_vcf(reader, None, prepared.plain_counts.as_ref(), |event| {
        let flush = !matches!(event, VcfEvent::Metadata(_));
        let header = matches!(event, VcfEvent::Header(_));
        match event {
            VcfEvent::Metadata(line) => {
                if let Some(window) = &mut window {
                    window.metadata(line)?;
                }
                if let Some(line) = selection.metadata(line)? {
                    result.push_str(&line);
                    result.push('\n');
                }
            }
            VcfEvent::Header(cols) => selection.header(cols, &mut result)?,
            VcfEvent::Record(cols) => {
                if let (Some(window), Some(stage)) = (&mut window, &mut stage) {
                    window.source(cols, stage)?;
                }
                if trims {
                    projection.source(cols)?;
                }
                let row = selection.record(cols)?;
                if let Some(stage) = &mut indels {
                    selection.copy_indel(cols, stage)?;
                }
                let Some(row) = row else {
                    return Ok(());
                };
                if trims {
                    projection.target(&row)?;
                }
                if let (Some(window), Some(stage)) = (&mut window, &mut stage) {
                    window.push(row, stage)?;
                } else {
                    result.push_str(&row);
                    result.push('\n');
                }
            }
        }
        if let Some(stage) = &mut stage {
            if result.len() > STREAM_LIMIT {
                return Err("stream header/record buffer exceeds 8 MiB".into());
            }
            if flush {
                if header && let Some(other) = &mut indels {
                    other.write(result.as_bytes())?;
                }
                stage.write(result.as_bytes())?;
                result.clear();
            }
        } else if result.len() > LIMIT {
            return Err(Failure::from("selected VCF exceeds 64 MiB output limit"));
        }
        Ok(())
    })?;
    if let Some(mut stage) = stage {
        if let Some(window) = &mut window {
            window.finish(&mut stage)?;
        }
        return stage.finish(&options.input, &options.output);
    }
    vcf::output::publish(&options.output, &projection.reorder(result)?)
}

/// What to do with each line of the input.
struct Selection<'a> {
    options: &'a Options,
    subset: Option<Subset>,
    /// Contig lengths from the header, with intervals or a reference.
    dictionary: HashMap<String, i32>,
    region: Option<IntervalSet>,
    canonical: Canonical,
}

impl<'a> Selection<'a> {
    fn new(options: &'a Options) -> Self {
        Self {
            options,
            subset: (!options.samples.is_empty()).then(|| Subset::new(options)),
            dictionary: HashMap::new(),
            region: None,
            canonical: Canonical::default(),
        }
    }

    /// The line as it goes to the output, or nothing if it is left out.
    fn metadata<'b>(&mut self, line: &'b str) -> Result<Option<Cow<'b, str>>, Failure> {
        let located = self.options.region.is_some() || self.options.reference.is_some();
        if located && line.starts_with("##contig=") {
            interval::add_contig(line, &mut self.dictionary)?;
        }
        if self.options.reference.is_some()
            && (line.starts_with("##contig=") || line.starts_with("##reference="))
        {
            return Ok(None);
        }
        let line = self.canonical.metadata(line);
        let stays = match &mut self.subset {
            Some(subset) => subset.metadata(&line)?,
            None => !subset::count_header_fields()
                .iter()
                .any(|(key, _, _, _)| line.starts_with(&format!("##INFO=<ID={key},"))),
        };
        Ok(stays.then_some(line))
    }

    /// Complete the header in `text`, which holds the metadata lines so far.
    fn header(&mut self, cols: &[&str], text: &mut String) -> Result<(), Failure> {
        plain_contigs(text);
        if let Some((reference, path)) = &self.options.reference {
            text.push_str(&reference_metadata(reference, path, &self.dictionary)?);
        }
        if let Some(region) = &self.options.region {
            self.region = Some(region.resolve(&self.dictionary)?);
        }
        if let Some(subset) = &mut self.subset {
            text.push_str(&subset.header(cols)?);
        } else {
            for (key, number, ty, description) in subset::count_header_fields() {
                text.push_str(&format!(
                    "##INFO=<ID={key},Number={number},Type={ty},Description=\"{description}\">\n"
                ));
            }
            vcf::output::samples(cols)?;
            text.push_str(&self.columns(cols));
        }
        text.push('\n');
        vcf::output::order_metadata(text);
        merge_metadata(text);
        Ok(())
    }

    /// The record as it goes to the output, or nothing if it is not selected.
    fn record(&self, cols: &[&str]) -> Result<Option<String>, Failure> {
        // Every record is checked, selected or not.
        let subset = self.subset.as_ref().map(|s| s.record(cols)).transpose()?;
        let in_region = match &self.region {
            Some(region) => interval_match(cols, region, &self.dictionary)?,
            None => true,
        };
        let chosen = self.options.criteria.matches(cols)?;
        if !(in_region && chosen) {
            return Ok(None);
        }
        if subset.is_some() {
            return Ok(subset);
        }
        let row = self.canonical.record(cols)?;
        let row: Vec<&str> = row.iter().map(|c| &**c).collect();
        Ok(Some(self.columns(&row)))
    }

    /// Write a record to `stage` if it is an INDEL.
    fn copy_indel(&self, cols: &[&str], stage: &mut Stage) -> Result<(), Failure> {
        if Properties::from_alleles(cols[3], cols[4])?.kind != "INDEL" {
            return Ok(());
        }
        let row = self.canonical.record(cols)?.join("\t");
        if row.len() + 1 > STREAM_LIMIT {
            return Err("stream header/record buffer exceeds 8 MiB".into());
        }
        stage.write(row.as_bytes())?;
        stage.write(b"\n")
    }

    fn columns(&self, cols: &[&str]) -> String {
        let end = if self.options.sites_only {
            8
        } else {
            cols.len()
        };
        cols[..end].join("\t")
    }
}

/// The absolute path of the reference, which goes into the header.
fn plain_path(path: &std::path::Path) -> Result<PathBuf, Failure> {
    let path = std::fs::canonicalize(path).map_err(|e| Failure::from(e.to_string()))?;
    let plain = |s: &str| {
        s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"/._-".contains(&b))
    };
    if !path.to_str().is_some_and(plain) {
        return Err(Failure::cli(
            "reference metadata currently requires a plain ASCII local path without URI escaping",
        ));
    }
    Ok(path)
}

/// The `##contig` and `##reference` lines of `-R`.
fn reference_metadata(
    reference: &Reference,
    path: &std::path::Path,
    dictionary: &HashMap<String, i32>,
) -> Result<String, Failure> {
    let known = |name: &String, length: i32| {
        reference
            .entries
            .iter()
            .any(|e| &e.name == name && e.length == length as u64)
    };
    if dictionary.is_empty() || dictionary.iter().any(|(name, n)| !known(name, *n)) {
        return Err(Failure::from(
            "VCF/reference dictionaries disagree or missing VCF dictionary",
        ));
    }
    let assembly = path
        .file_name()
        .and_then(|x| x.to_str())
        .ok_or_else(|| Failure::from("reference filename"))?;
    let mut text = String::new();
    for e in &reference.entries {
        text.push_str(&format!(
            "##contig=<ID={},length={},assembly={assembly}>\n",
            e.name, e.length
        ));
    }
    text.push_str(&format!("##reference=file://{}\n", path.display()));
    Ok(text)
}

/// Selection runs after validation so excluded records cannot hide damaged input.
fn interval_match(
    cols: &[&str],
    region: &IntervalSet,
    dictionary: &HashMap<String, i32>,
) -> Result<bool, Failure> {
    let start = cols[1]
        .parse::<i32>()
        .map_err(|_| Failure::malformed("invalid position"))?;
    let mut end = start
        .checked_add(
            i32::try_from(cols[3].len() - 1)
                .map_err(|_| Failure::malformed("REF length overflow"))?,
        )
        .ok_or_else(|| Failure::malformed("record end overflow"))?;
    let mut seen_end = false;
    for value in cols[7].split(';').filter_map(|v| v.strip_prefix("END=")) {
        if seen_end {
            return Err(Failure::malformed(
                "duplicate END is unsupported for interval scans",
            ));
        }
        seen_end = true;
        end = value
            .parse()
            .map_err(|_| Failure::malformed("invalid END"))?;
    }
    let length = dictionary
        .get(cols[0])
        .ok_or_else(|| Failure::malformed("record contig absent from dictionary"))?;
    if end < start || end > *length {
        return Err(Failure::malformed("record outside contig bounds"));
    }
    Ok(region.overlaps(cols[0], start, end))
}

#[cfg(test)]
mod split_tests {
    use super::*;
    #[test]
    #[ignore = "requires explicitly supplied approved frozen fixture paths"]
    fn frozen_pair_counts_actual_scans() {
        let reference = std::env::var("GATK_SPLIT_REFERENCE").unwrap();
        let input = std::env::var("GATK_SPLIT_INPUT").unwrap();
        let target = std::env::var("GATK_SPLIT_OUTPUT").unwrap();
        let before = crate::reference::AUDIT_RUNS.with(|n| n.get());
        let scans = SCANS.with(|n| n.get());
        run(&[
            "-R",
            &reference,
            "-V",
            &input,
            "-O",
            &target,
            "--rust-split-types",
            "true",
        ]
        .map(str::to_owned))
        .unwrap();
        assert_eq!(crate::reference::AUDIT_RUNS.with(|n| n.get()) - before, 1);
        assert_eq!(SCANS.with(|n| n.get()) - scans, 1);
        println!("actual reference audits=1; actual VCF visits=1");
        let baseline_audits = crate::reference::AUDIT_RUNS.with(|n| n.get());
        let baseline_scans = SCANS.with(|n| n.get());
        for kind in ["SNP", "INDEL"] {
            let output = format!("{target}/baseline-{kind}.vcf.gz");
            run(&[
                "-R",
                &reference,
                "-V",
                &input,
                "-O",
                &output,
                "-select-type",
                kind,
                "--rust-stream-output",
                "true",
                "-OVI",
                "false",
                "--add-output-vcf-command-line",
                "false",
            ]
            .map(str::to_owned))
            .unwrap();
        }
        assert_eq!(
            crate::reference::AUDIT_RUNS.with(|n| n.get()) - baseline_audits,
            2
        );
        assert_eq!(SCANS.with(|n| n.get()) - baseline_scans, 2);
        println!("two old invocations: actual reference audits=2; actual VCF visits=2");
    }
}
