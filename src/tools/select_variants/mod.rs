//! SelectVariants: choose sites, samples and intervals of a VCF.
mod criteria;
mod ids;
mod pending;
mod split;
mod subset;

use crate::{
    Failure,
    interval::{self, IntervalSet},
    options::{boolean, once},
    reference,
    vcf::{
        self,
        canonical::{Canonical, merge_metadata, plain_contigs},
        output::{COUNTS, Output, add_metadata, info_line, order_metadata, provenance},
        properties::Properties,
        scan::{VcfEvent, record_end, visit_vcf},
        stage::Lines,
    },
};
use criteria::{Criteria, TYPES};
use ids::IdSet;
use pending::Pending;
use std::{
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
use subset::Subset;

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
const VALUED_FLAGS: &[&str] = &[INDEX, "--create-output-variant-index", PROVENANCE];
const INDEX: &str = "-OVI";
const PROVENANCE: &str = "--add-output-vcf-command-line";

struct Options {
    input: PathBuf,
    output: PathBuf,
    /// The absolute path of the reference, whose contigs go into the header.
    reference: Option<PathBuf>,
    region: Option<IntervalSet>,
    samples: HashSet<String>,
    criteria: Criteria,
    sites_only: bool,
    /// `--exclude-non-variants`
    variants_only: bool,
    keep_ac: bool,
    keep_dp: bool,
    remove_unused: bool,
    filtered_nocall: bool,
    stream: bool,
    /// Write an index beside a compressed output.
    index: bool,
    /// The header lines that name this command, unless they are not wanted.
    provenance: Vec<String>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut reference) = (None, None, None);
        let (mut include, mut exclude) = (HashSet::new(), HashSet::new());
        let (mut regions, mut exclusions) = (Vec::new(), Vec::new());
        let (mut keep_ids, mut remove_ids) = (IdSet::default(), IdSet::default());
        let (mut min_indel, mut max_indel) = (None, None);
        let mut samples = IdSet::default();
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
                "-sn" | "--sample-name" => samples.add_argument(value)?,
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
        let reference = reference
            .map(|path: PathBuf| plain_path(&path))
            .transpose()?;
        let input = input.ok_or_else(|| Failure::cli("missing -V"))?;
        let output = output.ok_or_else(|| Failure::cli("missing -O"))?;
        if include.is_empty() {
            include.extend(TYPES.iter().map(|s| (*s).to_owned()));
        }
        include.retain(|kind| !exclude.contains(kind));
        Ok(Self {
            input,
            output,
            reference,
            region: has_intervals.then(|| IntervalSet::new(regions).with_exclusions(exclusions, 0)),
            samples: samples.into_values(),
            criteria: Criteria {
                kinds: include,
                ignore_non_ref: on("--ignore-non-ref-in-types"),
                indel_size: (min_indel.unwrap_or(0), max_indel.unwrap_or(i32::MAX)),
                keep_ids,
                remove_ids,
                exclude_filtered: on("--exclude-filtered"),
                alleles,
            },
            sites_only: on("--sites-only-vcf-output"),
            variants_only: on("--exclude-non-variants"),
            keep_ac: on("--keep-original-ac"),
            keep_dp: on("--keep-original-dp"),
            remove_unused: on("--remove-unused-alternates"),
            filtered_nocall: on("--set-filtered-gt-to-nocall"),
            stream: on("--rust-stream-output"),
            index: flags.get(INDEX) != Some(&false),
            provenance: match flags.get(PROVENANCE) {
                Some(false) => Vec::new(),
                _ => provenance("SelectVariants", args).into(),
            },
        })
    }

    /// Checks that need the file system.
    fn check_paths(&self) -> Result<(), Failure> {
        vcf::output::validate_paths(&self.input, &self.output, self.index)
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

/// Run one selection. `indels` also receives the header and every INDEL record of the input.
fn select(args: &[String], mut indels: Option<&mut Output>) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    options.check_paths()?;
    let mut selection = Selection::new(&options);
    let mut out = Output::create(&options.output, options.stream)?;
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
    let mut header = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    let mut pending = Pending::default();
    visit_vcf(
        reader,
        None,
        prepared.plain_counts.as_ref(),
        |event| match event {
            VcfEvent::Metadata(line) => selection.metadata(line, &mut header),
            VcfEvent::Header(cols) => {
                selection.header(cols, &mut header)?;
                if let Some(other) = &mut indels {
                    other.header(&header, false)?;
                }
                out.header(&header, options.index)
            }
            VcfEvent::Record(cols) => {
                if let Some(other) = &mut indels {
                    selection.copy_indel(cols, other)?;
                }
                if !selection.chooses(cols)? {
                    return Ok(());
                }
                pending.arrive(cols[0], position(cols)?, &mut out)?;
                let mut line = pending.buffer();
                match selection.record(cols, &mut line)? {
                    Some((start, end)) => pending.push(start, end, line),
                    None => pending.recycle(line),
                }
                Ok(())
            }
        },
    )?;
    pending.finish(&mut out)?;
    out.finish(&options.input)
}

fn position(cols: &[&str]) -> Result<i32, Failure> {
    cols[1]
        .parse()
        .map_err(|_| Failure::malformed("invalid position"))
}

/// What to do with each line of the input.
struct Selection<'a> {
    options: &'a Options,
    /// Known after the header.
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
            subset: None,
            dictionary: HashMap::new(),
            region: None,
            canonical: Canonical::default(),
        }
    }

    /// Add a metadata line to the header unless it is written anew.
    fn metadata(&mut self, line: &str, header: &mut String) -> Result<(), Failure> {
        let located = self.options.region.is_some() || self.options.reference.is_some();
        if located && line.starts_with("##contig=") {
            interval::add_contig(line, &mut self.dictionary)?;
        }
        if self.options.reference.is_some()
            && (line.starts_with("##contig=") || line.starts_with("##reference="))
        {
            return Ok(());
        }
        let line = self.canonical.metadata(line);
        let anew = |key: &&str| line.starts_with(&format!("##INFO=<ID={key},"));
        if !["AC", "AF", "AN", "DP"].iter().any(anew) {
            header.push_str(&line);
            header.push('\n');
        }
        Ok(())
    }

    /// Complete the header in `text`, which holds the metadata lines so far.
    fn header(&mut self, cols: &[&str], text: &mut String) -> Result<(), Failure> {
        let options = self.options;
        plain_contigs(text);
        if let Some(path) = &options.reference {
            text.push_str(&reference_metadata(path, &self.dictionary)?);
        }
        if let Some(region) = &options.region {
            self.region = Some(region.resolve(&self.dictionary)?);
        }
        let subset = Subset::new(options, cols)?;
        text.push_str(&subset.header(cols));
        text.push('\n');
        self.subset = Some(subset);
        order_metadata(text);
        merge_metadata(text);
        let mut added = options.provenance.clone();
        for [key, number, kind, description] in COUNTS {
            let line = |key: &str, description: &str| info_line([key, number, kind, description]);
            added.push(line(key, description));
            if (key == "DP" && options.keep_dp) || (key != "DP" && options.keep_ac) {
                added.push(line(&format!("{key}_Orig"), &format!("Original {key}")));
            }
        }
        add_metadata(text, &added);
        Ok(())
    }

    /// Whether the record is in the regions and of the kind that are asked for.
    fn chooses(&self, cols: &[&str]) -> Result<bool, Failure> {
        let in_region = match &self.region {
            Some(region) => interval_match(cols, region, &self.dictionary)?,
            None => true,
        };
        Ok(self.options.criteria.matches(cols)? && in_region)
    }

    /// Append the record as it goes to the output to `line` and return its first and last
    /// position, or nothing if it is dropped after all.
    fn record(&self, cols: &[&str], line: &mut Vec<u8>) -> Result<Option<(i32, i32)>, Failure> {
        let subset = self.subset.as_ref().expect("records follow the header");
        subset.record(&self.canonical, cols, line)
    }

    /// Write a record to `out` if it is an INDEL.
    fn copy_indel(&self, cols: &[&str], out: &mut Output) -> Result<(), Failure> {
        if Properties::from_alleles(cols[3], cols[4])?.kind != "INDEL" {
            return Ok(());
        }
        let row = self.canonical.record(cols)?.join("\t") + "\n";
        let start = position(cols)?;
        out.record(cols[0], start, record_end(cols, start)?, row.as_bytes())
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
    path: &std::path::Path,
    dictionary: &HashMap<String, i32>,
) -> Result<String, Failure> {
    let contigs = reference::contigs_for(path, dictionary)?;
    let assembly = path
        .file_name()
        .and_then(|x| x.to_str())
        .ok_or_else(|| Failure::from("reference filename"))?;
    let mut text = String::new();
    for e in &contigs {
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
        assert_eq!(SCANS.with(|n| n.get()) - scans, 1);
        println!("actual VCF visits=1");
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
        assert_eq!(SCANS.with(|n| n.get()) - baseline_scans, 2);
        println!("two old invocations: actual VCF visits=2");
    }
}
