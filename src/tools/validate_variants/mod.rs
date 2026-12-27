//! ValidateVariants: check REF, IDS, ALLELES and CHR_COUNTS of a VCF.
mod known_sites;

use crate::{
    Failure, interval,
    options::once,
    reference::Reference,
    vcf::{
        self,
        scan::{VcfEvent, visit_vcf},
    },
};
use known_sites::KnownSites;
use std::{
    collections::{HashMap, HashSet},
    path::PathBuf,
};

const TYPES: [&str; 4] = ["REF", "IDS", "ALLELES", "CHR_COUNTS"];

struct Options {
    input: PathBuf,
    reference: Option<PathBuf>,
    known: Option<PathBuf>,
    excluded: HashSet<String>,
    skip_filtered: bool,
    stream: bool,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut reference, mut known) = (None, None, None);
        let (mut skip_filtered, mut stream) = (None, None);
        let mut excluded = HashSet::new();
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            i += 1;
            let bare = key == "--do-not-validate-filtered-records"
                && args.get(i).is_none_or(|x| x.starts_with('-'));
            let value = if bare {
                "true"
            } else {
                i += 1;
                args.get(i - 1)
                    .ok_or_else(|| Failure::cli("missing validation argument"))?
            };
            let flag = |error: &str| match value {
                "true" => Ok(true),
                "false" => Ok(false),
                _ => Err(Failure::cli(error)),
            };
            let path = PathBuf::from(value);
            match key {
                "-V" | "--variant" => once(&mut input, path, "duplicate input")?,
                "--dbsnp" => once(&mut known, path, "duplicate known-site resource")?,
                "-R" | "--reference" => once(&mut reference, path, "duplicate reference")?,
                "-Xtype" | "--validation-type-to-exclude" => {
                    if !TYPES.contains(&value) {
                        return Err(Failure::cli(
                            "supported exclusions: REF IDS ALLELES CHR_COUNTS; ALL is unsupported",
                        ));
                    }
                    excluded.insert(value.to_owned());
                }
                "--rust-stream-output" => {
                    let flag = flag("stream requires true/false")?;
                    once(&mut stream, flag, "duplicate stream option")?;
                }
                "--do-not-validate-filtered-records" => {
                    let flag = flag("expected boolean")?;
                    once(&mut skip_filtered, flag, "duplicate filter option")?;
                }
                _ => {
                    return Err(Failure::cli(format!(
                        "unsupported ValidateVariants option: {key}"
                    )));
                }
            }
        }
        if reference.is_none()
            && (!excluded.contains("REF") || (known.is_none() && !excluded.contains("IDS")))
        {
            return Err(Failure::cli(
                "supply -R or explicitly exclude REF; without reference or known sites explicitly exclude REF and IDS",
            ));
        }
        if excluded.contains("ALLELES")
            && excluded.contains("CHR_COUNTS")
            && (reference.is_none() || excluded.contains("REF"))
            && (known.is_none() || excluded.contains("IDS"))
        {
            return Err(Failure::cli(
                "at least one available validation category must remain enabled",
            ));
        }
        Ok(Self {
            input: input.ok_or_else(|| Failure::cli("missing -V"))?,
            reference,
            known,
            excluded,
            skip_filtered: skip_filtered.unwrap_or(false),
            stream: stream.unwrap_or(false),
        })
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    let mut validation = Validation::new(&options)?;
    let prepared = if options.stream {
        vcf::input::prepare_stream_scan(&options.input, false)?
    } else {
        vcf::input::prepare(&options.input, false, false)?
    };
    let reader = vcf::stage::Lines::new(prepared.reader);
    visit_vcf(reader, None, None, |event| match event {
        VcfEvent::Metadata(line) => validation.metadata(line),
        VcfEvent::Header(cols) => validation.header(cols),
        VcfEvent::Record(cols) => validation.record(cols),
    })?;
    eprintln!(
        "Validated {} only; {}no files written",
        TYPES
            .into_iter()
            .filter(|k| !options.excluded.contains(*k)
                && (*k != "REF" || options.reference.is_some())
                && (*k != "IDS" || options.known.is_some()))
            .collect::<Vec<_>>()
            .join("/"),
        if options.known.is_none() {
            "IDS not performed (no dbSNP); "
        } else {
            ""
        }
    );
    Ok(())
}

struct Validation<'a> {
    options: &'a Options,
    reference: Option<Reference>,
    /// Number and length of each contig of the reference.
    reference_contigs: HashMap<String, (usize, u64)>,
    known: Option<KnownSites>,
    /// The contigs of the VCF, with a reference or known sites.
    dictionary: HashMap<String, i32>,
    /// The declared FORMAT fields.
    format: HashSet<String>,
    header_bytes: usize,
}

impl<'a> Validation<'a> {
    fn new(options: &'a Options) -> Result<Self, Failure> {
        let reference = options
            .reference
            .as_deref()
            .map(Reference::open)
            .transpose()?;
        let entries = reference.iter().flat_map(|r| r.entries.iter().enumerate());
        let validation = Self {
            options,
            reference_contigs: entries
                .map(|(i, e)| (e.name.clone(), (i, e.length)))
                .collect(),
            reference,
            known: options.known.as_deref().map(KnownSites::load).transpose()?,
            dictionary: HashMap::new(),
            format: HashSet::new(),
            header_bytes: 0,
        };
        if let Some(known) = &validation.known
            && !validation.fits_reference(&known.dictionary)
        {
            return Err(Failure::from("known-site/reference dictionaries disagree"));
        }
        Ok(validation)
    }

    /// Whether the reference, if there is one, has these contigs.
    fn fits_reference(&self, dictionary: &HashMap<String, i32>) -> bool {
        self.reference.is_none()
            || dictionary.iter().all(|(name, length)| {
                self.reference_contigs
                    .get(name)
                    .is_some_and(|(_, n)| *n == *length as u64)
            })
    }

    fn metadata(&mut self, line: &str) -> Result<(), Failure> {
        self.header_bytes += line.len() + 1;
        if self.header_bytes > 8 * 1024 * 1024 {
            return Err("validation header exceeds 8 MiB budget".into());
        }
        if (self.reference.is_some() || self.known.is_some()) && line.starts_with("##contig=") {
            interval::add_contig(line, &mut self.dictionary)?;
        }
        if let Some(body) = line.strip_prefix("##FORMAT=<ID=") {
            let id = body.split(',').next().unwrap_or("");
            self.format.insert(id.to_owned());
        }
        Ok(())
    }

    fn header(&mut self, cols: &[&str]) -> Result<(), Failure> {
        if !self.fits_reference(&self.dictionary) {
            return Err(Failure::from("VCF/reference dictionaries disagree"));
        }
        if let Some(known) = &self.known
            && self
                .dictionary
                .iter()
                .any(|(name, n)| known.dictionary.get(name).is_some_and(|m| m != n))
        {
            return Err(Failure::from("VCF/known-site dictionaries disagree"));
        }
        let names = cols.get(9..).unwrap_or(&[]);
        let mut unique = HashSet::new();
        if !names.is_empty()
            && (names.len() > 128
                || names.iter().any(|n| !unique.insert(*n))
                || !self.format.contains("GT"))
        {
            return Err(Failure::from(
                "validation supports at most 128 unique samples with declared GT",
            ));
        }
        Ok(())
    }

    fn checks(&self, kind: &str) -> bool {
        !self.options.excluded.contains(kind)
    }

    fn record(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let alternates: Vec<_> = cols[4].split(',').filter(|_| cols[4] != ".").collect();
        let concrete = |a: &str| a.len() <= 1000 && a.bytes().all(|b| b"ACGTN".contains(&b));
        if alternates.len() > 2 || !concrete(cols[3]) || !alternates.iter().all(|a| concrete(a)) {
            return Err(Failure::from(
                "validation supports uppercase concrete alleles, at most two ALT, <=1000 bases; no symbolic/gVCF/star alleles",
            ));
        }
        let mut info = HashMap::new();
        for item in cols[7].split(';').filter(|_| cols[7] != ".") {
            let (key, value) = item.split_once('=').unwrap_or((item, ""));
            if info.insert(key, value).is_some() {
                return Err(Failure::malformed("duplicate INFO is unsupported"));
            }
        }
        let calls = Calls::of(cols, alternates.len() + 1)?;
        // Validate the supported shape even when semantic validation is skipped.
        if self.options.skip_filtered && !matches!(cols[6], "PASS" | ".") {
            return Ok(());
        }
        self.reference_bases(cols)?;
        if self.checks("IDS") {
            self.known_ids(cols, info.contains_key("END"))?;
        }
        if self.checks("ALLELES") && calls.as_ref().is_some_and(|c| c.observed.contains(&false)) {
            return Err(failed(
                "ALLELES",
                cols,
                "ALT is not observed in any genotype",
            ));
        }
        if self.checks("CHR_COUNTS") {
            chromosome_counts(cols, &info, alternates.len(), calls.as_ref())?;
        }
        Ok(())
    }

    /// REF: the reference has these bases here.
    fn reference_bases(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let compare = self.checks("REF");
        let Some(reference) = &mut self.reference else {
            return Ok(());
        };
        let (index, length) = self
            .reference_contigs
            .get(cols[0])
            .ok_or_else(|| failed("REF", cols, "contig not in reference"))?;
        let start = cols[1]
            .parse::<u64>()
            .map_err(|_| Failure::malformed("invalid position"))?;
        let end = start
            .checked_add(cols[3].len() as u64 - 1)
            .ok_or_else(|| failed("REF", cols, "coordinate overflow"))?;
        if end > *length {
            return Err(Failure::malformed(format!(
                "REF query extends beyond contig {}:{start}",
                cols[0]
            )));
        }
        if compare && reference.fetch(*index, start, end)? != cols[3].as_bytes() {
            return Err(failed("REF", cols, "VCF REF does not match FASTA"));
        }
        Ok(())
    }

    /// IDS: a known site here has each rs number of the record.
    fn known_ids(&mut self, cols: &[&str], has_end: bool) -> Result<(), Failure> {
        let Some(known) = &mut self.known else {
            return Ok(());
        };
        let ids = known_sites::ids(cols[2])?;
        let start = cols[1]
            .parse::<u32>()
            .map_err(|_| Failure::malformed("invalid position"))?;
        if has_end {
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
            && ids
                .iter()
                .any(|id| id.starts_with("rs") && !found.contains(id.as_str()))
        {
            return Err(failed(
                "IDS",
                cols,
                "rs ID not present in overlapping known-site records",
            ));
        }
        Ok(())
    }
}

fn failed(kind: &str, cols: &[&str], message: &str) -> Failure {
    Failure::from(format!(
        "{kind} validation failed at {}:{}: {message}",
        cols[0], cols[1]
    ))
}

/// CHR_COUNTS: AC, AF and AN fit the alleles and the calls.
fn chromosome_counts(
    cols: &[&str],
    info: &HashMap<&str, &str>,
    alternates: usize,
    calls: Option<&Calls>,
) -> Result<(), Failure> {
    let failed = |message| Err(failed("CHR_COUNTS", cols, message));
    for value in ["AC", "AF"].iter().filter_map(|key| info.get(key)) {
        if value.split(',').count() != alternates.max(1) {
            return failed("AC/AF cardinality differs from ALT count");
        }
    }
    let Some(calls) = calls else {
        return Ok(());
    };
    if let Some(value) = info.get("AN")
        && integer(value)? != calls.counts.iter().sum::<i32>()
    {
        return failed("AN differs from unfiltered called chromosome count");
    }
    if let Some(value) = info.get("AC") {
        for (value, expected) in value.split(',').zip(&calls.counts[1..]) {
            if integer(value)? != *expected {
                return failed("AC differs from unfiltered called ALT count");
            }
        }
    }
    Ok(())
}

/// The alleles in the genotypes of a record, the reference first.
struct Calls {
    /// Which alleles any genotype has. The reference counts as seen.
    observed: Vec<bool>,
    /// How often the unfiltered genotypes have each allele.
    counts: Vec<i32>,
}

impl Calls {
    /// Nothing without samples.
    fn of(cols: &[&str], alleles: usize) -> Result<Option<Self>, Failure> {
        if cols.len() <= 9 {
            return Ok(None);
        }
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
        let mut calls = Self {
            observed: (0..alleles).map(|i| i == 0).collect(),
            counts: vec![0; alleles],
        };
        for sample in &cols[9..] {
            calls.add(&keys, sample)?;
        }
        Ok(Some(calls))
    }

    fn add(&mut self, keys: &[&str], sample: &str) -> Result<(), Failure> {
        let values: Vec<_> = sample.split(':').collect();
        if values.len() > keys.len() {
            return Err(Failure::malformed("too many genotype values"));
        }
        let &[a, b'/' | b'|', b] = values[0].as_bytes() else {
            return Err(Failure::from(
                "validation supports explicit diploid GT only",
            ));
        };
        let column = keys.iter().position(|k| *k == "FT");
        let filter = column.and_then(|i| values.get(i)).copied().unwrap_or(".");
        let filtered = ![".", "PASS"].contains(&filter);
        let label = |s: &str| {
            s != "PASS"
                && s.starts_with(|c: char| c.is_ascii_alphabetic())
                && s.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
        };
        if filtered && !filter.split(';').all(label) {
            return Err(Failure::from(
                "validation supports simple FT identifiers, PASS or dot",
            ));
        }
        for allele in [a, b].into_iter().filter(|a| *a != b'.') {
            let index = usize::from(allele.wrapping_sub(b'0'));
            if index >= self.observed.len() {
                return Err(Failure::malformed(
                    "genotype allele outside record allele set",
                ));
            }
            self.observed[index] = true;
            self.counts[index] += i32::from(!filtered);
        }
        Ok(())
    }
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
