//! Command line of HaplotypeCaller, CombineGVCFs and GenotypeGVCFs.
//!
//! The options have GATK 4.7.0.0's names, short names and defaults. Those
//! that change nothing in GATK's output (logging, memory, cloud access) are
//! taken with any value. Those that gatkrs does not have yet are taken only
//! at GATK's default value, so that a command line that spells out the
//! defaults still runs, and any other value stops with an error.
use crate::options::{NO_EFFECT, NO_EFFECT_FLAGS, same_value};
use crate::{Failure, interval};
use gatk_rust::calling::caller::Emit;
use gatk_rust::calling::combine::{self, CombineConfig};
use gatk_rust::calling::genotype::AfPriors;
use gatk_rust::calling::hc::{self, HcConfig};
use gatk_rust::calling::io::Reference;
use gatk_rust::calling::joint::{self, JointConfig};
use gatk_rust::calling::pcr_error;
use gatk_rust::calling::vcfout::{Shape, Within};
use gatk_rust::calling::{gsw, gvcf};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::time::Duration;

mod filters;

/// Accepted so that command lines written for versions up to 0.1.1 still run:
/// this was the switch from the early experimental modes, which are gone.
fn check_mode(v: &str) -> Result<(), Failure> {
    if v == "general" {
        return Ok(());
    }
    Err(Failure::cli(format!("--rust-mode: unknown mode {v}")))
}

fn parse_num<T: std::str::FromStr>(key: &str, v: &str) -> Result<T, Failure> {
    v.parse()
        .map_err(|_| Failure::cli(format!("{key}: invalid value {v}")))
}

/// The options of a command line, one at a time.
struct Cli<'a> {
    args: &'a [String],
    k: usize,
    key: &'a str,
    /// The options that have had a value, and the first that had a second one.
    given: HashSet<&'a str>,
    twice: Option<&'a str>,
}

/// Options that can be given several times.
const REPEATED: &[&str] = &[
    "-I",
    "--input",
    "-V",
    "--variant",
    "-L",
    "--intervals",
    "-XL",
    "--exclude-intervals",
    "-G",
    "--annotation-group",
    "-GQB",
    "--gvcf-gq-bands",
    "--kmer-size",
    "-RF",
    "--read-filter",
    "-XRF",
    "--inverted-read-filter",
    "-DF",
    "--disable-read-filter",
    "--read-name",
    "--keep-intervals",
    "--java-options",
    "--rust-mode",
];

/// The short names of the others.
const SHORT: &[(&str, &str)] = &[
    ("-R", "--reference"),
    ("-O", "--output"),
    ("-D", "--dbsnp"),
    ("-OVI", "--create-output-variant-index"),
    ("-OVM", "--create-output-variant-md5"),
    ("-ip", "--interval-padding"),
    ("-ixp", "--interval-exclusion-padding"),
    ("-isr", "--interval-set-rule"),
    ("-ERC", "--emit-ref-confidence"),
    ("-ploidy", "--sample-ploidy"),
    ("-ALIAS", "--sample-name"),
    ("-mmq", "--minimum-mapping-quality"),
    ("-mbq", "--min-base-quality-score"),
    ("-pairHMM", "--pair-hmm-implementation"),
    (
        "-stand-call-conf",
        "--standard-min-confidence-threshold-for-calling",
    ),
    ("-new-qual", "--use-new-qual-calculator"),
    ("-all-sites", "--include-non-variant-sites"),
];

impl<'a> Cli<'a> {
    fn new(args: &'a [String]) -> Self {
        Self {
            args,
            k: 0,
            key: "",
            given: HashSet::new(),
            twice: None,
        }
    }
    /// The option being read has a value.
    fn count(&mut self) {
        let long = SHORT.iter().find(|x| x.0 == self.key);
        let name = long.map_or(self.key, |x| x.1);
        if !REPEATED.contains(&name) && !self.given.insert(name) {
            self.twice.get_or_insert(self.key);
        }
    }
    /// At the end: GATK does not choose between two values of an option.
    fn finish(&self) -> Result<(), Failure> {
        match self.twice {
            None => Ok(()),
            Some(key) => Err(Failure::cli(format!(
                "{key} is given more than once. An --arguments_file counts too"
            ))),
        }
    }
    fn next(&mut self) -> Option<&'a str> {
        let key = self.args.get(self.k)?;
        self.k += 1;
        self.key = key;
        Some(key)
    }
    fn value(&mut self, key: &str) -> Result<&'a str, Failure> {
        let v = self
            .args
            .get(self.k)
            .ok_or_else(|| Failure::cli(format!("{key}: missing value")))?;
        self.k += 1;
        self.count();
        Ok(v)
    }
    fn num<T: std::str::FromStr>(&mut self, key: &str) -> Result<T, Failure> {
        parse_num(key, self.value(key)?)
    }
    /// A boolean, as GATK takes it: `true` or `false` in any case, or
    /// nothing for true.
    fn flag(&mut self) -> bool {
        match self.args.get(self.k).map(|v| v.to_ascii_lowercase()) {
            Some(v) if v == "true" => {
                self.k += 1;
                self.count();
                true
            }
            Some(v) if v == "false" => {
                self.k += 1;
                self.count();
                false
            }
            _ => true,
        }
    }
}

/// Options of GATK that gatkrs does not have yet, with GATK's default value:
/// given with that value they change nothing. A boolean's default is false.
/// The names are those of all three commands; GATK refuses the ones a
/// command does not have.
const DEFAULT_ONLY: &[(&[&str], &str)] = &[
    (&["--read-validation-stringency", "-VS"], "SILENT"),
    (&["--max-variants-per-shard"], "0"),
    (&["--output-cram-version"], "3.1"),
    (
        &["--genotype-assignment-method", "-gam"],
        "USE_PLS_TO_ASSIGN",
    ),
    (&["--num-reference-samples-if-no-call"], "0"),
    (
        &["--contamination-fraction-to-filter", "-contamination"],
        "0.0",
    ),
    (&["--max-mnp-distance", "-mnp-dist"], "0"),
    (&["--likelihood-calculation-engine"], "PairHMM"),
    (&["--flow-mode"], "NONE"),
    (&["--bam-writer-type"], "CALLED_HAPLOTYPES"),
];

/// Boolean options of GATK that gatkrs does not have yet; GATK's default is
/// false for all of them.
const FALSE_ONLY: &[&str] = &[
    "--lenient",
    "-LE",
    "--disable-sequence-dictionary-validation",
    "--annotate-with-num-discovered-alleles",
    "--use-posteriors-to-calculate-qual",
    "-gp-qual",
    "--dragen-mode",
    "--dragen-378-concordance-mode",
    "--use-pdhmm",
    "--use-pdhmm-overlap-optimization",
    "--pileup-detection",
    "--linked-de-bruijn-graph",
    "--adaptive-pruning",
    "--recover-all-dangling-branches",
    "--soft-clip-low-quality-ends",
    "--all-site-pls",
    "--apply-bqd",
    "--apply-frd",
    "--force-active",
    "--use-filtered-reads-for-annotations",
    "--disable-optimizations",
    "--disable-spanning-event-genotyping",
    "--disable-tool-default-annotations",
    "--enable-all-annotations",
    "--enable-dynamic-read-disqualification-for-genotyping",
    "--transform-dragen-mapping-quality",
    "--native-pair-hmm-use-double-precision",
    "--debug-assembly",
    "-debug",
    "--keep-boundary-flows",
    "--call-genotypes",
    "--input-is-somatic",
    "--keep-combined-raw-annotations",
    "-keep-combined",
    "--ignore-variants-starting-outside-interval",
    "--drop-somatic-filtering-annotations",
    "--override-fragment-softclip-check",
];

/// Annotation groups that every one of these commands adds already: naming
/// them again changes nothing.
const DEFAULT_GROUPS: &[&str] = &["StandardAnnotation", "StandardHCAnnotation"];

/// The options all three commands share: reference, output, intervals,
/// index and header, and those of [`NO_EFFECT`] and [`DEFAULT_ONLY`].
#[derive(Default)]
struct Common {
    reference: Option<PathBuf>,
    output: Option<PathBuf>,
    intervals: IntervalArgs,
    index: Option<bool>,
    md5: bool,
    sites_only: bool,
    known: Option<PathBuf>,
    command_line: Option<bool>,
    /// `--seconds-between-progress-updates`, and whether to be silent instead.
    seconds: Option<f64>,
    quiet: bool,
}

impl Common {
    /// Take the option `key` and its value; false when it is not one of them.
    fn take(&mut self, key: &str, cli: &mut Cli) -> Result<bool, Failure> {
        match key {
            "--rust-mode" => check_mode(cli.value(key)?)?,
            "-R" | "--reference" => self.reference = Some(PathBuf::from(cli.value(key)?)),
            "-O" | "--output" => self.output = Some(PathBuf::from(cli.value(key)?)),
            "-OVI" | "--create-output-variant-index" => self.index = Some(cli.flag()),
            "-OVM" | "--create-output-variant-md5" => self.md5 = cli.flag(),
            "--sites-only-vcf-output" => self.sites_only = cli.flag(),
            "-D" | "--dbsnp" => self.known = Some(PathBuf::from(cli.value(key)?)),
            "--add-output-vcf-command-line" => self.command_line = Some(cli.flag()),
            "-G" | "--annotation-group" => {
                let v = cli.value(key)?;
                if !DEFAULT_GROUPS.contains(&v) {
                    return Err(Failure::cli(format!(
                        "{key} {v}: not supported yet; gatkrs writes the annotations of \
                         StandardAnnotation and StandardHCAnnotation"
                    )));
                }
            }
            "--seconds-between-progress-updates" => {
                let seconds: f64 = cli.num(key)?;
                if !(seconds > 0.0 && seconds < 1e9) {
                    return Err(Failure::cli(format!("{key} must be greater than 0")));
                }
                self.seconds = Some(seconds);
            }
            "--verbosity" => {
                let level = cli.value(key)?.to_ascii_uppercase();
                self.quiet |= matches!(level.as_str(), "ERROR" | "WARNING");
            }
            "--QUIET" => self.quiet |= cli.flag(),
            _ if NO_EFFECT.contains(&key) => {
                cli.value(key)?;
            }
            _ if NO_EFFECT_FLAGS.contains(&key) => {
                cli.flag();
            }
            _ if FALSE_ONLY.contains(&key) => {
                if cli.flag() {
                    return Err(not_yet(key, "true", "false"));
                }
            }
            _ => {
                if let Some((_, default)) = DEFAULT_ONLY.iter().find(|(n, _)| n.contains(&key)) {
                    let v = cli.value(key)?;
                    if !same_value(v, default) {
                        return Err(not_yet(key, v, default));
                    }
                    return Ok(true);
                }
                return self.intervals.take(key, cli);
            }
        }
        Ok(true)
    }

    fn reference(&self) -> Result<&Path, Failure> {
        self.reference
            .as_deref()
            .ok_or_else(|| Failure::cli("missing -R"))
    }

    fn output(&self) -> Result<PathBuf, Failure> {
        self.output
            .clone()
            .ok_or_else(|| Failure::cli("missing -O"))
    }

    /// How often to tell how far the run is.
    fn progress(&self) -> Option<Duration> {
        let seconds = self.seconds.unwrap_or(10.0);
        (!self.quiet).then(|| Duration::from_secs_f64(seconds))
    }

    /// The line that records the command, unless it is switched off.
    fn command(&self, tool: &str, args: &[String]) -> Option<String> {
        self.command_line
            .unwrap_or(true)
            .then(|| format!("{tool} {}", args.join(" ")))
    }

    /// What is left out of the output, which has records only `within` the intervals.
    fn shape(
        &self,
        within: Option<Within>,
        intervals: Option<&[(usize, i64, i64)]>,
    ) -> Result<Shape, Failure> {
        let within = match (within, intervals) {
            (None, _) => None,
            (Some(within), Some(intervals)) => Some((within, intervals.into())),
            (Some(_), None) => {
                return Err(Failure::cli(
                    "--variant-output-filtering needs intervals (-L or -XL)",
                ));
            }
        };
        Ok(Shape {
            sites_only: self.sites_only,
            within,
            known: self.known.clone(),
        })
    }

    /// Write `output.md5` with `-OVM true`, as GATK does.
    fn finish(&self, output: &Path) -> Result<(), Failure> {
        if !self.md5 {
            return Ok(());
        }
        crate::vcf::output::write_md5(output)
    }
}

fn not_yet(key: &str, value: &str, default: &str) -> Failure {
    Failure::cli(format!(
        "{key} {value}: not supported yet; only GATK's default ({default}) is"
    ))
}

/// What `--variant-output-filtering` asks for; `ANYWHERE` is no filter.
fn within(key: &str, value: &str) -> Result<Option<Within>, Failure> {
    Ok(Some(match value {
        "STARTS_IN" => Within::StartsIn,
        "ENDS_IN" => Within::EndsIn,
        "OVERLAPS" => Within::Overlaps,
        "CONTAINED" => Within::Contained,
        "ANYWHERE" => return Ok(None),
        v => {
            return Err(Failure::cli(format!(
                "{key} {v}: STARTS_IN, ENDS_IN, OVERLAPS, CONTAINED or ANYWHERE"
            )));
        }
    }))
}

/// Intervals as the calling code takes them: contig, start (0-based) and end.
type Intervals = Vec<(usize, i64, i64)>;

/// `-L`, `-XL`, `-ip`, `-ixp`, `-isr` and `-imr`, resolved as GATK's
/// `IntervalArgumentCollection` does: the `-L` sets joined by the set rule,
/// padded, merged where they overlap or, unless told otherwise, touch, and the
/// padded `-XL` taken out.
#[derive(Default)]
struct IntervalArgs {
    include: Vec<String>,
    exclude: Vec<String>,
    padding: i64,
    exclusion_padding: i64,
    intersection: bool,
    /// Intervals that only touch stay apart (`-imr OVERLAPPING_ONLY`).
    apart: bool,
}

impl IntervalArgs {
    fn take(&mut self, key: &str, cli: &mut Cli) -> Result<bool, Failure> {
        match key {
            "-L" | "--intervals" => self.include.push(cli.value(key)?.to_owned()),
            "-XL" | "--exclude-intervals" => self.exclude.push(cli.value(key)?.to_owned()),
            "-ip" | "--interval-padding" => self.padding = cli.num::<i32>(key)?.into(),
            "-ixp" | "--interval-exclusion-padding" => {
                self.exclusion_padding = cli.num::<i32>(key)?.into();
            }
            "-isr" | "--interval-set-rule" => {
                self.intersection = match cli.value(key)? {
                    "UNION" => false,
                    "INTERSECTION" => true,
                    v => return Err(Failure::cli(format!("{key} {v}: UNION or INTERSECTION"))),
                }
            }
            "-imr" | "--interval-merging-rule" => {
                self.apart = match cli.value(key)? {
                    "ALL" => false,
                    "OVERLAPPING_ONLY" => true,
                    v => return Err(Failure::cli(format!("{key} {v}: ALL or OVERLAPPING_ONLY"))),
                }
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn given(&self) -> bool {
        !self.include.is_empty() || !self.exclude.is_empty()
    }

    /// The intervals, 0-based and half-open, sorted and merged; `None` for the
    /// whole reference.
    fn resolve(&self, reference: &Path) -> Result<Option<Intervals>, Failure> {
        if !self.given() {
            return Ok(None);
        }
        let reference = Reference::open(reference).map_err(|e| Failure::cli(e.to_string()))?;
        let lens: Vec<i64> = reference.contigs.iter().map(|c| c.len).collect();
        let read = |args: &[String]| -> Result<Vec<Intervals>, Failure> {
            args.iter()
                .map(|a| parse_intervals(&reference, a))
                .collect()
        };
        // GATK pads what each option gives, and then merges also what only touches.
        let padded = |v: Intervals, by: i64| match by > 0 {
            true => merged(pad(v, by, &lens)),
            false => v,
        };
        let join = |mut v: Intervals| {
            v.sort_unstable();
            merge_touching(&v, !self.apart)
        };
        let mut set = if self.include.is_empty() {
            (0..lens.len()).map(|t| (t, 0, lens[t])).collect()
        } else {
            let include = read(&self.include)?.into_iter();
            let mut include = include.map(|v| padded(v, self.padding));
            match self.intersection {
                true => {
                    let first = join(include.next().unwrap_or_default());
                    include.fold(first, |all, next| join(intersect(&all, &join(next))))
                }
                false => join(include.flatten().collect()),
            }
        };
        if !self.exclude.is_empty() {
            let exclude = read(&self.exclude)?.into_iter();
            let out = exclude.flat_map(|v| padded(v, self.exclusion_padding));
            set = subtract(&set, &merged(out.collect()));
        }
        if set.is_empty() {
            return Err(Failure::cli(
                "-L and -XL leave no intervals to work on; GATK stops here too",
            ));
        }
        Ok(Some(set))
    }
}

/// One `-L` or `-XL`: an interval (`contig`, `contig:start-end`,
/// `contig:start`, `contig:start+`), or a .bed, .interval_list, .list or
/// .intervals file.
fn parse_intervals(reference: &Reference, s: &str) -> Result<Vec<(usize, i64, i64)>, Failure> {
    let lower = s.to_ascii_lowercase();
    if lower.ends_with(".bed") || lower.ends_with(".interval_list") {
        let mut v = Vec::new();
        for i in interval::from_argument(s)? {
            let tid = reference
                .tid(&i.contig)
                .ok_or_else(|| Failure::cli(format!("{s}: unknown contig {}", i.contig)))?;
            let len = reference.contigs[tid].len;
            if i64::from(i.end) > len {
                return Err(Failure::cli(format!(
                    "{s}: {}:{}-{} is outside the contig (length {len})",
                    i.contig, i.start, i.end
                )));
            }
            v.push((tid, i64::from(i.start) - 1, i64::from(i.end)));
        }
        return Ok(v);
    }
    if lower.ends_with(".list") || lower.ends_with(".intervals") {
        let text = std::fs::read_to_string(s).map_err(|e| Failure::cli(format!("{s}: {e}")))?;
        let mut v = Vec::new();
        for line in text.lines().map(str::trim) {
            if !line.is_empty() && !line.starts_with('#') {
                v.extend(parse_intervals(reference, line)?);
            }
        }
        return Ok(v);
    }
    Ok(vec![parse_interval(reference, s)?])
}

/// `contig`, `contig:start-end`, `contig:start` or `contig:start+`
/// (1-based, inclusive).
fn parse_interval(reference: &Reference, s: &str) -> Result<(usize, i64, i64), Failure> {
    if let Some(t) = reference.tid(s) {
        return Ok((t, 0, reference.contigs[t].len));
    }
    let (name, range) = s
        .rsplit_once(':')
        .ok_or_else(|| Failure::cli(format!("-L {s}: unknown contig")))?;
    let tid = reference
        .tid(name)
        .ok_or_else(|| Failure::cli(format!("-L {s}: unknown contig {name}")))?;
    let len = reference.contigs[tid].len;
    let range = range.replace(',', "");
    let (a, b) = match range.split_once('-') {
        Some((a, b)) => (parse_num::<i64>("-L", a)?, parse_num::<i64>("-L", b)?),
        None => match range.strip_suffix('+') {
            Some(a) => (parse_num::<i64>("-L", a)?, len),
            None => {
                let a = parse_num::<i64>("-L", &range)?;
                (a, a)
            }
        },
    };
    if a < 1 || b < a || b > len {
        return Err(Failure::cli(format!(
            "-L {s}: interval outside contig (length {len})"
        )));
    }
    Ok((tid, a - 1, b))
}

/// Merge intervals that overlap, or also those that only touch. They are in order.
fn merge_touching(v: &[(usize, i64, i64)], touching: bool) -> Intervals {
    if touching {
        return gvcf::merge_intervals(v);
    }
    let mut merged: Intervals = Vec::new();
    for &(t, s, e) in v {
        match merged.last_mut() {
            Some(l) if l.0 == t && s < l.2 => l.2 = l.2.max(e),
            _ => merged.push((t, s, e)),
        }
    }
    merged
}

fn merged(mut v: Vec<(usize, i64, i64)>) -> Vec<(usize, i64, i64)> {
    v.sort();
    gvcf::merge_intervals(&v)
}

fn pad(v: Vec<(usize, i64, i64)>, by: i64, lens: &[i64]) -> Vec<(usize, i64, i64)> {
    if by <= 0 {
        return v;
    }
    v.into_iter()
        .map(|(t, s, e)| (t, (s - by).max(0), (e + by).min(lens[t])))
        .collect()
}

fn intersect(a: &[(usize, i64, i64)], b: &[(usize, i64, i64)]) -> Vec<(usize, i64, i64)> {
    let mut out = Vec::new();
    for &(t, s, e) in a {
        for &(u, x, y) in b {
            if t == u && s.max(x) < e.min(y) {
                out.push((t, s.max(x), e.min(y)));
            }
        }
    }
    out
}

fn subtract(a: &[(usize, i64, i64)], b: &[(usize, i64, i64)]) -> Vec<(usize, i64, i64)> {
    let mut out = Vec::new();
    for &(t, s, e) in a {
        let mut from = s;
        for &(_, x, y) in b.iter().filter(|x| x.0 == t && x.1 < e && x.2 > s) {
            if x > from {
                out.push((t, from, x));
            }
            from = from.max(y);
        }
        if from < e {
            out.push((t, from, e));
        }
    }
    out
}

pub fn haplotype_caller(args: &[String]) -> Result<(), Failure> {
    let mut cfg = HcConfig::default();
    let mut common = Common::default();
    let mut filters = filters::ReadFilterArgs::default();
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut erc = None;
    let mut mbq: u8 = 10;
    let mut mismapping: i32 = 45;
    let mut call_conf = 30.0;
    let mut kmers: Vec<usize> = Vec::new();
    let mut bands: Vec<i32> = Vec::new();
    let (mut sw_ref, mut sw_read, mut sw_end) =
        (gsw::HAP_TO_REF, gsw::READ_TO_HAP, gsw::STANDARD_NGS);
    let mut cli = Cli::new(args);
    while let Some(key) = cli.next() {
        if common.take(key, &mut cli)? || filters.take(key, &mut cli)? {
            continue;
        }
        let call = &mut cfg.call;
        match key {
            "-I" | "--input" => take_inputs(&mut inputs, cli.value(key)?)?,
            "-ERC" | "--emit-ref-confidence" => erc = Some(cli.value(key)?.to_string()),
            "-ploidy" | "--sample-ploidy" => cfg.ploidy = cli.num(key)?,
            "--threads" | "--rust-threads" | "--native-pair-hmm-threads" => {
                cfg.threads = cli.num(key)?
            }
            "-ALIAS" | "--sample-name" => cfg.sample_name = Some(cli.value(key)?.to_owned()),
            "--output-mode" => {
                call.emit = match cli.value(key)? {
                    "EMIT_VARIANTS_ONLY" => Emit::Variants,
                    "EMIT_ALL_CONFIDENT_SITES" => Emit::Confident,
                    "EMIT_ALL_ACTIVE_SITES" => Emit::Active,
                    v => return Err(Failure::cli(format!("{key} {v}: unknown"))),
                }
            }
            "--alleles" => cfg.alleles = Some(PathBuf::from(cli.value(key)?)),
            "--force-call-filtered-alleles" | "-genotype-filtered-alleles" => {
                cfg.filtered_alleles = cli.flag();
            }
            // Reads, regions and the reference model.
            "--max-reads-per-alignment-start" => cfg.max_reads_per_start = cli.num(key)?,
            "-mbq" | "--min-base-quality-score" => mbq = cli.num(key)?,
            "--mapping-quality-threshold-for-genotyping" => call.genotyping_mapq = cli.num(key)?,
            "--dont-use-soft-clipped-bases" => cfg.use_soft_clips = !cli.flag(),
            "--do-not-correct-overlapping-quality" => cfg.correct_overlaps = !cli.flag(),
            "--active-probability-threshold" => cfg.region.threshold = cli.num(key)?,
            "--min-assembly-region-size" => cfg.region.min_size = cli.num(key)?,
            "--max-assembly-region-size" => cfg.region.max_size = cli.num(key)?,
            "--assembly-region-padding" => cfg.region.padding = cli.num(key)?,
            "--max-prob-propagation-distance" => cfg.region.propagation = cli.num(key)?,
            "-GQB" | "--gvcf-gq-bands" => bands.push(cli.num(key)?),
            "--floor-blocks" => cfg.floor_blocks = cli.flag(),
            "--indel-size-to-eliminate-in-ref-model" => cfg.ref_model.indel_size = cli.num(key)?,
            "--reference-model-deletion-quality" => cfg.ref_model.deletion_qual = cli.num(key)?,
            // Hidden options of GATK (--showHidden).
            "--padding-around-snps" => call.trim_padding.snp = cli.num(key)?,
            "--padding-around-indels" => call.trim_padding.indel = cli.num(key)?,
            "--padding-around-strs" => call.trim_padding.str = cli.num(key)?,
            // GATK uses these only with --adaptive-pruning, which gatkrs does not have.
            "--adaptive-pruning-initial-error-rate"
            | "--pruning-lod-threshold"
            | "--pruning-seeding-lod-threshold"
            | "--max-unpruned-variants" => {
                cli.num::<f64>(key)?;
            }
            // GATK 4.7.0.0 has this option but never passes it to its assembler.
            "--do-not-recover-dangling-branches" => {
                cli.flag();
            }
            // Assembly.
            "--kmer-size" => kmers.push(cli.num(key)?),
            "--dont-increase-kmer-sizes-for-cycles" => {
                call.assembly.dont_increase_kmers = cli.flag()
            }
            "--allow-non-unique-kmers-in-ref" => call.assembly.allow_non_unique_ref = cli.flag(),
            "--min-pruning" => call.assembly.prune_factor = cli.num(key)?,
            "--min-dangling-branch-length" => call.assembly.min_dangling = cli.num(key)?,
            "--max-num-haplotypes-in-population" => call.assembly.max_paths = cli.num(key)?,
            "--num-pruning-samples" => call.assembly.pruning_samples = cli.num(key)?,
            // GATK 4 always recovers dangling heads; this option is left from GATK 3.
            "--recover-dangling-heads" => {
                cli.flag();
            }
            // Likelihoods.
            "--phred-scaled-global-read-mismapping-rate" => mismapping = cli.num(key)?,
            "--pair-hmm-gap-continuation-penalty" => {
                call.likelihood.gap_continuation = cli.num(key)?
            }
            "--pcr-indel-model" => {
                call.likelihood.pcr = match cli.value(key)? {
                    "NONE" => pcr_error::Model::None,
                    "HOSTILE" => pcr_error::Model::Hostile,
                    "AGGRESSIVE" => pcr_error::Model::Aggressive,
                    "CONSERVATIVE" => pcr_error::Model::Conservative,
                    v => {
                        return Err(Failure::cli(format!(
                            "{key} {v}: NONE, HOSTILE, AGGRESSIVE or CONSERVATIVE"
                        )));
                    }
                }
            }
            "--base-quality-score-threshold" => {
                call.likelihood.base_quality_threshold = cli.num(key)?
            }
            "--disable-cap-base-qualities-to-map-quality" => {
                call.likelihood.cap_to_mapq = !cli.flag()
            }
            "--disable-symmetric-hmm-normalizing" => call.likelihood.symmetric = !cli.flag(),
            "--expected-mismatch-rate-for-read-disqualification" => {
                call.likelihood.expected_error_rate = cli.num(key)?
            }
            // gatkrs computes as GATK's Intel PairHMM (AVX, without logs) and
            // Smith-Waterman; GATK gives the same results with any of them.
            "-pairHMM" | "--pair-hmm-implementation" => match cli.value(key)? {
                "FASTEST_AVAILABLE" | "AVX_LOGLESS_CACHING" | "AVX_LOGLESS_CACHING_OMP" => {}
                v => return Err(not_yet(key, v, "FASTEST_AVAILABLE")),
            },
            "--smith-waterman" => match cli.value(key)? {
                "FASTEST_AVAILABLE" | "AVX_ENABLED" | "JAVA" => {}
                v => return Err(Failure::cli(format!("{key} {v}: unknown"))),
            },
            "--smith-waterman-haplotype-to-reference-match-value" => sw_ref.m = cli.num(key)?,
            "--smith-waterman-haplotype-to-reference-mismatch-penalty" => {
                sw_ref.x = cli.num(key)?
            }
            "--smith-waterman-haplotype-to-reference-gap-open-penalty" => {
                sw_ref.open = cli.num(key)?
            }
            "--smith-waterman-haplotype-to-reference-gap-extend-penalty" => {
                sw_ref.extend = cli.num(key)?
            }
            "--smith-waterman-read-to-haplotype-match-value" => sw_read.m = cli.num(key)?,
            "--smith-waterman-read-to-haplotype-mismatch-penalty" => sw_read.x = cli.num(key)?,
            "--smith-waterman-read-to-haplotype-gap-open-penalty" => sw_read.open = cli.num(key)?,
            "--smith-waterman-read-to-haplotype-gap-extend-penalty" => {
                sw_read.extend = cli.num(key)?
            }
            "--smith-waterman-dangling-end-match-value" => sw_end.m = cli.num(key)?,
            "--smith-waterman-dangling-end-mismatch-penalty" => sw_end.x = cli.num(key)?,
            "--smith-waterman-dangling-end-gap-open-penalty" => sw_end.open = cli.num(key)?,
            "--smith-waterman-dangling-end-gap-extend-penalty" => sw_end.extend = cli.num(key)?,
            // Genotyping.
            "--heterozygosity" => call.priors.snp_heterozygosity = cli.num(key)?,
            "--indel-heterozygosity" => call.priors.indel_heterozygosity = cli.num(key)?,
            "--heterozygosity-stdev" => call.priors.heterozygosity_sd = cli.num(key)?,
            "--max-alternate-alleles" => call.max_alt_alleles = cli.num(key)?,
            "--max-genotype-count" => call.max_genotype_count = cli.num(key)?,
            "--do-not-run-physical-phasing" => call.phasing = !cli.flag(),
            // GATK sets it to 0 for a GVCF, whatever it is given.
            "-stand-call-conf" | "--standard-min-confidence-threshold-for-calling" => {
                call_conf = cli.num(key)?;
            }
            "-new-qual" | "--use-new-qual-calculator" => {
                if !cli.flag() {
                    return Err(not_yet(key, "false", "true"));
                }
            }
            // Without --dragstr-params-path GATK has no DRAGstr scores to use.
            "--dont-use-dragstr-pair-hmm-scores" | "--dont-use-dragstr-priors" => {
                cli.flag();
            }
            _ => return Err(Failure::cli(format!("unsupported argument: {key}"))),
        }
    }
    cli.finish()?;
    match erc.as_deref() {
        Some("GVCF") => {}
        Some("BP_RESOLUTION") => cfg.bp_resolution = true,
        None | Some("NONE") => cfg.call.variants_only = Some(call_conf),
        Some(v) => {
            return Err(Failure::cli(format!(
                "-ERC {v}: NONE, GVCF or BP_RESOLUTION"
            )));
        }
    }
    let name = common.output.as_ref().map(|p| p.to_string_lossy());
    if cfg.call.variants_only.is_some()
        && name.is_some_and(|x| x.ends_with(".g.vcf") || x.ends_with(".g.vcf.gz"))
    {
        eprintln!(
            "warning: the output is a VCF and not a GVCF, whatever its name. CombineGVCFs and \
             GenotypeGVCFs need -ERC GVCF."
        );
    }
    if cfg.floor_blocks && cfg.call.variants_only.is_some() {
        return Err(Failure::cli("--floor-blocks needs -ERC GVCF"));
    }
    if !(1..=20).contains(&cfg.ploidy) {
        return Err(Failure::cli("-ploidy must be between 1 and 20"));
    }
    cfg.call.ploidy = cfg.ploidy;
    // GATK: the activity, the low-quality ends and the assembly all go by
    // --min-base-quality-score, the ends by one below it.
    cfg.min_activity_bq = mbq;
    cfg.min_tail_qual = i16::from(mbq) - 1;
    cfg.call.assembly.min_bq = mbq;
    if !kmers.is_empty() {
        kmers.sort_unstable();
        cfg.call.assembly.kmer_sizes = kmers;
    }
    if !bands.is_empty() {
        cfg.gq_bands = bands;
    }
    cfg.call.likelihood.mismapping = match mismapping {
        ..0 => None,
        q => Some(f64::from(q) * -0.1),
    };
    cfg.call.assembly.hap_to_ref = sw_ref;
    cfg.call.assembly.dangling_end = sw_end;
    cfg.call.read_to_hap = sw_read;
    check_hc(&cfg, mismapping)?;
    cfg.index = common.index.unwrap_or(true);
    cfg.progress = common.progress();
    cfg.command_line = common.command_line.unwrap_or(true);
    let r = common.reference()?.to_path_buf();
    if inputs.is_empty() {
        return Err(Failure::cli("missing -I"));
    }
    let o = common.output()?;
    cfg.filters = filters.resolve(&r)?;
    cfg.intervals = common.intervals.resolve(&r)?;
    cfg.shape = common.shape(None, None)?;
    let command = format!("HaplotypeCaller {}", args.join(" "));
    hc::run(&r, &inputs, &o, &cfg, &command).map_err(|e| Failure::cli(e.to_string()))?;
    common.finish(&o)
}

/// The checks GATK makes on these options before it starts.
fn check_hc(cfg: &HcConfig, mismapping: i32) -> Result<(), Failure> {
    let bad = |text: &str| Err(Failure::cli(text.to_owned()));
    let region = &cfg.region;
    if region.min_size == 0 || region.max_size == 0 {
        return bad("min/max assembly region size must be > 0");
    }
    if region.min_size > region.max_size {
        return bad("--min-assembly-region-size must be <= --max-assembly-region-size");
    }
    if region.padding < 0 {
        return bad("--assembly-region-padding must be >= 0");
    }
    let trim = &cfg.call.trim_padding;
    if trim.snp < 0 || trim.indel < 0 {
        return bad("--padding-around-snps and --padding-around-indels must be >= 0");
    }
    let args = &cfg.call;
    if args.likelihood.base_quality_threshold < 6 {
        return bad("--base-quality-score-threshold must be at least 6");
    }
    if mismapping == 0 {
        return bad(
            "--phred-scaled-global-read-mismapping-rate 0: the cap must be negative in log10; GATK stops here too",
        );
    }
    if args.assembly.kmer_sizes.contains(&0) {
        return bad("--kmer-size must be positive");
    }
    if args.assembly.max_paths == 0 {
        return bad("--max-num-haplotypes-in-population must be >= 1");
    }
    if args.assembly.prune_factor < 0 {
        return bad("--min-pruning cannot be negative");
    }
    if args.assembly.pruning_samples == 0 {
        return bad("--num-pruning-samples must be > 0");
    }
    if args.max_genotype_count == 0 {
        return bad("--max-genotype-count must be > 0");
    }
    if args.max_alt_alleles == 0 {
        return bad("--max-alternate-alleles must be at least 1");
    }
    if args.max_genotype_count <= cfg.ploidy as u64 {
        return bad(
            "--max-genotype-count must be at least the ploidy + 1, or no alternate allele can be \
             called. GATK stops at the first variant, or calls none with -ERC",
        );
    }
    let mut last = 0;
    for &b in &cfg.gq_bands {
        if !(1..=100).contains(&b) || b <= last {
            return bad(
                "--gvcf-gq-bands: the bands' upper bounds must increase, from 1 to at most 100",
            );
        }
        last = b;
    }
    if !(0.0..1.0).contains(&args.priors.snp_heterozygosity)
        || !(0.0..1.0).contains(&args.priors.indel_heterozygosity)
    {
        return bad("--heterozygosity and --indel-heterozygosity must be between 0 and 1");
    }
    Ok(())
}

/// The values of an option that GATK also reads from a `.list` or `.args` file.
fn expand(value: &str) -> Result<Vec<String>, Failure> {
    let lower = value.to_ascii_lowercase();
    if !lower.ends_with(".list") && !lower.ends_with(".args") {
        return Ok(vec![value.to_owned()]);
    }
    let listed = combine::input_list(Path::new(value)).map_err(|e| Failure::cli(e.to_string()))?;
    let listed = listed.into_iter().map(|x| x.to_string_lossy().into_owned());
    Ok(listed.collect())
}

/// Add the file of a `-I` or `-V`, or those that a list names. GATK takes only files named
/// `.list` or `.args` as lists; here a text file of paths may have any other name too.
fn take_inputs(inputs: &mut Vec<PathBuf>, value: &str) -> Result<(), Failure> {
    let lower = value.to_ascii_lowercase();
    if lower.ends_with(".list")
        || lower.ends_with(".args")
        || combine::names_files(Path::new(value))
    {
        let listed = combine::input_list(Path::new(value));
        inputs.extend(listed.map_err(|e| Failure::cli(e.to_string()))?);
    } else {
        inputs.push(PathBuf::from(value));
    }
    Ok(())
}

pub fn combine_gvcfs(args: &[String]) -> Result<(), Failure> {
    let mut common = Common::default();
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut threads = 1usize;
    let (mut break_at, mut bp_resolution, mut filter) = (0i32, false, None);
    let mut cli = Cli::new(args);
    while let Some(key) = cli.next() {
        if common.take(key, &mut cli)? {
            continue;
        }
        match key {
            "--break-bands-at-multiples-of" => break_at = cli.num(key)?,
            "--convert-to-base-pair-resolution" => bp_resolution = cli.flag(),
            // There are no reads to filter.
            "--disable-tool-default-read-filters" => {
                cli.flag();
            }
            "--variant-output-filtering" => filter = within(key, cli.value(key)?)?,
            "-V" | "--variant" => {
                take_inputs(&mut inputs, cli.value(key)?)?;
            }
            "--threads" | "--rust-threads" => threads = cli.num(key)?,
            "--combine-variants-distance" => {
                let v = cli.value(key)?;
                if !same_value(v, "0") {
                    return Err(not_yet(key, v, "0"));
                }
            }
            _ => return Err(Failure::cli(format!("unsupported argument: {key}"))),
        }
    }
    cli.finish()?;
    let r = common.reference()?.to_path_buf();
    let o = common.output()?;
    if inputs.is_empty() {
        return Err(Failure::cli("missing -V"));
    }
    let intervals = common.intervals.resolve(&r)?;
    let cfg = CombineConfig {
        reference: r,
        inputs,
        output: o.clone(),
        shape: common.shape(filter, intervals.as_deref())?,
        intervals,
        threads,
        index: common.index.unwrap_or(true),
        break_at: if bp_resolution {
            1
        } else {
            break_at.max(0).into()
        },
        progress: common.progress(),
    };
    let command = common.command("CombineGVCFs", args);
    combine::run(&cfg, command.as_deref()).map_err(|e| Failure::cli(e.to_string()))?;
    common.finish(&o)
}

pub fn genotype_gvcfs(args: &[String]) -> Result<(), Failure> {
    let mut common = Common::default();
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut call_conf = 30.0;
    let mut max_alt = 6usize;
    let mut priors = AfPriors::default();
    let mut threads = 1usize;
    let mut all_sites = false;
    let (mut filter, mut starting) = (None, false);
    let mut cli = Cli::new(args);
    while let Some(key) = cli.next() {
        if common.take(key, &mut cli)? {
            continue;
        }
        match key {
            "--variant-output-filtering" => filter = Some(within(key, cli.value(key)?)?),
            "--only-output-calls-starting-in-intervals" => starting = cli.flag(),
            // There are no reads to filter.
            "--disable-tool-default-read-filters" => {
                cli.flag();
            }
            "-all-sites" | "--include-non-variant-sites" => all_sites = cli.flag(),
            "-V" | "--variant" => {
                take_inputs(&mut inputs, cli.value(key)?)?;
            }
            "-stand-call-conf" | "--standard-min-confidence-threshold-for-calling" => {
                call_conf = cli.num(key)?
            }
            "--max-alternate-alleles" => max_alt = cli.num(key)?,
            // GATK 4.7.0.0 reads it here but uses it only in HaplotypeCaller.
            "--max-genotype-count" => {
                if cli.num::<i32>(key)? <= 0 {
                    return Err(Failure::cli("--max-genotype-count must be > 0"));
                }
            }
            "-ploidy" | "--sample-ploidy" => {
                let v = cli.value(key)?;
                if !same_value(v, "2") {
                    return Err(not_yet(key, v, "2"));
                }
            }
            "--heterozygosity" => priors.snp_heterozygosity = cli.num(key)?,
            "--indel-heterozygosity" => priors.indel_heterozygosity = cli.num(key)?,
            "--heterozygosity-stdev" => priors.heterozygosity_sd = cli.num(key)?,
            "--threads" | "--rust-threads" => threads = cli.num(key)?,
            "-new-qual" | "--use-new-qual-calculator" => {
                if !cli.flag() {
                    return Err(not_yet(key, "false", "true"));
                }
            }
            "--dont-use-dragstr-priors" => {
                cli.flag();
            }
            // These matter only for a GenomicsDB input, or with
            // --input-is-somatic; GATK leaves a GVCF alone with them.
            "--merge-input-intervals"
            | "--genomicsdb-shared-posixfs-optimizations"
            | "--genomicsdb-use-gcs-hdfs-connector"
            | "--genomicsdb-use-bcf-codec" => {
                cli.flag();
            }
            "--genomicsdb-max-alternate-alleles"
            | "--allele-fraction-error"
            | "--somatic-quality-threshold"
            | "-emit-lod"
            | "--tumor-lod-to-emit" => {
                cli.value(key)?;
            }
            _ => return Err(Failure::cli(format!("unsupported argument: {key}"))),
        }
    }
    cli.finish()?;
    let r = common.reference()?.to_path_buf();
    if inputs.is_empty() {
        return Err(Failure::cli("missing -V"));
    }
    let o = common.output()?;
    if max_alt == 0 {
        return Err(Failure::cli("--max-alternate-alleles must be at least 1"));
    }
    let filter = match (filter, starting) {
        (Some(_), true) => {
            return Err(Failure::cli(
                "--variant-output-filtering and --only-output-calls-starting-in-intervals \
                 exclude each other",
            ));
        }
        (None, true) => Some(Within::StartsIn),
        (filter, false) => filter.flatten(),
    };
    let intervals = common.intervals.resolve(&r)?;
    let cfg = JointConfig {
        reference: r,
        inputs,
        output: o.clone(),
        shape: common.shape(filter, intervals.as_deref())?,
        intervals,
        call_conf,
        max_alt_alleles: max_alt,
        priors,
        threads,
        index: common.index.unwrap_or(true),
        progress: common.progress(),
        all_sites,
    };
    let command = common.command("GenotypeGVCFs", args);
    joint::run(&cfg, command.as_deref()).map_err(|e| Failure::cli(e.to_string()))?;
    common.finish(&o)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn message(run: fn(&[String]) -> Result<(), Failure>, args: &[&str]) -> String {
        let args: Vec<String> = args.iter().map(|a| a.to_string()).collect();
        run(&args).unwrap_err().message
    }

    #[test]
    fn mode_option_is_optional() {
        for run in [haplotype_caller, combine_gvcfs, genotype_gvcfs] {
            let without = message(run, &["-O", "out"]);
            assert_eq!(
                message(run, &["--rust-mode", "general", "-O", "out"]),
                without
            );
            assert!(!without.contains("rust-mode"));
            assert!(message(run, &["--rust-mode", "strict"]).contains("unknown mode strict"));
        }
    }

    #[test]
    fn unknown_options_stop() {
        for run in [haplotype_caller, combine_gvcfs, genotype_gvcfs] {
            let text = message(run, &["--rust-experimental", "true"]);
            assert_eq!(text, "unsupported argument: --rust-experimental");
        }
    }

    #[test]
    fn an_option_has_one_value_as_in_gatk() {
        for run in [haplotype_caller, combine_gvcfs, genotype_gvcfs] {
            for twice in [
                &["-O", "a", "-O", "b"][..],
                &["-R", "a", "--reference", "a"],
                &["-OVI", "false", "--create-output-variant-index", "true"],
            ] {
                let text = message(run, twice);
                assert!(text.contains("more than once"), "{text}");
            }
            for fine in [
                &["-L", "a", "-L", "b"][..],
                &["--QUIET", "--QUIET", "true"],
                &["--threads", "2", "--rust-threads", "2"],
            ] {
                assert!(message(run, fine).starts_with("missing"), "{fine:?}");
            }
        }
    }

    #[test]
    fn a_list_of_gvcfs_may_have_any_name() {
        let dir = std::env::temp_dir().join(format!("gatkrs-list-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let taken = |name: &str, text: &[u8]| {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            let mut inputs = Vec::new();
            take_inputs(&mut inputs, path.to_str().unwrap())
                .ok()
                .unwrap();
            if inputs == [path] { None } else { Some(inputs) }
        };
        let two = Some(vec![
            PathBuf::from("a.g.vcf.gz"),
            PathBuf::from("b.g.vcf.gz"),
        ]);
        for name in ["x.list", "x.args", "x.txt", "x"] {
            assert_eq!(taken(name, b"a.g.vcf.gz\nb.g.vcf.gz\n"), two, "{name}");
            assert_eq!(
                taken(name, b"\n# two\r\na.g.vcf.gz\r\nb.g.vcf.gz"),
                two,
                "{name}"
            );
        }
        // GVCFs, damaged ones too, and anything that is not text stay what they are.
        for text in [
            &b"##fileformat=VCFv4.2\n#CHROM\tPOS\n"[..],
            b"#CHROM\tPOS\n",
            b"chr1\t1\t.\tA\t<NON_REF>\n",
            b"\x1f\x8b\x08\x04\x00\x00",
            b"",
        ] {
            assert_eq!(taken("x.g.vcf", text), None);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn options_without_effect_are_taken_and_others_only_at_their_default() {
        let hc = |args: &[String]| {
            let mut all = vec!["-ERC".to_owned(), "GVCF".to_owned()];
            all.extend_from_slice(args);
            haplotype_caller(&all)
        };
        let runs: [super::super::Run; 3] = [hc, combine_gvcfs, genotype_gvcfs];
        for run in runs {
            // These are taken; the run then stops for the missing -R.
            let taken = [
                vec!["--tmp-dir", "/tmp", "--QUIET", "--verbosity", "ERROR"],
                vec!["--java-options", "-Xmx4g", "-jdk-deflater", "false"],
                vec!["--sites-only-vcf-output", "-imr", "OVERLAPPING_ONLY"],
                vec!["--max-variants-per-shard", "0", "-G", "StandardAnnotation"],
                vec!["--add-output-vcf-command-line", "-OVI", "false"],
                vec!["--disable-tool-default-read-filters", "false"],
            ];
            for args in taken {
                assert_eq!(message(run, &args), "missing -R", "{args:?}");
            }
            let text = message(run, &["-G", "AS_StandardAnnotation"]);
            assert!(text.contains("not supported yet"), "{text}");
        }
    }

    #[test]
    fn haplotype_caller_checks_its_options_as_gatk_does() {
        let check = |extra: &[&str]| {
            let mut args = vec!["-ERC", "GVCF", "-I", "x.bam"];
            args.extend(extra);
            message(haplotype_caller, &args)
        };
        assert_eq!(check(&[]), "missing -R");
        assert_eq!(
            check(&["--kmer-size", "15", "--dont-increase-kmer-sizes-for-cycles"]),
            "missing -R"
        );
        assert!(check(&["--min-assembly-region-size", "400"]).contains("<="));
        assert!(check(&["--base-quality-score-threshold", "5"]).contains("at least 6"));
        assert!(check(&["--phred-scaled-global-read-mismapping-rate", "0"]).contains("negative"));
        assert!(check(&["-GQB", "20", "-GQB", "10"]).contains("increase"));
        assert!(check(&["--pcr-indel-model", "SOME"]).contains("CONSERVATIVE"));
        assert!(check(&["--use-new-qual-calculator", "false"]).contains("not supported"));
    }

    #[test]
    fn padding_comes_before_the_rule_for_sets() {
        let fasta = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/rare-cases/parts/ref.fa"
        );
        let get = |include: &[&str], padding, intersection, apart| {
            let args = IntervalArgs {
                include: include.iter().map(|x| x.to_string()).collect(),
                padding,
                intersection,
                apart,
                ..IntervalArgs::default()
            };
            args.resolve(Path::new(fasta)).ok().unwrap().unwrap()
        };
        let two = ["c1:101-200", "c1:221-300"];
        assert_eq!(get(&two, 0, false, false), [(0, 100, 200), (0, 220, 300)]);
        assert_eq!(get(&two, 10, false, false), [(0, 90, 310)]);
        // They meet only once they are padded.
        assert_eq!(get(&two, 15, true, false), [(0, 205, 215)]);
        let touching = ["c1:101-200", "c1:201-300"];
        assert_eq!(get(&touching, 0, false, false), [(0, 100, 300)]);
        assert_eq!(
            get(&touching, 0, false, true),
            [(0, 100, 200), (0, 200, 300)]
        );
    }

    #[test]
    fn intervals_are_joined_padded_and_cut_as_in_gatk() {
        let iv = |v: &[(usize, i64, i64)]| v.to_vec();
        assert_eq!(
            merged(iv(&[(0, 10, 20), (0, 20, 30), (1, 0, 5)])),
            [(0, 10, 30), (1, 0, 5)]
        );
        assert_eq!(pad(iv(&[(0, 5, 20)]), 10, &[25]), [(0, 0, 25)]);
        assert_eq!(
            intersect(&[(0, 0, 100)], &[(0, 50, 150), (1, 0, 9)]),
            [(0, 50, 100)]
        );
        assert_eq!(
            subtract(&[(0, 0, 100)], &[(0, 10, 20), (0, 50, 60)]),
            [(0, 0, 10), (0, 20, 50), (0, 60, 100)]
        );
        assert_eq!(subtract(&[(0, 0, 100)], &[(0, 0, 100)]), []);
        assert!(same_value("0.0", "0") && same_value("all", "ALL") && !same_value("1", "0"));
    }
}
