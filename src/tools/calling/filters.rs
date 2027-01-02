//! The read filters of HaplotypeCaller: `--read-filter`, `--inverted-read-filter`,
//! `--disable-read-filter` and the options that belong to single filters.
use super::{Cli, IntervalArgs, expand};
use crate::Failure;
use gatk_rust::calling::filters::{AmbiguousBases, Filter, Filters};
use std::collections::HashSet;
use std::path::Path;

/// Filters that stand in every run: GATK stops, or calls nonsense, on the reads that
/// they turn down.
const ALWAYS: &[&str] = &[
    "MappedReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter",
    "GoodCigarReadFilter",
    "WellformedReadFilter",
];

/// The other filters that HaplotypeCaller has by itself.
const DEFAULT: &[&str] = &[
    "MappingQualityReadFilter",
    "MappingQualityAvailableReadFilter",
    "NotSecondaryAlignmentReadFilter",
    "NotDuplicateReadFilter",
    "PassesVendorQualityCheckReadFilter",
];

/// Filters of GATK that say nothing new of a read that passes those of `ALWAYS`.
const IMPLIED: &[&str] = &[
    "CigarContainsNoNOperator",
    "HasReadGroupReadFilter",
    "MatchingBasesAndQualsReadFilter",
    "ReadLengthEqualsCigarLengthReadFilter",
    "SeqIsStoredReadFilter",
    "ValidAlignmentEndReadFilter",
    "ValidAlignmentStartReadFilter",
    "AlignmentAgreesWithHeaderReadFilter",
];

/// Filters of GATK that gatkrs does not have.
const MISSING: &[&str] = &[
    "FlowBasedTPAttributeSymetricReadFilter",
    "FlowBasedTPAttributeValidReadFilter",
    "HmerQualitySymetricReadFilter",
    "JexlExpressionReadTagValueFilter",
    "LibraryReadFilter",
    "NonChimericOriginalAlignmentReadFilter",
    "NotOpticalDuplicateReadFilter",
    "PlatformReadFilter",
    "PlatformUnitReadFilter",
    "ReadGroupBlackListReadFilter",
    "ReadGroupHasFlowOrderReadFilter",
    "ReadGroupReadFilter",
    "ReadTagValueFilter",
    "SampleReadFilter",
    "WellformedFlowBasedReadFilter",
];

pub(super) struct ReadFilterArgs {
    enabled: Vec<String>,
    inverted: Vec<String>,
    disabled: Vec<String>,
    no_defaults: bool,
    /// The options given, each with the filter that it belongs to.
    given: Vec<(String, &'static str)>,
    min_mapq: i32,
    max_mapq: Option<i32>,
    ambiguous: AmbiguousBases,
    fragment: (i32, i32),
    max_clipped: i32,
    keep_intervals: Vec<String>,
    mate_distance: i32,
    min_aligned: i32,
    one_end: bool,
    min_length: i32,
    max_length: i32,
    names: HashSet<Vec<u8>>,
    reverse: bool,
    soft_clipped: (f64, bool),
}

impl Default for ReadFilterArgs {
    /// GATK's.
    fn default() -> Self {
        Self {
            enabled: Vec::new(),
            inverted: Vec::new(),
            disabled: Vec::new(),
            no_defaults: false,
            given: Vec::new(),
            min_mapq: 20,
            max_mapq: None,
            ambiguous: AmbiguousBases::Share(0.05),
            fragment: (0, 1_000_000),
            max_clipped: 1000,
            keep_intervals: Vec::new(),
            mate_distance: 1000,
            min_aligned: 30,
            one_end: false,
            min_length: 1,
            max_length: i32::MAX,
            names: HashSet::new(),
            reverse: false,
            soft_clipped: (1.0, false),
        }
    }
}

impl ReadFilterArgs {
    pub fn take(&mut self, key: &str, cli: &mut Cli) -> Result<bool, Failure> {
        let of = match key {
            "-RF" | "--read-filter" => {
                self.enabled.extend(expand(cli.value(key)?)?);
                return Ok(true);
            }
            "-XRF" | "--inverted-read-filter" => {
                self.inverted.extend(expand(cli.value(key)?)?);
                return Ok(true);
            }
            "-DF" | "--disable-read-filter" => {
                self.disabled.extend(expand(cli.value(key)?)?);
                return Ok(true);
            }
            "--disable-tool-default-read-filters" => {
                self.no_defaults = cli.flag();
                return Ok(true);
            }
            "-mmq" | "--minimum-mapping-quality" => {
                self.min_mapq = cli.num(key)?;
                "MappingQualityReadFilter"
            }
            "--maximum-mapping-quality" => {
                self.max_mapq = Some(cli.num(key)?);
                "MappingQualityReadFilter"
            }
            "--ambig-filter-frac" => {
                self.ambiguous = AmbiguousBases::Share(cli.num(key)?);
                "AmbiguousBaseReadFilter"
            }
            "--ambig-filter-bases" => {
                self.ambiguous = AmbiguousBases::Number(cli.num(key)?);
                "AmbiguousBaseReadFilter"
            }
            "--min-fragment-length" => {
                self.fragment.0 = cli.num(key)?;
                "FragmentLengthReadFilter"
            }
            "--max-fragment-length" => {
                self.fragment.1 = cli.num(key)?;
                "FragmentLengthReadFilter"
            }
            "--max-clipped-bases" => {
                self.max_clipped = cli.num(key)?;
                "ExcessiveEndClippedReadFilter"
            }
            "--keep-intervals" => {
                self.keep_intervals.push(cli.value(key)?.to_owned());
                "IntervalOverlapReadFilter"
            }
            "--mate-too-distant-length" => {
                self.mate_distance = cli.num(key)?;
                "MateDistantReadFilter"
            }
            "--filter-too-short" => {
                self.min_aligned = cli.num(key)?;
                "OverclippedReadFilter"
            }
            "--dont-require-soft-clips-both-ends" => {
                self.one_end = cli.flag();
                "OverclippedReadFilter"
            }
            "--min-read-length" => {
                self.min_length = cli.num(key)?;
                "ReadLengthReadFilter"
            }
            "--max-read-length" => {
                self.max_length = cli.num(key)?;
                "ReadLengthReadFilter"
            }
            "--read-name" => {
                let names = expand(cli.value(key)?)?.into_iter();
                self.names.extend(names.map(String::into_bytes));
                "ReadNameReadFilter"
            }
            "--keep-reverse-strand-only" => {
                self.reverse = cli.flag();
                "ReadStrandFilter"
            }
            "--max-soft-clipped-ratio" => {
                self.soft_clipped = (cli.num(key)?, false);
                "SoftClippedReadFilter"
            }
            "--max-soft-clipped-leading-trailing-ratio" => {
                self.soft_clipped = (cli.num(key)?, true);
                "SoftClippedReadFilter"
            }
            _ => return Ok(false),
        };
        self.given.push((key.to_owned(), of));
        Ok(true)
    }

    /// The filter of this name, or nothing if GATK has none.
    fn filter(&self, name: &str, reference: &Path) -> Result<Option<Filter>, Failure> {
        let needs = |options: &[&str]| {
            let mut given = self.given.iter().map(|x| x.0.as_str());
            match given.any(|x| options.contains(&x)) {
                true => Ok(()),
                false => Err(Failure::cli(format!(
                    "{name} needs {}",
                    options.join(" or ")
                ))),
            }
        };
        Ok(Some(match name {
            "AllowAllReadsReadFilter" => Filter::AllowAll,
            "AmbiguousBaseReadFilter" => Filter::AmbiguousBase(self.ambiguous),
            "ExcessiveEndClippedReadFilter" => Filter::ExcessiveEndClipped(self.max_clipped),
            "FirstOfPairReadFilter" => Filter::FirstOfPair,
            "FragmentLengthReadFilter" => Filter::FragmentLength {
                min: self.fragment.0,
                max: self.fragment.1,
            },
            "IntervalOverlapReadFilter" => {
                needs(&["--keep-intervals"])?;
                let intervals = IntervalArgs {
                    include: self.keep_intervals.clone(),
                    ..IntervalArgs::default()
                };
                Filter::IntervalOverlap(intervals.resolve(reference)?.unwrap_or_default())
            }
            "MappingQualityReadFilter" => Filter::MappingQuality {
                min: self.min_mapq,
                max: self.max_mapq,
            },
            "MappingQualityAvailableReadFilter" => Filter::MappingQualityAvailable,
            "MappingQualityNotZeroReadFilter" => Filter::MappingQuality { min: 1, max: None },
            "MateDifferentStrandReadFilter" => Filter::MateDifferentStrand,
            "MateDistantReadFilter" => Filter::MateDistant(self.mate_distance),
            "MateOnSameContigOrNoMappedMateReadFilter" => Filter::MateOnSameContigOrNoMappedMate,
            "MateUnmappedAndUnmappedReadFilter" => Filter::MateUnmappedAndUnmapped,
            "NonZeroFragmentLengthReadFilter" => Filter::NonZeroFragmentLength,
            "NotDuplicateReadFilter" => Filter::NotDuplicate,
            "NotProperlyPairedReadFilter" => Filter::NotProperlyPaired,
            "NotSecondaryAlignmentReadFilter" => Filter::NotSecondaryAlignment,
            "NotSupplementaryAlignmentReadFilter" => Filter::NotSupplementaryAlignment,
            "OverclippedReadFilter" => Filter::Overclipped {
                min_aligned: self.min_aligned,
                one_end: self.one_end,
            },
            "PairedReadFilter" => Filter::Paired,
            "PassesVendorQualityCheckReadFilter" => Filter::PassesVendorQualityCheck,
            "PrimaryLineReadFilter" => Filter::PrimaryLine,
            "ProperlyPairedReadFilter" => Filter::ProperlyPaired,
            "ReadLengthReadFilter" => {
                needs(&["--max-read-length"])?;
                Filter::ReadLength {
                    min: self.min_length,
                    max: self.max_length,
                }
            }
            "ReadNameReadFilter" => {
                needs(&["--read-name"])?;
                Filter::ReadName(self.names.clone())
            }
            "ReadStrandFilter" => {
                needs(&["--keep-reverse-strand-only"])?;
                Filter::ReadStrand(self.reverse)
            }
            "SecondOfPairReadFilter" => Filter::SecondOfPair,
            "SoftClippedReadFilter" => {
                let either = [
                    "--max-soft-clipped-ratio",
                    "--max-soft-clipped-leading-trailing-ratio",
                ];
                needs(&either)?;
                Filter::SoftClipped {
                    ratio: self.soft_clipped.0,
                    only_ends: self.soft_clipped.1,
                }
            }
            name if ALWAYS.contains(&name) || IMPLIED.contains(&name) => Filter::AllowAll,
            name if MISSING.contains(&name) => {
                return Err(Failure::cli(format!(
                    "the read filter {name} is not supported"
                )));
            }
            _ => return Ok(None),
        }))
    }

    /// The filters to work with. Stops where GATK does.
    pub fn resolve(&self, reference: &Path) -> Result<Filters, Failure> {
        let bad = |text: String| Err(Failure::cli(text));
        for (names, how) in [(&self.enabled, "enabled"), (&self.disabled, "disabled")] {
            let mut seen = HashSet::new();
            if let Some(name) = names.iter().find(|x| !seen.insert(*x)) {
                return bad(format!("the read filter {name} is {how} more than once"));
            }
        }
        let used = || self.enabled.iter().chain(&self.inverted);
        if let Some(name) = used().find(|x| self.disabled.contains(x)) {
            return bad(format!(
                "the read filter {name} is both enabled and disabled"
            ));
        }
        if let Some(name) = self.enabled.iter().find(|x| self.inverted.contains(x)) {
            return bad(format!(
                "the read filter {name} is both enabled and inverted"
            ));
        }
        let own = |name: &str| DEFAULT.contains(&name) || ALWAYS.contains(&name);
        for name in &self.disabled {
            if ALWAYS.contains(&name.as_str()) {
                return bad(format!(
                    "-DF {name}: gatkrs cannot work on reads that are not aligned or make no \
                     sense, and GATK stops on many of them"
                ));
            }
            if !own(name) {
                // Nothing to disable, but it has to be one of GATK's.
                let known = self.filter(name, reference);
                if known.is_ok_and(|x| x.is_none()) {
                    return bad(format!("unknown read filter {name}"));
                }
                eprintln!("warning: -DF {name}: HaplotypeCaller does not have this read filter on");
            }
        }
        if let Some(name) = ALWAYS
            .iter()
            .find(|x| self.no_defaults && !self.enabled.iter().any(|name| name == *x))
        {
            return bad(format!(
                "--disable-tool-default-read-filters needs -RF {name}: gatkrs cannot work on \
                 reads that are not aligned or make no sense, and GATK stops on many of them"
            ));
        }
        let inverted = |x: &&String| {
            let name = x.as_str();
            ALWAYS.contains(&name)
                || IMPLIED.contains(&name)
                || !self.no_defaults && DEFAULT.contains(&name)
        };
        if let Some(name) = self.inverted.iter().find(inverted) {
            return bad(format!(
                "-XRF {name}: HaplotypeCaller needs this read filter as it is"
            ));
        }
        // GATK stops with a NullPointerException.
        let name = "IntervalOverlapReadFilter";
        if self.inverted.iter().any(|x| x == name) {
            return bad(format!("-XRF {name}: GATK cannot invert this read filter"));
        }
        for (option, of) in &self.given {
            if !used().any(|x| x == of) && !own(of) {
                return bad(format!("{option} needs -RF {of}"));
            }
        }
        let given = |x: &str| self.given.iter().any(|y| y.0 == x);
        for (a, b) in [
            ("--ambig-filter-frac", "--ambig-filter-bases"),
            (
                "--max-soft-clipped-ratio",
                "--max-soft-clipped-leading-trailing-ratio",
            ),
        ] {
            if given(a) && given(b) {
                return bad(format!("{a} and {b} exclude each other"));
            }
        }
        let defaults = (DEFAULT.iter().copied())
            .filter(|x| !self.no_defaults && !self.disabled.iter().any(|y| y == x));
        let enabled = defaults.chain(self.enabled.iter().map(String::as_str));
        let all = enabled.map(|x| (x, false));
        let all = all.chain(self.inverted.iter().map(|x| (x.as_str(), true)));
        let all = all.map(|(name, inverted)| {
            let found = self.filter(name, reference)?;
            let found = found.ok_or_else(|| Failure::cli(format!("unknown read filter {name}")));
            Ok((found?, inverted))
        });
        Ok(Filters::new(all.collect::<Result<Vec<_>, Failure>>()?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Why `args` are refused, or nothing.
    fn refused(args: &str) -> Option<String> {
        let args: Vec<String> = args.split(' ').map(str::to_owned).collect();
        let mut cli = Cli::new(&args);
        let mut filters = ReadFilterArgs::default();
        while let Some(key) = cli.next() {
            assert!(matches!(filters.take(key, &mut cli), Ok(true)), "{key}");
        }
        let resolved = filters.resolve(Path::new("none.fa"));
        resolved.err().map(|e| e.message)
    }

    #[test]
    fn read_filters_are_checked_as_in_gatk() {
        for fine in [
            "-DF NotDuplicateReadFilter",
            "-RF PairedReadFilter -XRF MateDistantReadFilter",
            "-DF NotDuplicateReadFilter -RF ReadLengthReadFilter --max-read-length 90",
            "-RF NotDuplicateReadFilter",
            "--minimum-mapping-quality 0",
            "-DF PairedReadFilter",
        ] {
            assert_eq!(refused(fine), None, "{fine}");
        }
        for (args, why) in [
            ("-RF Nonsense", "unknown read filter Nonsense"),
            ("-DF Nonsense", "unknown read filter Nonsense"),
            ("-RF SampleReadFilter", "not supported"),
            ("-DF MappedReadFilter", "cannot work"),
            ("--disable-tool-default-read-filters", "needs -RF"),
            (
                "-RF PairedReadFilter -RF PairedReadFilter",
                "more than once",
            ),
            ("-RF PairedReadFilter -DF PairedReadFilter", "both"),
            ("-RF PairedReadFilter -XRF PairedReadFilter", "both"),
            ("-XRF NotDuplicateReadFilter", "as it is"),
            ("-XRF IntervalOverlapReadFilter", "cannot invert"),
            ("-RF ReadLengthReadFilter", "needs --max-read-length"),
            ("--max-read-length 90", "needs -RF ReadLengthReadFilter"),
        ] {
            let message = refused(args).unwrap_or_default();
            assert!(message.contains(why), "{args}: {message}");
        }
    }
}
