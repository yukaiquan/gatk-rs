//! Reading the options that several tools share.
use crate::{
    Failure,
    interval::{self, Interval, IntervalSet},
};

/// Store the value of an option that may be given once.
pub(crate) fn once<T>(slot: &mut Option<T>, value: T, duplicate: &str) -> Result<(), Failure> {
    match slot.replace(value) {
        Some(_) => Err(Failure::cli(duplicate)),
        None => Ok(()),
    }
}

/// `true` or `false`, in any case as GATK takes them.
pub(crate) fn boolean(value: &str) -> Result<bool, Failure> {
    match value.to_ascii_lowercase().as_str() {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(Failure::cli("expected boolean")),
    }
}

/// `-L`, `-XL`, `-ip`, `-ixp` and `-isr`.
#[derive(Default)]
pub(crate) struct IntervalOptions {
    regions: Vec<Interval>,
    /// The regions of each `-L`, for `-isr INTERSECTION`.
    groups: Vec<Vec<Interval>>,
    exclusions: Vec<Interval>,
    intersection: Option<bool>,
    padding: Option<i32>,
    exclusion_padding: Option<i32>,
}

impl IntervalOptions {
    /// Take the option at `args[*i]` with its value and move `i` past them.
    /// Return false, and leave `i` alone, if it is not an interval option.
    pub(crate) fn take(&mut self, args: &[String], i: &mut usize) -> Result<bool, Failure> {
        let value = args.get(*i + 1).map(String::as_str);
        match args[*i].as_str() {
            "-isr" | "--interval-set-rule" => {
                if self.intersection.is_some() {
                    return Err(Failure::cli("duplicate interval set rule"));
                }
                self.intersection = Some(match value {
                    Some("UNION") => false,
                    Some("INTERSECTION") => true,
                    _ => {
                        return Err(Failure::cli(
                            "interval set rule must be UNION or INTERSECTION",
                        ));
                    }
                });
            }
            "-L" | "--intervals" => {
                let regions = Self::regions(value)?;
                self.groups.push(regions.clone());
                self.regions.extend(regions);
            }
            "-XL" | "--exclude-intervals" => self.exclusions.extend(Self::regions(value)?),
            // GATK merges no intervals that only touch with OVERLAPPING_ONLY, but a
            // VCF record that spans both is still visited once, so the output is the same.
            "-imr" | "--interval-merging-rule" => match value {
                Some("ALL" | "OVERLAPPING_ONLY") => {}
                _ => {
                    return Err(Failure::cli(
                        "interval merging rule must be ALL or OVERLAPPING_ONLY",
                    ));
                }
            },
            "-ip" | "--interval-padding" => Self::pad(&mut self.padding, value)?,
            "-ixp" | "--interval-exclusion-padding" => {
                Self::pad(&mut self.exclusion_padding, value)?;
            }
            _ => return Ok(false),
        }
        *i += 2;
        Ok(true)
    }

    fn regions(value: Option<&str>) -> Result<Vec<Interval>, Failure> {
        interval::from_argument(value.ok_or_else(|| Failure::cli("missing interval value"))?)
    }

    fn pad(slot: &mut Option<i32>, value: Option<&str>) -> Result<(), Failure> {
        if slot.is_some() {
            return Err(Failure::cli("duplicate interval padding argument"));
        }
        *slot = Some(
            value
                .ok_or_else(|| Failure::cli("missing interval padding"))?
                .parse()
                .map_err(|_| Failure::cli("interval padding must be a signed 32-bit integer"))?,
        );
        Ok(())
    }

    /// The intervals to visit, or none for the whole file.
    pub(crate) fn finish(self) -> Option<IntervalSet> {
        if self.regions.is_empty() && self.exclusions.is_empty() {
            return None;
        }
        Some(
            IntervalSet::new(self.regions)
                .with_intersection(self.groups, self.intersection.unwrap_or(false))
                .with_padding(self.padding.unwrap_or(0))
                .with_exclusions(self.exclusions, self.exclusion_padding.unwrap_or(0)),
        )
    }
}

/// Options that change nothing in what GATK writes: logging, memory,
/// temporary files, cloud access and the Java runtime. Each takes a value.
pub(crate) const NO_EFFECT: &[&str] = &[
    "--tmp-dir",
    "--verbosity",
    "--seconds-between-progress-updates",
    "--cloud-prefetch-buffer",
    "-CPB",
    "--cloud-index-prefetch-buffer",
    "-CIPB",
    "--gcs-max-retries",
    "-gcs-retries",
    "--gcs-project-for-requester-pays",
    "--java-options",
];

/// Boolean options that change nothing in what GATK writes.
pub(crate) const NO_EFFECT_FLAGS: &[&str] = &[
    "--QUIET",
    "--use-jdk-deflater",
    "-jdk-deflater",
    "--use-jdk-inflater",
    "-jdk-inflater",
    "--disable-bam-index-caching",
    "-DBIC",
    // Settings of a BAM, CRAM or SAM output, which none of the commands that
    // take them writes (HaplotypeCaller only with --bam-output, which gatkrs
    // does not have).
    "--add-output-sam-program-record",
    "--create-output-bam-index",
    "-OBI",
    "--create-output-bam-md5",
    "-OBM",
];

/// Options of GATK's engine that the commands reading VCF files and BAM files
/// have, with GATK's default. Given with that value they change nothing and are
/// left out; with another value the command itself decides, and refuses those
/// it does not have.
pub(crate) const ENGINE_DEFAULTS: &[(&[&str], &str)] = &[
    (&["--read-validation-stringency", "-VS"], "SILENT"),
    (&["--interval-merging-rule", "-imr"], "ALL"),
    (&["--max-variants-per-shard"], "0"),
    (&["--output-cram-version"], "3.1"),
    (&["--interval-padding", "-ip"], "0"),
    (&["--interval-exclusion-padding", "-ixp"], "0"),
    (&["--interval-set-rule", "-isr"], "UNION"),
    (&["--create-output-variant-md5", "-OVM"], "false"),
    (&["--lenient", "-LE"], "false"),
    (&["--disable-sequence-dictionary-validation"], "false"),
    (&["--disable-tool-default-read-filters"], "false"),
];

/// The arguments without the options of [`ENGINE_DEFAULTS`] that are given
/// with GATK's default value.
pub(crate) fn without_defaults(args: &[String]) -> Vec<String> {
    let mut kept = Vec::with_capacity(args.len());
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        let default = ENGINE_DEFAULTS
            .iter()
            .find(|(names, _)| names.contains(&key));
        match (default, args.get(i + 1)) {
            (Some((_, default)), Some(value)) if same_value(value, default) => i += 2,
            _ => {
                kept.push(args[i].clone());
                i += 1;
            }
        }
    }
    kept
}

/// Whether `given` is GATK's default `default`: the same text, or for a
/// number the same number.
pub(crate) fn same_value(given: &str, default: &str) -> bool {
    given.eq_ignore_ascii_case(default)
        || matches!(
            (given.parse::<f64>(), default.parse::<f64>()),
            (Ok(a), Ok(b)) if a == b
        )
}

/// The arguments without the options of [`NO_EFFECT`] and [`NO_EFFECT_FLAGS`],
/// for the commands of GATK's engine that do not read them themselves.
pub(crate) fn without_no_effect(args: &[String]) -> Vec<String> {
    let mut kept = Vec::with_capacity(args.len());
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        if NO_EFFECT.contains(&key) {
            i += 2;
        } else if NO_EFFECT_FLAGS.contains(&key) {
            i += 1;
            if args
                .get(i)
                .is_some_and(|v| v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false"))
            {
                i += 1;
            }
        } else {
            kept.push(args[i].clone());
            i += 1;
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_without_effect_are_left_out() {
        let args: Vec<String> = [
            "-V",
            "a.vcf",
            "--tmp-dir",
            "/t",
            "--QUIET",
            "-O",
            "b",
            "-jdk-deflater",
            "true",
            "--verbosity",
            "ERROR",
            "--use-jdk-inflater",
        ]
        .map(String::from)
        .to_vec();
        assert_eq!(without_no_effect(&args), ["-V", "a.vcf", "-O", "b"]);
    }

    #[test]
    fn options_at_their_default_are_left_out() {
        let args: Vec<String> = [
            "-V",
            "a.vcf",
            "-ip",
            "0",
            "-imr",
            "ALL",
            "--lenient",
            "false",
            "-ixp",
            "10",
            "-LE",
        ]
        .map(String::from)
        .to_vec();
        assert_eq!(
            without_defaults(&args),
            ["-V", "a.vcf", "-ixp", "10", "-LE"]
        );
    }
}
