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
