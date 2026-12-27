//! The options of MarkDuplicates, with GATK's names and defaults.
use crate::{Failure, options::boolean};

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Tagging {
    DontTag,
    OpticalOnly,
    All,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Scoring {
    BaseQualities,
    ReferenceLength,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Order {
    Coordinate,
    Queryname,
}

pub(super) struct Options {
    pub input: String,
    pub output: String,
    pub metrics: String,
    pub reference: Option<String>,
    pub remove_duplicates: bool,
    pub remove_sequencing_duplicates: bool,
    pub tagging: Tagging,
    pub clear_dt: bool,
    pub add_pg_tag: bool,
    pub tag_sets: bool,
    /// READ_NAME_REGEX is not null.
    pub optical: bool,
    pub distance: i32,
    pub max_optical_set: i64,
    pub scoring: Scoring,
    pub assume_order: Option<Order>,
    pub program_id: Option<String>,
    pub program_version: Option<String>,
    pub program_command_line: Option<String>,
    pub program_name: String,
    pub comments: Vec<String>,
    pub create_index: bool,
    pub create_md5: bool,
    pub compression: u32,
}

/// Picard's default READ_NAME_REGEX, as GATK prints it.
pub(super) const DEFAULT_REGEX: &str =
    "<optimized capture of last three ':' separated fields as numeric values>";

/// Options that only tune memory, temporary files or logging in GATK.
const NO_EFFECT: &[&str] = &[
    "--TMP_DIR",
    "--MAX_RECORDS_IN_RAM",
    "--SORTING_COLLECTION_SIZE_RATIO",
    "--MAX_FILE_HANDLES_FOR_READ_ENDS_MAP",
    "-MAX_FILE_HANDLES",
    "--MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP",
    "-MAX_SEQS",
    "--VERBOSITY",
    "--QUIET",
    "--USE_JDK_DEFLATER",
    "-use_jdk_deflater",
    "--USE_JDK_INFLATER",
    "-use_jdk_inflater",
    "--VALIDATION_STRINGENCY",
];

/// Options of GATK that change the result and are not supported, with the
/// value that means "off".
const UNSUPPORTED: &[(&str, &str)] = &[
    ("--BARCODE_TAG", "null"),
    ("--READ_ONE_BARCODE_TAG", "null"),
    ("--READ_TWO_BARCODE_TAG", "null"),
    ("--MOLECULAR_IDENTIFIER_TAG", "null"),
    ("--DUPLEX_UMI", "false"),
    ("--FLOW_MODE", "false"),
    ("--FLOW_QUALITY_SUM_STRATEGY", "false"),
    ("--FLOW_USE_END_IN_UNPAIRED_READS", "false"),
    ("--FLOW_USE_UNPAIRED_CLIPPED_END", "false"),
    ("--FLOW_Q_IS_KNOWN_END", "false"),
];

fn value<'a>(args: &'a [String], i: &mut usize, key: &str) -> Result<&'a str, Failure> {
    *i += 1;
    args.get(*i)
        .map(String::as_str)
        .ok_or_else(|| Failure::cli(format!("{key}: missing value")))
}

/// A boolean option: its value, or true when the next word is not a value.
fn flag(args: &[String], i: &mut usize) -> Result<bool, Failure> {
    match args.get(*i + 1) {
        Some(v) if v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false") => {
            *i += 1;
            boolean(v)
        }
        _ => Ok(true),
    }
}

fn nullable(text: &str) -> Option<String> {
    (text != "null").then(|| text.to_owned())
}

fn number<T: std::str::FromStr>(key: &str, text: &str) -> Result<T, Failure> {
    text.parse()
        .map_err(|_| Failure::cli(format!("{key}: invalid number {text}")))
}

impl Options {
    pub(super) fn parse(args: &[String]) -> Result<Self, Failure> {
        let mut o = Options {
            input: String::new(),
            output: String::new(),
            metrics: String::new(),
            reference: None,
            remove_duplicates: false,
            remove_sequencing_duplicates: false,
            tagging: Tagging::DontTag,
            clear_dt: true,
            add_pg_tag: true,
            tag_sets: false,
            optical: true,
            distance: 100,
            max_optical_set: 300_000,
            scoring: Scoring::BaseQualities,
            assume_order: None,
            program_id: Some("MarkDuplicates".into()),
            program_version: None,
            program_command_line: None,
            program_name: "MarkDuplicates".into(),
            comments: Vec::new(),
            create_index: false,
            create_md5: false,
            compression: 2,
        };
        let mut inputs = Vec::new();
        let mut assume_sorted = false;
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            match key {
                "-I" | "--INPUT" => inputs.push(value(args, &mut i, key)?.to_owned()),
                "-O" | "--OUTPUT" => o.output = value(args, &mut i, key)?.to_owned(),
                "-M" | "--METRICS_FILE" => o.metrics = value(args, &mut i, key)?.to_owned(),
                "-R" | "--REFERENCE_SEQUENCE" => {
                    o.reference = nullable(value(args, &mut i, key)?);
                }
                "--REMOVE_DUPLICATES" => o.remove_duplicates = flag(args, &mut i)?,
                "--REMOVE_SEQUENCING_DUPLICATES" => {
                    o.remove_sequencing_duplicates = flag(args, &mut i)?;
                }
                "--CLEAR_DT" => o.clear_dt = flag(args, &mut i)?,
                "--ADD_PG_TAG_TO_READS" => o.add_pg_tag = flag(args, &mut i)?,
                "--TAG_DUPLICATE_SET_MEMBERS" => o.tag_sets = flag(args, &mut i)?,
                "--CREATE_INDEX" => o.create_index = flag(args, &mut i)?,
                "--CREATE_MD5_FILE" => o.create_md5 = flag(args, &mut i)?,
                "-AS" | "--ASSUME_SORTED" => assume_sorted = flag(args, &mut i)?,
                "--TAGGING_POLICY" => {
                    o.tagging = match value(args, &mut i, key)? {
                        "DontTag" => Tagging::DontTag,
                        "OpticalOnly" => Tagging::OpticalOnly,
                        "All" => Tagging::All,
                        v => return Err(Failure::cli(format!("{key}: unknown value {v}"))),
                    };
                }
                "--READ_NAME_REGEX" => {
                    let v = value(args, &mut i, key)?;
                    o.optical = match v {
                        "null" => false,
                        DEFAULT_REGEX => true,
                        _ => {
                            return Err(Failure::from(
                                "--READ_NAME_REGEX: only the default and null are supported",
                            ));
                        }
                    };
                }
                "--OPTICAL_DUPLICATE_PIXEL_DISTANCE" => {
                    o.distance = number(key, value(args, &mut i, key)?)?;
                }
                "--MAX_OPTICAL_DUPLICATE_SET_SIZE" => {
                    o.max_optical_set = number(key, value(args, &mut i, key)?)?;
                }
                "-DS" | "--DUPLICATE_SCORING_STRATEGY" => {
                    o.scoring = match value(args, &mut i, key)? {
                        "SUM_OF_BASE_QUALITIES" => Scoring::BaseQualities,
                        "TOTAL_MAPPED_REFERENCE_LENGTH" => Scoring::ReferenceLength,
                        v => {
                            return Err(Failure::from(format!(
                                "{key}: {v} is not supported; SUM_OF_BASE_QUALITIES and \
                                 TOTAL_MAPPED_REFERENCE_LENGTH are"
                            )));
                        }
                    };
                }
                "-ASO" | "--ASSUME_SORT_ORDER" => {
                    o.assume_order = match value(args, &mut i, key)? {
                        "null" => None,
                        "coordinate" => Some(Order::Coordinate),
                        "queryname" => Some(Order::Queryname),
                        v => {
                            return Err(Failure::from(format!(
                                "{key}: the input must be in coordinate or queryname order, not {v}"
                            )));
                        }
                    };
                }
                "-PG" | "--PROGRAM_RECORD_ID" => o.program_id = nullable(value(args, &mut i, key)?),
                "-PG_VERSION" | "--PROGRAM_GROUP_VERSION" => {
                    o.program_version = nullable(value(args, &mut i, key)?);
                }
                "-PG_COMMAND" | "--PROGRAM_GROUP_COMMAND_LINE" => {
                    o.program_command_line = nullable(value(args, &mut i, key)?);
                }
                "-PG_NAME" | "--PROGRAM_GROUP_NAME" => {
                    o.program_name = value(args, &mut i, key)?.to_owned();
                }
                "-CO" | "--COMMENT" => o.comments.push(value(args, &mut i, key)?.to_owned()),
                "--COMPRESSION_LEVEL" => {
                    o.compression = number(key, value(args, &mut i, key)?)?;
                    if o.compression > 9 {
                        return Err(Failure::cli("--COMPRESSION_LEVEL must be 0 to 9"));
                    }
                }
                _ if NO_EFFECT.contains(&key) => {
                    value(args, &mut i, key)?;
                }
                _ => {
                    if let Some((_, off)) = UNSUPPORTED.iter().find(|(name, _)| *name == key) {
                        let v = value(args, &mut i, key)?;
                        if !v.eq_ignore_ascii_case(off) {
                            return Err(Failure::from(format!("{key} is not supported")));
                        }
                    } else if key == "--FLOW_DUP_STRATEGY" || key.starts_with("--FLOW_") {
                        return Err(Failure::from(format!("{key} is not supported")));
                    } else {
                        return Err(Failure::cli(format!(
                            "unsupported MarkDuplicates option: {key}"
                        )));
                    }
                }
            }
            i += 1;
        }
        match inputs.len() {
            1 => o.input = inputs.pop().expect("one"),
            0 => return Err(Failure::cli("MarkDuplicates needs an input: -I in.bam")),
            _ => return Err(Failure::from("only one input (-I) is supported")),
        }
        if o.output.is_empty() || o.metrics.is_empty() {
            return Err(Failure::cli(
                "MarkDuplicates needs -O out.bam and -M metrics.txt",
            ));
        }
        let lower = o.output.to_ascii_lowercase();
        if lower.ends_with(".sam") || lower.ends_with(".cram") {
            return Err(Failure::from("only BAM output is supported"));
        }
        if assume_sorted {
            if o.assume_order.is_some() {
                return Err(Failure::cli(
                    "--ASSUME_SORTED and --ASSUME_SORT_ORDER exclude each other",
                ));
            }
            o.assume_order = Some(Order::Coordinate);
        }
        Ok(o)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(text: &str) -> Vec<String> {
        text.split_whitespace().map(String::from).collect()
    }

    #[test]
    fn reads_gatk_names_and_booleans() {
        let o = Options::parse(&args(
            "-I a.bam -O b.bam -M m.txt --REMOVE_DUPLICATES --CREATE_INDEX true \
             --TMP_DIR /tmp --READ_NAME_REGEX null --TAGGING_POLICY All",
        ))
        .unwrap();
        assert!(o.remove_duplicates && o.create_index && !o.optical);
        assert_eq!(o.tagging, Tagging::All);
        assert!(Options::parse(&args("-I a.bam -O b.bam -M m --BARCODE_TAG BX")).is_err());
        assert!(Options::parse(&args("-I a.bam -O b.bam -M m --BARCODE_TAG null")).is_ok());
        assert!(Options::parse(&args("-I a.bam -I c.bam -O b.bam -M m")).is_err());
        assert!(Options::parse(&args("-I a.bam -O b.sam -M m")).is_err());
        assert!(Options::parse(&args("-I a.bam -O b.bam -M m --what x")).is_err());
    }
}
