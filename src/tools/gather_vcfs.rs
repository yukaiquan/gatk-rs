//! Joins ordered VCF parts record by record; no coordinate sorting or allele merging.
//! The memory it needs does not grow with the files.
use crate::{
    Failure, interval,
    options::boolean,
    vcf::{
        self,
        canonical::Canonical,
        output::Output,
        scan::{VcfEvent, visit_vcf},
    },
};
use std::{
    collections::{BTreeSet, HashMap},
    io::{BufRead, BufReader, Cursor, Read},
    path::{Path, PathBuf},
};
/// An error of the Picard part of GATK: exit status 4.
fn picard(message: impl Into<String>) -> Failure {
    Failure {
        code: 4,
        message: message.into(),
    }
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    let result = gather(args);
    match &result {
        Ok(()) => println!("Tool returned:\n0"),
        Err(e) if e.code == 4 => println!("Tool returned:\n1"),
        _ => {}
    }
    result
}
struct Options {
    inputs: Vec<PathBuf>,
    output: PathBuf,
    /// `COMPRESSION_LEVEL`
    level: u32,
    /// `REORDER_INPUT_BY_FIRST_VARIANT`
    reorder: bool,
}

/// Picard options that change nothing in the gathered VCF: logging, memory,
/// temporary files, the Java runtime, SAM validation, and three that
/// GatherVcfs takes but does not use for a VCF (it writes no MD5 file and no
/// comment, and reads no reference).
const NO_EFFECT: &[&str] = &[
    "TMP_DIR",
    "VERBOSITY",
    "QUIET",
    "MAX_RECORDS_IN_RAM",
    "USE_JDK_DEFLATER",
    "use_jdk_deflater",
    "USE_JDK_INFLATER",
    "use_jdk_inflater",
    "VALIDATION_STRINGENCY",
    "CREATE_MD5_FILE",
    "COMMENT",
    "CO",
    "REFERENCE_SEQUENCE",
    "R",
];

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut inputs, mut output, mut index) = (Vec::new(), None, None);
        let (mut level, mut reorder) = (None, None);
        // Picard's old syntax is KEY=value, the new one --KEY value.
        let legacy = args
            .first()
            .is_some_and(|s| !s.starts_with('-') && s.contains('='));
        let mut args = args.iter();
        while let Some(arg) = args.next() {
            let mixed = || picard("do not mix legacy and modern arguments");
            let (key, value) = if legacy {
                arg.split_once('=').ok_or_else(mixed)?
            } else if arg.starts_with('-') {
                let value = args.next().ok_or_else(|| picard("missing argument"))?;
                (arg.as_str(), value.as_str())
            } else {
                return Err(mixed());
            };
            match key {
                "-I" | "--INPUT" | "I" | "INPUT" => inputs.push(PathBuf::from(value)),
                "-O" | "--OUTPUT" | "O" | "OUTPUT" => {
                    if output.replace(PathBuf::from(value)).is_some() {
                        return Err(picard("duplicate output"));
                    }
                }
                "--CREATE_INDEX" | "CREATE_INDEX" => {
                    let flag = boolean(value).map_err(|_| picard("invalid boolean"))?;
                    if index.replace(flag).is_some() {
                        return Err(picard("duplicate CREATE_INDEX"));
                    }
                }
                "--COMPRESSION_LEVEL" | "COMPRESSION_LEVEL" => {
                    let n: u32 = (value.parse().ok().filter(|n| *n <= 9))
                        .ok_or_else(|| picard("COMPRESSION_LEVEL must be 0 to 9"))?;
                    if level.replace(n).is_some() {
                        return Err(picard("duplicate COMPRESSION_LEVEL"));
                    }
                }
                "--REORDER_INPUT_BY_FIRST_VARIANT"
                | "REORDER_INPUT_BY_FIRST_VARIANT"
                | "-RI"
                | "RI" => {
                    let flag = boolean(value).map_err(|_| picard("invalid boolean"))?;
                    if reorder.replace(flag).is_some() {
                        return Err(picard("duplicate REORDER_INPUT_BY_FIRST_VARIANT"));
                    }
                }
                _ if NO_EFFECT.contains(&key.trim_start_matches('-')) => {
                    let boolean_option = ["QUIET", "USE_JDK", "use_jdk", "CREATE_MD5"]
                        .iter()
                        .any(|p| key.trim_start_matches('-').starts_with(p));
                    if boolean_option && boolean(value).is_err() {
                        return Err(picard(format!("{key}: invalid boolean")));
                    }
                }
                _ => return Err(picard(format!("unsupported GatherVcfs option: {key}"))),
            }
        }
        if inputs.is_empty() {
            return Err(picard("at least one input is required"));
        }
        if inputs.len() > 1024 {
            return Err(Failure::from("at most 1024 shards are supported"));
        }
        let output = output.ok_or_else(|| picard("missing output"))?;
        // Picard copies the blocks of compressed shards into a compressed output and
        // writes no index then, whatever CREATE_INDEX says.
        let compressed = |p: &PathBuf| p.extension().is_some_and(|e| e == "gz");
        let copied = inputs.iter().all(compressed) && compressed(&output);
        if index != Some(false) && !copied {
            return Err(Failure::from(
                "with a plain VCF among the shards or as output, Picard writes an index, \
                 which gatkrs does not yet: add --CREATE_INDEX false",
            ));
        }
        Ok(Self {
            inputs,
            output,
            level: level.unwrap_or(2),
            reorder: reorder.unwrap_or(false),
        })
    }
}

fn gather(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    for input in &options.inputs {
        let extension = input.extension().and_then(|s| s.to_str());
        if !matches!(extension, Some("vcf" | "gz")) {
            return Err(Failure::from(
                "only local .vcf/.vcf.gz inputs; list files and BCF are unsupported",
            ));
        }
        vcf::output::validate(input, &options.output)?;
    }
    // Compressed parts are joined as they are; others are read and written.
    let compressed = |p: &PathBuf| p.extension().is_some_and(|e| e == "gz");
    let rewrite = !(options.inputs.iter().all(compressed) && compressed(&options.output));
    let inputs = match options.reorder {
        true => by_first_record(&options.inputs)?,
        false => options.inputs.clone(),
    };
    let mut gathered = Gathered {
        output: Output::create_level(&options.output, false, options.level)?,
        text: String::new(),
        header: None,
        last: None,
        rewrite,
        canonical: Canonical::default(),
    };
    for input in &inputs {
        let add = open(input).and_then(|reader| gathered.add(reader));
        add.map_err(|e| e.about(input))?;
    }
    gathered.output.finish(&options.inputs[0])
}

/// The shards in the order of their first record, by the contigs of the first shard;
/// shards without records go last (`REORDER_INPUT_BY_FIRST_VARIANT`).
fn by_first_record(inputs: &[PathBuf]) -> Result<Vec<PathBuf>, Failure> {
    let mut contigs: Vec<String> = Vec::new();
    let mut keyed = Vec::with_capacity(inputs.len());
    for (n, input) in inputs.iter().enumerate() {
        let mut reader = open(input).map_err(|e| e.about(input))?;
        let mut line = String::new();
        let mut first = None;
        loop {
            line.clear();
            let read = reader
                .read_line(&mut line)
                .map_err(|e| picard(e.to_string()))?;
            if read == 0 {
                break;
            }
            if n == 0 && line.starts_with("##contig=") {
                let mut single = HashMap::new();
                interval::add_contig(line.trim_end(), &mut single)?;
                contigs.extend(single.into_keys());
            }
            if !line.starts_with('#') {
                let mut cols = line.trim_end_matches(['\r', '\n']).split('\t');
                let contig = cols.next().unwrap_or("");
                let position: i64 = (cols.next().and_then(|p| p.parse().ok()))
                    .ok_or_else(|| Failure::malformed("invalid position"))?;
                let rank = (contigs.iter().position(|c| c == contig))
                    .ok_or_else(|| picard(format!("contig {contig} is not in the first shard")))?;
                first = Some((rank, position));
                break;
            }
        }
        // `None` sorts after every record.
        keyed.push((first.is_none(), first, input.clone()));
    }
    keyed.sort_by_key(|(empty, first, _)| (*empty, *first));
    Ok(keyed.into_iter().map(|(_, _, input)| input).collect())
}

/// Open a shard. An index is optional, but one that exists is checked.
fn open(input: &Path) -> Result<Box<dyn BufRead>, Failure> {
    let (mut raw, compressed) = vcf::input::open(input)?;
    if compressed {
        let magic = raw
            .fill_buf()
            .map_err(|e| Failure::malformed(e.to_string()))?;
        if !magic.starts_with(&[31, 139, 8, 4]) || magic.get(12..16) != Some(&[66, 67, 2, 0]) {
            return Err(Failure::from(
                "only standard BGZF compressed shards are supported",
            ));
        }
    }
    let has = |suffix: &str| {
        let mut p = input.as_os_str().to_os_string();
        p.push(suffix);
        PathBuf::from(p).exists()
    };
    if compressed && (has(".tbi") || has(".csi")) {
        vcf::input::require_index(input)?;
    } else if has(".csi") || (!compressed && has(".idx")) {
        return Err(Failure::from(
            "CSI/Tribble sidecars are unsupported for this gather slice",
        ));
    }
    Ok(vcf::input::decode(raw, compressed))
}

/// The shards joined so far.
struct Gathered {
    output: Output,
    /// The header until it is written, and then the record at hand.
    text: String,
    /// The header of the first shard, which the others must repeat.
    header: Option<Header>,
    /// Contig number and position of the last record.
    last: Option<(usize, i32)>,
    /// Write the records as HTSJDK does instead of copying them.
    rewrite: bool,
    canonical: Canonical,
}

#[derive(Default)]
struct Header {
    /// All lines but the command lines, which differ between shards.
    metadata: BTreeSet<String>,
    contigs: Vec<(String, i32)>,
    columns: String,
}

impl Gathered {
    fn add(&mut self, mut reader: Box<dyn BufRead>) -> Result<(), Failure> {
        let mut first = String::new();
        reader
            .read_line(&mut first)
            .map_err(|e| picard(e.to_string()))?;
        let is_first = self.header.is_none();
        let mut header = Header::default();
        let version = first.trim_end_matches(['\r', '\n']).to_owned();
        if is_first {
            self.push(&version);
        }
        header.metadata.insert(version);
        let mut dictionary = HashMap::new();
        let mut started = false;
        let reader = BufReader::new(Cursor::new(first).chain(reader));
        visit_vcf(reader, None, None, |event| match event {
            VcfEvent::Metadata(line) => {
                if let Some((name, length)) = header.add(line)? {
                    let rank = dictionary.len();
                    if dictionary.insert(name, (rank, length)).is_some() {
                        return Err(Failure::from("duplicate contig"));
                    }
                }
                match (is_first, self.rewrite) {
                    (true, true) => {
                        let line = self.canonical.metadata(line);
                        self.push(&line);
                    }
                    (true, false) => self.push(line),
                    (false, _) => {}
                }
                Ok(())
            }
            VcfEvent::Header(cols) => {
                vcf::output::samples(cols)?;
                if dictionary.is_empty() {
                    return Err(Failure::from(
                        "gather requires an ordered contig dictionary with positive lengths",
                    ));
                }
                let mut header = std::mem::take(&mut header);
                header.columns = cols.join("\t");
                if let Some(expected) = &self.header {
                    return expected.check(&header);
                }
                self.push(&header.columns);
                if self.rewrite {
                    vcf::output::order_metadata(&mut self.text);
                }
                self.header = Some(header);
                self.output.header(&self.text, false)
            }
            VcfEvent::Record(cols) => {
                let position = place(cols, &dictionary)?;
                if started && Some(position) < self.last {
                    return Err(Failure::from("internally unsorted shard is unsupported"));
                }
                if !started && self.last.is_some_and(|last| position <= last) {
                    return Err(picard(
                        "next shard must begin strictly after the previous final position",
                    ));
                }
                started = true;
                self.last = Some(position);
                self.text.clear();
                if self.rewrite {
                    join(&mut self.text, &self.canonical.record(cols)?);
                } else {
                    join(&mut self.text, cols);
                }
                // Without an index the place of the record does not matter.
                self.output.record(cols[0], 0, 0, self.text.as_bytes())
            }
        })?;
        Ok(())
    }

    /// Add a line to the header.
    fn push(&mut self, line: &str) {
        self.text.push_str(line);
        self.text.push('\n');
    }
}

/// Append the columns of a record as a line.
fn join(line: &mut String, cols: &[impl AsRef<str>]) {
    for (i, col) in cols.iter().enumerate() {
        if i > 0 {
            line.push('\t');
        }
        line.push_str(col.as_ref());
    }
    line.push('\n');
}

impl Header {
    /// Take a metadata line and return the contig it declares, if any.
    fn add(&mut self, line: &str) -> Result<Option<(String, i32)>, Failure> {
        if !(line.starts_with("##GATKCommandLine=")
            || line.starts_with("##GATKCommandLine.")
            || line.starts_with("##gatkrsCommandLine="))
        {
            self.metadata.insert(line.to_owned());
        }
        if !line.starts_with("##contig=") {
            return Ok(None);
        }
        let mut single = HashMap::new();
        interval::add_contig(line, &mut single)?;
        let contig = single.into_iter().next().expect("one contig");
        self.contigs.push(contig.clone());
        Ok(Some(contig))
    }

    fn check(&self, other: &Self) -> Result<(), Failure> {
        if self.contigs != other.contigs {
            return Err(Failure::cli("shard dictionaries differ"));
        }
        if self.columns != other.columns {
            return Err(picard(
                "shards must have identical ordered contigs and sample columns",
            ));
        }
        if self.metadata != other.metadata {
            return Err(Failure::from(
                "shard metadata differs (only the command lines in the header may differ)",
            ));
        }
        Ok(())
    }
}

/// Contig number and position of a record.
fn place(
    cols: &[&str],
    dictionary: &HashMap<String, (usize, i32)>,
) -> Result<(usize, i32), Failure> {
    let (rank, length) = dictionary
        .get(cols[0])
        .ok_or_else(|| Failure::from("record contig absent from dictionary"))?;
    let position = cols[1]
        .parse::<i32>()
        .map_err(|_| picard("invalid position"))?;
    if position > *length {
        return Err(Failure::from("record starts beyond contig length"));
    }
    Ok((*rank, position))
}

#[cfg(test)]
mod tests {
    /// GenotypeGVCFs run by region leaves another command line in each part.
    #[test]
    fn parts_may_differ_in_their_command_lines() {
        let dir = std::env::temp_dir().join(format!("gatkrs-gather-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
        let part = |name: &str, extra: &str, position: u32| {
            let text = format!(
                "##fileformat=VCFv4.2\n{extra}\n##contig=<ID=1,length=100>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 1\t{position}\t.\tA\tC\t50\t.\t.\n"
            );
            std::fs::write(path(name), text).unwrap();
        };
        let line = |l: &str| format!("##gatkrsCommandLine=<ID=GenotypeGVCFs,CommandLine=\"{l}\">");
        part("a.vcf", &line("-L 1:1-50"), 10);
        part("b.vcf", &line("-L 1:51-100"), 60);
        part("c.vcf", "##source=other", 70);
        let gather = |second: &str, out: &str| {
            super::gather(
                &["-I", &path("a.vcf"), "-I", &path(second), "-O", &path(out)]
                    .into_iter()
                    .chain(["--CREATE_INDEX", "false"])
                    .map(String::from)
                    .collect::<Vec<_>>(),
            )
        };
        let good = gather("b.vcf", "ab.vcf");
        let text = std::fs::read_to_string(path("ab.vcf")).unwrap_or_default();
        let bad = gather("c.vcf", "ac.vcf");
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(good.is_ok());
        assert_eq!(text.lines().filter(|l| !l.starts_with('#')).count(), 2);
        assert_eq!(text.matches("gatkrsCommandLine").count(), 1);
        assert!(bad.is_err());
    }
}
