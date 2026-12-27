//! RustVcfWorkflow: select samples, filter, index, check and export a VCF in one go.
use crate::{
    Failure,
    directory_publish::{StagingDirectory, publish},
};
use std::{fs, path::Path};

struct Options {
    input: String,
    output: String,
    reference: Option<String>,
    known: Option<String>,
    samples: Vec<String>,
    intervals: Vec<String>,
    exclusions: Vec<String>,
    /// Options passed on to VariantFiltration for sites and for genotypes, with their values.
    site_filters: Vec<String>,
    genotype_filters: Vec<String>,
    filtered_nocall: Option<String>,
    remove_unused: Option<String>,
    show_filtered: bool,
    include_id: bool,
    stream: bool,
    csi: bool,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (mut input, mut output, mut reference, mut known) = (None, None, None, None);
        let (mut samples, mut intervals, mut exclusions) = (Vec::new(), Vec::new(), Vec::new());
        let (mut site_filters, mut genotype_filters) = (Vec::new(), Vec::new());
        let (mut filtered_nocall, mut remove_unused) = (None, None);
        let (mut show_filtered, mut include_id) = (false, false);
        let (mut stream, mut index_format) = (None, None);
        let mut args = args.iter();
        while let Some(key) = args.next() {
            let key = key.as_str();
            let flag = match key {
                "--include-id" => Some(&mut include_id),
                "--show-filtered" => Some(&mut show_filtered),
                _ => None,
            };
            if let Some(flag) = flag {
                if *flag {
                    return Err(Failure::cli(format!("duplicate {key}")));
                }
                *flag = true;
                continue;
            }
            let value = args
                .next()
                .filter(|v| !v.is_empty() && !v.starts_with('-'))
                .ok_or_else(|| Failure::cli("missing workflow argument"))?;
            let boolean = |error: &str| match value.as_str() {
                "true" | "false" => Ok(value),
                _ => Err(Failure::cli(error)),
            };
            match key {
                "--rust-index-format" => {
                    if !matches!(value.as_str(), "TBI" | "CSI") {
                        return Err(Failure::cli("index format must be TBI or CSI"));
                    }
                    set(&mut index_format, value)?;
                }
                "-V" | "--variant" => set(&mut input, value)?,
                "-O" | "--output-directory" => set(&mut output, value)?,
                "--reference" => set(&mut reference, value)?,
                "--known-sites" => set(&mut known, value)?,
                "--sample" => samples.push(value.clone()),
                "--rust-stream-output" => {
                    set(&mut stream, boolean("stream output requires true/false")?)?;
                }
                "--interval" | "--intervals" | "-L" => intervals.push(value.clone()),
                "--exclude-interval" | "--exclude-intervals" | "-XL" => {
                    exclusions.push(value.clone());
                }
                "--genotype-filter-expression" | "--genotype-filter-name" => {
                    genotype_filters.extend([key.to_owned(), value.clone()]);
                }
                "--remove-unused-alternates" => {
                    let value = boolean("unused-ALT removal requires true/false")?;
                    set(&mut remove_unused, value)?;
                }
                "--set-filtered-gt-to-nocall" => {
                    set(
                        &mut filtered_nocall,
                        boolean("no-call requires true/false")?,
                    )?;
                }
                "--filter-expression"
                | "--filter-name"
                | "--invalidate-previous-filters"
                | "--missing-values-evaluate-as-failing"
                | "--invert-filter-expression" => {
                    site_filters.extend([key.to_owned(), value.clone()]);
                }
                _ => return Err(Failure::cli(format!("unsupported workflow option {key}"))),
            }
        }
        if !site_filters.is_empty() && !site_filters.iter().any(|a| a == "--filter-expression") {
            return Err(Failure::cli(
                "workflow filter policies require --filter-expression and --filter-name",
            ));
        }
        if genotype_filters.is_empty() && filtered_nocall.is_some() {
            return Err(Failure::cli("workflow no-call requires genotype filters"));
        }
        let input: String = input.ok_or_else(|| Failure::cli("missing -V"))?;
        let stream = stream.as_deref() == Some("true");
        let csi = index_format.as_deref() == Some("CSI");
        if csi && !stream {
            return Err(Failure::cli(
                "workflow CSI requires explicit streaming mode",
            ));
        }
        if !stream && !exclusions.is_empty() {
            return Err(Failure::cli(
                "workflow exclusion requires --rust-stream-output true",
            ));
        }
        if stream
            && (!(input.ends_with(".vcf") || input.ends_with(".vcf.gz"))
                || !site_filters.is_empty()
                || (!genotype_filters.is_empty() && remove_unused.as_deref() == Some("true"))
                || known.is_some())
        {
            return Err(Failure::cli(
                "stream workflow requires plain .vcf or indexed standard BGZF .vcf.gz input; site filtration, genotype filtration plus ALT removal, and known-sites are unsupported",
            ));
        }
        let output = output.ok_or_else(|| Failure::cli("missing -O"))?;
        if samples.is_empty() {
            return Err(Failure::cli("at least one --sample is required"));
        }
        Ok(Self {
            input,
            output,
            reference,
            known,
            samples,
            intervals,
            exclusions,
            site_filters,
            genotype_filters,
            filtered_nocall,
            remove_unused,
            show_filtered,
            include_id,
            stream,
            csi,
        })
    }

    /// The arguments of SelectVariants, without its input and output.
    fn selection(&self) -> Vec<String> {
        let mut args = Vec::new();
        let mut add = |key: &str, values: &mut dyn Iterator<Item = &String>| {
            args.extend(values.flat_map(|value| [key.to_owned(), value.clone()]));
        };
        add(
            "--set-filtered-gt-to-nocall",
            &mut self.filtered_nocall.iter(),
        );
        add("--remove-unused-alternates", &mut self.remove_unused.iter());
        add("-sn", &mut self.samples.iter());
        add("-L", &mut self.intervals.iter());
        add("-XL", &mut self.exclusions.iter());
        args
    }

    /// The arguments of ValidateVariants, without its input.
    fn validation(&self) -> Vec<String> {
        let mut args = Vec::new();
        if self.csi {
            args.extend(strings(&["--rust-stream-output", "true"]));
        }
        match &self.reference {
            Some(path) => args.extend(strings(&["-R", path])),
            None => args.extend(strings(&["-Xtype", "REF"])),
        }
        match &self.known {
            Some(path) => args.extend(strings(&["--dbsnp", path])),
            None => args.extend(strings(&["-Xtype", "IDS"])),
        }
        args
    }

    /// The arguments of VariantsToTable, without its input and output.
    fn table(&self) -> Vec<String> {
        let mut args = Vec::new();
        for field in ["CHROM", "POS", "REF", "ALT", "FILTER", "AC", "AN", "AF"] {
            args.extend(strings(&["-F", field]));
        }
        if self.include_id {
            args.extend(strings(&["-F", "ID"]));
        }
        if self.stream {
            args.extend(strings(&["--rust-stream-output", "true"]));
        }
        for field in ["GT", "DP", "GQ"] {
            args.extend(strings(&["-GF", field]));
        }
        args.extend(strings(&["-ASGF", "AD", "-SMA"]));
        if self.show_filtered {
            args.push("--show-filtered".into());
        }
        args
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    let target = std::path::absolute(&options.output).map_err(|e| Failure::from(e.to_string()))?;
    if fs::symlink_metadata(&target).is_ok() {
        return Err("workflow destination already exists".into());
    }
    let parent = target
        .parent()
        .ok_or("destination requires parent directory")?
        .canonicalize()
        .map_err(|e| Failure::from(e.to_string()))?;
    let target = parent.join(
        target
            .file_name()
            .ok_or("destination requires directory name")?,
    );
    let mut stage = StagingDirectory::new(&parent)?;
    let manifest = run_steps(&options, &stage.path)?;
    fs::write(stage.path.join("run.txt"), manifest).map_err(|e| Failure::from(e.to_string()))?;
    publish(&stage.path, &target)
        .map_err(|e| Failure::from(format!("workflow publication failed: {e}")))?;
    stage.published = true;
    println!("{}", target.display());
    Ok(())
}

/// Run the tools one after the other in `directory` and return the record of their arguments.
fn run_steps(options: &Options, directory: &Path) -> Result<String, Failure> {
    let path = |name: &str| path_string(&directory.join(name));
    let remove = |path: &str| fs::remove_file(path).map_err(|e| Failure::from(e.to_string()));
    let mut steps = Steps {
        options,
        manifest: "Native Rust workflow; arguments below describe staging execution.\n".into(),
    };
    let mut input = options.input.clone();
    if !options.genotype_filters.is_empty() {
        let output = path("genotyped.vcf.gz")?;
        let mut args = steps.input_output(&input, &output);
        args.extend(options.genotype_filters.clone());
        steps.stream(&mut args);
        steps.run("VariantFiltration", "(genotypes)", &args)?;
        steps.index(&output, "(genotypes)")?;
        input = output;
    }
    let result = path("selected.vcf.gz")?;
    let selected = if options.site_filters.is_empty() {
        result.clone()
    } else {
        path("unfiltered.vcf")?
    };
    let mut args = steps.input_output(&input, &selected);
    steps.stream(&mut args);
    args.extend(options.selection());
    steps.run("SelectVariants", "", &args)?;
    if input != options.input {
        remove(&input)?;
        remove(&format!("{input}.{}", steps.index_suffix()))?;
    }
    if !options.site_filters.is_empty() {
        let mut args = steps.input_output(&selected, &result);
        args.extend(options.site_filters.clone());
        steps.run("VariantFiltration", "", &args)?;
        remove(&selected)?;
    }
    steps.index(&result, "")?;
    let mut args = strings(&["-V", &result]);
    args.extend(options.validation());
    steps.run("ValidateVariants", "", &args)?;
    let mut args = strings(&["-V", &result, "-O", &path("alleles.tsv")?]);
    args.extend(options.table());
    steps.run("VariantsToTable", "", &args)?;
    Ok(steps.manifest)
}

/// Runs the tools and keeps the record that goes into `run.txt`.
struct Steps<'a> {
    options: &'a Options,
    manifest: String,
}

impl Steps<'_> {
    /// `note` tells two runs of a tool apart in an error message.
    fn run(&mut self, tool: &str, note: &str, args: &[String]) -> Result<(), Failure> {
        self.manifest += &format!("{tool} {args:?}\n");
        let result = match tool {
            // The indexer would print its result, which is not the workflow's.
            "IndexFeatureFile" => super::index_feature_file::run_quiet(args),
            _ => super::run(tool, args),
        };
        result.map_err(|e| {
            let Failure { code, message } = e;
            Failure::from(format!("{tool}{note} exited {code}: {message}"))
        })
    }

    fn index(&mut self, vcf: &str, note: &str) -> Result<(), Failure> {
        let mut args = strings(&["-I", vcf]);
        if self.options.csi {
            args.extend(strings(&["--rust-index-format", "CSI"]));
        }
        self.run("IndexFeatureFile", note, &args)
    }

    fn index_suffix(&self) -> &'static str {
        if self.options.csi { "csi" } else { "tbi" }
    }

    fn input_output(&self, input: &str, output: &str) -> Vec<String> {
        strings(&[
            "-V",
            input,
            "-O",
            output,
            "-OVI",
            "false",
            "--add-output-vcf-command-line",
            "false",
        ])
    }

    fn stream(&self, args: &mut Vec<String>) {
        if self.options.stream {
            args.extend(strings(&["--rust-stream-output", "true"]));
        }
    }
}

fn strings(values: &[&str]) -> Vec<String> {
    values.iter().map(|s| (*s).to_owned()).collect()
}
fn set(dest: &mut Option<String>, value: &str) -> Result<(), Failure> {
    if dest.replace(value.to_owned()).is_some() {
        Err(Failure::cli("duplicate workflow option"))
    } else {
        Ok(())
    }
}
fn path_string(path: &Path) -> Result<String, Failure> {
    path.to_str()
        .map(str::to_owned)
        .ok_or_else(|| Failure::cli("workflow requires UTF-8 paths"))
}
