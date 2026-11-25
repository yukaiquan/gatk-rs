//! Native bounded local workflow; no subprocesses or language runtime fallback.
use crate::Failure;
use std::{
    fs,
    path::{Path, PathBuf},
};

pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] || args == ["-h"] {
        println!(
            "RustVcfWorkflow -V input.vcf.gz -O new-directory --sample NAME [--sample NAME ...] [--interval REGION ...] [--exclude-interval REGION ...] [--reference reference.fa] [--known-sites known.vcf.gz] [--show-filtered] [--include-id] [--rust-stream-output true|false] [--rust-index-format TBI|CSI] [--filter-expression EXPR --filter-name NAME ...] [--genotype-filter-expression EXPR --genotype-filter-name NAME ...] [--set-filtered-gt-to-nocall true|false] [--remove-unused-alternates true|false]\nNative Linux extension; bounded select/index/validate/table; output must not exist. See docs/NATIVE-VCF-WORKFLOW.md."
        );
        return Ok(());
    }
    let (mut input, mut output, mut reference, mut known) = (None, None, None, None);
    let mut samples = Vec::new();
    let mut intervals = Vec::new();
    let mut exclusions = Vec::new();
    let mut show = false;
    let mut include_id = false;
    let mut stream_option = None;
    let mut index_format = None;
    let mut filter_args = Vec::new();
    let mut has_filter = false;
    let mut genotype_args = Vec::new();
    let mut genotype_nocall = None;
    let mut remove_unused = None;
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        i += 1;
        if key == "--include-id" {
            if include_id {
                return Err(Failure::cli("duplicate --include-id"));
            }
            include_id = true;
            continue;
        }
        if key == "--show-filtered" {
            if show {
                return Err(Failure::cli("duplicate --show-filtered"));
            }
            show = true;
            continue;
        }
        let value = args
            .get(i)
            .filter(|v| !v.is_empty() && !v.starts_with('-'))
            .ok_or_else(|| Failure::cli("missing workflow argument"))?;
        i += 1;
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
                if !matches!(value.as_str(), "true" | "false") {
                    return Err(Failure::cli("stream output requires true/false"));
                }
                set(&mut stream_option, value)?;
            }
            "--interval" | "--intervals" | "-L" => intervals.push(value.clone()),
            "--exclude-interval" | "--exclude-intervals" | "-XL" => exclusions.push(value.clone()),
            "--genotype-filter-expression" | "--genotype-filter-name" => {
                genotype_args.extend([key.to_owned(), value.clone()])
            }
            "--remove-unused-alternates" => {
                if !matches!(value.as_str(), "true" | "false") {
                    return Err(Failure::cli("unused-ALT removal requires true/false"));
                }
                set(&mut remove_unused, value)?;
            }
            "--set-filtered-gt-to-nocall" => {
                if !matches!(value.as_str(), "true" | "false") {
                    return Err(Failure::cli("no-call requires true/false"));
                }
                set(&mut genotype_nocall, value)?;
            }
            "--filter-expression"
            | "--filter-name"
            | "--invalidate-previous-filters"
            | "--missing-values-evaluate-as-failing"
            | "--invert-filter-expression" => {
                if key == "--filter-expression" {
                    has_filter = true;
                }
                filter_args.extend([key.to_owned(), value.clone()]);
            }
            _ => return Err(Failure::cli(format!("unsupported workflow option {key}"))),
        }
    }
    if !filter_args.is_empty() && !has_filter {
        return Err(Failure::cli(
            "workflow filter policies require --filter-expression and --filter-name",
        ));
    }
    if genotype_args.is_empty() && genotype_nocall.is_some() {
        return Err(Failure::cli("workflow no-call requires genotype filters"));
    }
    let mut input = input.ok_or_else(|| Failure::cli("missing -V"))?;
    let stream = stream_option.as_deref() == Some("true");
    let csi = index_format.as_deref() == Some("CSI");
    if csi && !stream {
        return Err(Failure::cli(
            "workflow CSI requires explicit streaming mode",
        ));
    }
    let suffix = if csi { "csi" } else { "tbi" };
    if !stream && !exclusions.is_empty() {
        return Err(Failure::cli(
            "workflow exclusion requires --rust-stream-output true",
        ));
    }
    if stream
        && (!(input.ends_with(".vcf") || input.ends_with(".vcf.gz"))
            || !filter_args.is_empty()
            || (!genotype_args.is_empty() && remove_unused.as_deref() == Some("true"))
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
    let target = std::path::absolute(output).map_err(|e| Failure::from(e.to_string()))?;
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
    let mut stage = Stage::new(&parent)?;
    let mut manifest =
        String::from("Native Rust workflow; arguments below describe staging execution.\n");
    let genotype_source = if genotype_args.is_empty() {
        None
    } else {
        let source = path_string(&stage.path.join("genotyped.vcf.gz"))?;
        let mut args = vec![
            "-V".into(),
            input,
            "-O".into(),
            source.clone(),
            "-OVI".into(),
            "false".into(),
            "--add-output-vcf-command-line".into(),
            "false".into(),
        ];
        args.extend(genotype_args);
        if stream {
            args.extend(["--rust-stream-output".into(), "true".into()]);
        }
        manifest += &format!("VariantFiltration {args:?}\n");
        step(
            "VariantFiltration(genotypes)",
            crate::variant_filtration::run(&args),
        )?;
        let mut index = vec!["-I".into(), source.clone()];
        if csi {
            index.extend(["--rust-index-format".into(), "CSI".into()]);
        }
        manifest += &format!("IndexFeatureFile {index:?}\n");
        step(
            "IndexFeatureFile(genotypes)",
            crate::vcf_index::run_quiet(&index),
        )?;
        input = source.clone();
        Some(source)
    };
    let vcf = path_string(&stage.path.join("selected.vcf.gz"))?;
    let selected = if has_filter {
        path_string(&stage.path.join("unfiltered.vcf"))?
    } else {
        vcf.clone()
    };
    let table = path_string(&stage.path.join("alleles.tsv"))?;
    let mut select = vec![
        "-V".into(),
        input,
        "-O".into(),
        selected.clone(),
        "-OVI".into(),
        "false".into(),
        "--add-output-vcf-command-line".into(),
        "false".into(),
    ];
    if stream {
        select.extend(["--rust-stream-output".into(), "true".into()]);
    }
    if let Some(value) = genotype_nocall {
        select.extend(["--set-filtered-gt-to-nocall".into(), value]);
    }
    if let Some(value) = remove_unused {
        select.extend(["--remove-unused-alternates".into(), value]);
    }
    for sample in samples {
        select.extend(["-sn".into(), sample]);
    }
    for interval in intervals {
        select.extend(["-L".into(), interval]);
    }
    for interval in exclusions {
        select.extend(["-XL".into(), interval]);
    }
    manifest += &format!("SelectVariants {select:?}\n");
    step("SelectVariants", crate::select_variants::run(&select))?;
    if let Some(source) = genotype_source {
        for path in [source.clone(), format!("{source}.{suffix}")] {
            fs::remove_file(path).map_err(|e| Failure::from(e.to_string()))?;
        }
    }
    if has_filter {
        let mut filtration = vec![
            "-V".into(),
            selected.clone(),
            "-O".into(),
            vcf.clone(),
            "-OVI".into(),
            "false".into(),
            "--add-output-vcf-command-line".into(),
            "false".into(),
        ];
        filtration.extend(filter_args);
        manifest += &format!("VariantFiltration {filtration:?}\n");
        step(
            "VariantFiltration",
            crate::variant_filtration::run(&filtration),
        )?;
        fs::remove_file(&selected).map_err(|e| Failure::from(e.to_string()))?;
    }
    let mut index = vec!["-I".into(), vcf.clone()];
    if csi {
        index.extend(["--rust-index-format".into(), "CSI".into()]);
    }
    manifest += &format!("IndexFeatureFile {index:?}\n");
    step("IndexFeatureFile", crate::vcf_index::run_quiet(&index))?;
    let mut validate = vec!["-V".into(), vcf.clone()];
    if csi {
        validate.extend(["--rust-stream-output".into(), "true".into()]);
    }
    validate.extend(reference.map_or_else(
        || vec!["-Xtype".into(), "REF".into()],
        |p| vec!["-R".into(), p],
    ));
    validate.extend(known.map_or_else(
        || vec!["-Xtype".into(), "IDS".into()],
        |p| vec!["--dbsnp".into(), p],
    ));
    manifest += &format!("ValidateVariants {validate:?}\n");
    step("ValidateVariants", crate::validate_variants::run(&validate))?;
    let mut export = vec!["-V".into(), vcf, "-O".into(), table];
    for field in ["CHROM", "POS", "REF", "ALT", "FILTER", "AC", "AN", "AF"] {
        export.extend(["-F".into(), field.into()]);
    }
    if include_id {
        export.extend(["-F".into(), "ID".into()]);
    }
    if stream {
        export.extend(["--rust-stream-output".into(), "true".into()]);
    }
    for field in ["GT", "DP", "GQ"] {
        export.extend(["-GF".into(), field.into()]);
    }
    export.extend(["-ASGF".into(), "AD".into(), "-SMA".into()]);
    if show {
        export.push("--show-filtered".into());
    }
    manifest += &format!("VariantsToTable {export:?}\n");
    step("VariantsToTable", crate::table::run(&export))?;
    fs::write(stage.path.join("run.txt"), manifest).map_err(|e| Failure::from(e.to_string()))?;
    publish(&stage.path, &target)
        .map_err(|e| Failure::from(format!("workflow publication failed: {e}")))?;
    stage.published = true;
    println!("{}", target.display());
    Ok(())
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
fn step(name: &str, result: Result<(), Failure>) -> Result<(), Failure> {
    result.map_err(|e| Failure::from(format!("{name} exited {}: {}", e.code, e.message)))
}
struct Stage {
    path: PathBuf,
    published: bool,
}
impl Stage {
    fn new(parent: &Path) -> Result<Self, Failure> {
        #[cfg(not(target_os = "linux"))]
        return Err("native workflow publication requires Linux".into());
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::fs::DirBuilderExt;
            let stamp = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_err(|e| Failure::from(e.to_string()))?
                .as_nanos();
            for attempt in 0..100 {
                let path = parent.join(format!(
                    ".gatk-workflow-stage-{}-{stamp}-{attempt}",
                    std::process::id()
                ));
                match fs::DirBuilder::new().mode(0o700).create(&path) {
                    Ok(()) => {
                        return Ok(Self {
                            path,
                            published: false,
                        });
                    }
                    Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e.to_string().into()),
                }
            }
            Err("could not reserve private staging directory".into())
        }
    }
}
impl Drop for Stage {
    fn drop(&mut self) {
        if !self.published
            && let Err(e) = fs::remove_dir_all(&self.path)
        {
            eprintln!(
                "workflow staging cleanup failed at {}: {e}",
                self.path.display()
            );
        }
    }
}
#[cfg(target_os = "linux")]
pub(crate) fn publish(from: &Path, to: &Path) -> std::io::Result<()> {
    use std::{ffi::CString, os::unix::ffi::OsStrExt};
    unsafe extern "C" {
        fn renameat2(
            oldfd: i32,
            old: *const std::ffi::c_char,
            newfd: i32,
            new: *const std::ffi::c_char,
            flags: u32,
        ) -> i32;
    }
    let old = CString::new(from.as_os_str().as_bytes())?;
    let new = CString::new(to.as_os_str().as_bytes())?;
    // Valid NUL-terminated paths remain alive; AT_FDCWD and RENAME_NOREPLACE
    // give same-filesystem atomic publication that never replaces a destination.
    if unsafe { renameat2(-100, old.as_ptr(), -100, new.as_ptr(), 1) } == 0 {
        Ok(())
    } else {
        Err(std::io::Error::last_os_error())
    }
}
#[cfg(not(target_os = "linux"))]
pub(crate) fn publish(_: &Path, _: &Path) -> std::io::Result<()> {
    Err(std::io::Error::other("Linux required"))
}

#[cfg(all(test, target_os = "linux"))]
mod tests {
    use super::*;
    #[test]
    fn concurrent_publish_has_one_winner_and_preserves_existing_directory() {
        let root = Stage::new(&std::env::temp_dir()).unwrap();
        let target = root.path.join("result");
        let a = root.path.join("a");
        let b = root.path.join("b");
        fs::create_dir(&a).unwrap();
        fs::create_dir(&b).unwrap();
        fs::write(a.join("identity"), "a").unwrap();
        fs::write(b.join("identity"), "b").unwrap();
        let barrier = std::sync::Arc::new(std::sync::Barrier::new(2));
        let handles = [a.clone(), b.clone()].map(|from| {
            let target = target.clone();
            let barrier = barrier.clone();
            std::thread::spawn(move || {
                barrier.wait();
                publish(&from, &target).is_ok()
            })
        });
        let outcomes = handles.map(|h| h.join().unwrap());
        assert_eq!(outcomes.iter().filter(|x| **x).count(), 1);
        let winner = fs::read(target.join("identity")).unwrap();
        let loser = if a.exists() { a } else { b };
        assert!(publish(&loser, &target).is_err());
        assert_eq!(fs::read(target.join("identity")).unwrap(), winner);
    }
}
