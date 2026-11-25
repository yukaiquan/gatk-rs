//! Explicit bounded region batch CLI; no new biological model.
use crate::{Failure, combine_gvcfs::native, genotype_gvcfs::input};
#[path = "../native-gvcf-oracle/region_chain.rs"]
mod chain;
use std::{
    collections::HashSet,
    fs,
    io::Read,
    path::{Component, Path, PathBuf},
};
const HELP: &str = "EXPERIMENTAL Rust extension, not an upstream GATK command or production caller.\nUsage: gatkrs RustRegionBatch --rust-experimental true -R REF.fa --manifest REQUESTS.tsv\nLinux only. TSV header: first<TAB>second<TAB>output. 1–32 independent requests, <=64 KiB manifest. Absolute normalized paths only, existing canonical input files/parent directories; no aliases or duplicate outputs. Each request consumes two strict original-producer plain region gVCFs, one SNP, short reference (<=4096 bases). Repeated inputs are allowed. New per-request directories contain merged.g.vcf and final.vcf. One full reference audit per batch; independent re-read for genotyping. Each directory publishes atomically, NOT the entire batch. Exit 0 all succeed; 2 any request fails; 1 invalid CLI/manifest. Earlier successes remain. No CSI/BAM/Caller or multi-site integration. See docs/REGION-BATCH-CLI.md.";
struct Owned {
    first: PathBuf,
    second: PathBuf,
    destination: PathBuf,
}
fn path(s: &str) -> Result<PathBuf, String> {
    let p = Path::new(s);
    if s.len() > 4096
        || s.chars().any(char::is_control)
        || !p.is_absolute()
        || p.components()
            .any(|c| !matches!(c, Component::RootDir | Component::Normal(_)))
        || p.to_str() != Some(s)
        || s.contains("//")
        || s.ends_with('/')
        || s.split('/').any(|x| x == "." || x == "..")
    {
        return Err("paths must be normalized absolute literal paths".into());
    }
    Ok(p.to_owned())
}
fn canonical_file(p: &Path) -> Result<(), String> {
    let meta = fs::metadata(p).map_err(|e| e.to_string())?;
    if !meta.is_file() || fs::canonicalize(p).map_err(|e| e.to_string())? != p {
        return Err("input must be a canonical regular file without symlink aliases".into());
    }
    Ok(())
}
fn manifest(p: &Path) -> Result<Vec<Owned>, String> {
    canonical_file(p)?;
    let mut text = String::new();
    fs::File::open(p)
        .map_err(|e| e.to_string())?
        .take(65537)
        .read_to_string(&mut text)
        .map_err(|e| e.to_string())?;
    if text.len() > 65536 {
        return Err("manifest exceeds 64 KiB".into());
    }
    let mut lines = text.lines();
    if lines.next() != Some("first\tsecond\toutput") {
        return Err("expected exact TSV header first, second, output".into());
    }
    let mut rows = Vec::new();
    let mut destinations = HashSet::new();
    for line in lines {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 3 || rows.len() == 32 {
            return Err("expected 1–32 three-column requests".into());
        }
        let first = path(f[0])?;
        let second = path(f[1])?;
        let destination = path(f[2])?;
        canonical_file(&first)?;
        canonical_file(&second)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let a = fs::metadata(&first).map_err(|e| e.to_string())?;
            let b = fs::metadata(&second).map_err(|e| e.to_string())?;
            if (a.dev(), a.ino()) == (b.dev(), b.ino()) {
                return Err("request inputs alias the same file".into());
            }
        }
        let parent = destination.parent().ok_or("destination has no parent")?;
        if !parent.is_dir()
            || fs::canonicalize(parent).map_err(|e| e.to_string())? != parent
            || !destinations.insert(destination.clone())
        {
            return Err("ambiguous parent or duplicate destination".into());
        }
        rows.push(Owned {
            first,
            second,
            destination,
        });
    }
    if rows.is_empty() {
        return Err("manifest requires 1–32 requests".into());
    }
    for a in &rows {
        for b in &rows {
            if b.first.starts_with(&a.destination)
                || b.second.starts_with(&a.destination)
                || (a.destination != b.destination && b.destination.starts_with(&a.destination))
                || p.starts_with(&a.destination)
            {
                return Err("destination overlaps an input or another destination".into());
            }
        }
    }
    Ok(rows)
}
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err(Failure::cli("RustRegionBatch requires Linux"));
    }
    let mut reference = None;
    let mut list = None;
    let mut experiment = None;
    for pair in args.chunks(2) {
        if pair.len() != 2 {
            return Err(Failure::cli("every argument requires a value"));
        }
        let slot = match pair[0].as_str() {
            "-R" => &mut reference,
            "--manifest" => &mut list,
            "--rust-experimental" => &mut experiment,
            _ => return Err(Failure::cli("unknown RustRegionBatch option")),
        };
        if slot.replace(pair[1].as_str()).is_some() {
            return Err(Failure::cli("duplicate option"));
        }
    }
    if experiment != Some("true") {
        return Err(Failure::cli("requires --rust-experimental true"));
    }
    let reference =
        path(reference.ok_or_else(|| Failure::cli("missing -R"))?).map_err(Failure::cli)?;
    canonical_file(&reference).map_err(Failure::cli)?;
    let list =
        path(list.ok_or_else(|| Failure::cli("missing --manifest"))?).map_err(Failure::cli)?;
    let owned = manifest(&list).map_err(Failure::cli)?;
    if owned.iter().any(|r| reference.starts_with(&r.destination)) {
        return Err(Failure::cli("destination overlaps reference"));
    }
    let before = gatk_rust::reference_session::thread_audit_runs();
    let mut context = chain::Context::open(&reference).map_err(|e| Failure::from(e.to_string()))?;
    let requests: Vec<_> = owned
        .iter()
        .map(|r| chain::Request {
            first: &r.first,
            second: &r.second,
            destination: &r.destination,
        })
        .collect();
    let results = context
        .batch(&requests)
        .map_err(|e| Failure::from(e.to_string()))?;
    for (i, result) in results.iter().enumerate() {
        match result {
            Ok(()) => println!("request={} status=ok", i + 1),
            Err(e) => println!("request={} status=error message={e:?}", i + 1),
        }
    }
    let failures = results.iter().filter(|r| r.is_err()).count();
    println!(
        "requests={} success={} failed={} audits={} computations={} bytes={}",
        results.len(),
        results.len() - failures,
        failures,
        gatk_rust::reference_session::thread_audit_runs() - before,
        context.completed_requests(),
        context.audited_bytes()
    );
    if failures > 0 {
        Err(Failure::from(
            "one or more independent requests failed; successful directories remain",
        ))
    } else {
        Ok(())
    }
}
