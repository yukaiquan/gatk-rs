//! Shared bounded VCF output validation and atomic replacement.
use crate::Failure;
use std::{
    collections::HashSet,
    fs,
    io::Write,
    path::{Path, PathBuf},
};
fn compressed(path: &Path) -> bool {
    path.file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.ends_with(".vcf.gz"))
}
pub fn validate(input: &Path, output: &Path) -> Result<(), Failure> {
    if output.extension().is_none_or(|x| x != "vcf") && !compressed(output) {
        return Err(Failure::cli("output must end in .vcf or .vcf.gz"));
    }
    if input == output
        || (output.exists() && fs::canonicalize(input).ok() == fs::canonicalize(output).ok())
    {
        return Err(Failure::cli("input and output must differ"));
    }
    #[cfg(unix)]
    if let (Ok(left), Ok(right)) = (fs::metadata(input), fs::metadata(output)) {
        use std::os::unix::fs::MetadataExt;
        if left.dev() == right.dev() && left.ino() == right.ino() {
            return Err(Failure::cli("input and output are hard-link aliases"));
        }
    }
    // Reject pre-existing index sidecars rather than leave a stale index after replacement.
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = output.as_os_str().to_os_string();
        p.push(suffix);
        if PathBuf::from(p).exists() {
            return Err(Failure::cli("output has an existing index sidecar"));
        }
    }
    Ok(())
}
pub fn samples(cols: &[&str]) -> Result<(), Failure> {
    if let Some(names) = cols.get(9..) {
        if names.iter().any(|name| !name.is_ascii()) {
            return Err(Failure::from(
                "non-ASCII sample names require unsupported output encoding; refusing lossy name conversion",
            ));
        }
        let mut unique = HashSet::new();
        if names
            .iter()
            .any(|name| name.is_empty() || !unique.insert(*name))
        {
            return Err(Failure::malformed(
                "sample names must be nonempty and unique",
            ));
        }
        if names
            .windows(2)
            .any(|pair| pair[0].encode_utf16().cmp(pair[1].encode_utf16()).is_gt())
        {
            return Err(Failure::from(
                "unsorted sample headers require unsupported genotype re-encoding; retain sorted sample columns",
            ));
        }
    }
    Ok(())
}
/// HTSJDK sorts metadata by its text (Java UTF-16 order), except contig
/// declarations retain dictionary order. Only called on the complete header.
pub(crate) fn order_metadata(header: &mut String) {
    let mut lines = header.lines();
    let version = lines.next().expect("validated VCF version");
    let mut metadata: Vec<_> = lines.collect();
    let columns = metadata.pop().expect("validated column header");
    metadata.sort_by(|a, b| {
        if a.starts_with("##contig=<") && b.starts_with("##contig=<") {
            std::cmp::Ordering::Equal
        } else {
            a.encode_utf16().cmp(b.encode_utf16())
        }
    });
    let ordered = std::iter::once(version)
        .chain(metadata)
        .chain(std::iter::once(columns))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    *header = ordered;
}

pub fn publish(output: &Path, result: &str) -> Result<(), Failure> {
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| std::path::Path::new("."));
    let temporary = parent.join(format!(".gatk-rust-vcf-{}.tmp", std::process::id()));
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temporary)
        .map_err(|e| Failure::from(e.to_string()))?;
    let publish = (|| {
        if compressed(output) {
            crate::vcf::bgzf::write(&mut file, result.as_bytes())?;
        } else {
            file.write_all(result.as_bytes())?;
        }
        file.sync_all()?;
        fs::rename(&temporary, output)
    })();
    if publish.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    publish.map_err(|e| Failure::from(e.to_string()))
}
