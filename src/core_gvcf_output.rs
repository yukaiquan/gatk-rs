//! Explicit one-file BGZF output; indexing is a separate operation.
use std::{fs, path::Path};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub fn publish(path: &Path, text: &str, gvcf: bool) -> Result<()> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or("output filename")?;
    let suffix = if gvcf { ".g.vcf.gz" } else { ".vcf.gz" };
    let stem = name
        .strip_suffix(suffix)
        .filter(|s| !s.trim().is_empty())
        .ok_or("unsupported compressed output suffix")?;
    if !gvcf && (stem.ends_with(".g") || stem.ends_with(".gvcf")) {
        return Err("GenotypeGVCFs cannot emit gVCF".into());
    }
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        let mut p = path.as_os_str().to_os_string();
        p.push(suffix);
        match fs::symlink_metadata(Path::new(&p)) {
            Ok(_) => return Err("existing output or index sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    if text.len() > 1 << 20 {
        return Err("BGZF output exceeds 1 MiB decoded budget".into());
    }
    let mut encoded = Vec::new();
    crate::bgzf_output::write(&mut encoded, text.as_bytes())?;
    if encoded.len() > 1 << 20 {
        return Err("BGZF output exceeds 1 MiB compressed budget".into());
    }
    gatk_rust::output_pair::write_new_file(path, &encoded)?;
    Ok(())
}

/// One new directory is the publication unit; input index selection is unrelated.
pub fn publish_csi_bundle(target: &Path, text: &str) -> Result<()> {
    publish_csi_kind(target, text, false)
}
pub fn publish_merged_csi_bundle(target: &Path, text: &str) -> Result<()> {
    publish_csi_kind(target, text, true)
}
/// Internal transport for newly computed, checked Caller output, never saved input.
pub(crate) fn publish_computed_caller_bundle(target: &Path, text: &str) -> Result<()> {
    publish_named_bundle_with(target, text, true, "sample.g.vcf.gz", build_csi)
}
/// Saved producer text interface only; not wired into HaplotypeCaller.
#[allow(dead_code)]
pub fn publish_producer_csi_bundle(target: &Path, reference: &str, text: &str) -> Result<()> {
    crate::combine_gvcfs::native::validate_rust_producer(reference, text)?;
    publish_named_bundle_with(target, text, true, "sample.g.vcf.gz", build_csi)
}
fn build_csi(vcf: &Path) -> Result<()> {
    crate::vcf_index::run_quiet(&[
        "-I".into(),
        vcf.to_str().ok_or("UTF-8 output path required")?.into(),
        "--rust-index-format".into(),
        "CSI".into(),
    ])
    .map_err(|e| e.message.into())
}
fn publish_csi_kind(target: &Path, text: &str, gvcf: bool) -> Result<()> {
    publish_bundle_with(target, text, gvcf, build_csi)
}
fn publish_bundle_with(
    target: &Path,
    text: &str,
    gvcf: bool,
    index: impl FnOnce(&Path) -> Result<()>,
) -> Result<()> {
    publish_named_bundle_with(
        target,
        text,
        gvcf,
        if gvcf {
            "merged.g.vcf.gz"
        } else {
            "final.vcf.gz"
        },
        index,
    )
}
fn publish_named_bundle_with(
    target: &Path,
    text: &str,
    gvcf: bool,
    filename: &str,
    index: impl FnOnce(&Path) -> Result<()>,
) -> Result<()> {
    let name = target.file_name().ok_or("new directory name required")?;
    let parent = fs::canonicalize(
        target
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new(".")),
    )?;
    let target = parent.join(name);
    match fs::symlink_metadata(&target) {
        Ok(_) => return Err("output bundle already exists".into()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }
    let mut stage = crate::vcf_workflow::Stage::new(&parent).map_err(|e| e.message)?;
    let vcf = stage.path.join(filename);
    publish(&vcf, text, gvcf)?;
    index(&vcf)?;
    let csi = fs::File::open(stage.path.join(format!("{filename}.csi")))?;
    crate::vcf_csi::validate(
        crate::vcf_index_stream::Lines::complete(csi).with_decoded_limit(1 << 20),
    )?;
    crate::directory_publish::publish(&stage.path, &target)?;
    stage.published = true;
    Ok(())
}
#[cfg(all(test, target_os = "linux"))]
mod bundle_tests {
    use super::*;
    #[test]
    #[ignore = "explicit saved text files only, no caller or BAM"]
    fn saved_producer_publish_probe() {
        let input = std::env::var("GATKRS_SAVED_PRODUCER").unwrap();
        let reference = std::env::var("GATKRS_SAVED_REFERENCE").unwrap();
        let output = std::env::var("GATKRS_PRODUCER_BUNDLE").unwrap();
        let text = crate::combine_gvcfs::native::read_small(Path::new(&input)).unwrap();
        let reference = crate::combine_gvcfs::native::read_small(Path::new(&reference)).unwrap();
        publish_producer_csi_bundle(Path::new(&output), &reference, &text).unwrap();
    }
    #[test]
    fn index_failures_after_vcf_and_partial_index_leave_no_bundle_or_stage() {
        let root = crate::vcf_workflow::Stage::new(&std::env::temp_dir()).unwrap();
        for (gvcf, partial) in [(false, false), (false, true), (true, false), (true, true)] {
            let out = root.path.join(if partial { "partial" } else { "failed" });
            let result = publish_bundle_with(&out, "header-only diagnostic", gvcf, |vcf| {
                assert!(vcf.is_file());
                if partial {
                    let mut index = vcf.as_os_str().to_os_string();
                    index.push(".csi");
                    fs::write(index, b"partial")?;
                }
                Err("injected index write failure".into())
            });
            assert!(result.is_err());
            assert!(!out.exists());
            assert_eq!(fs::read_dir(&root.path).unwrap().count(), 0);
        }
    }
    #[test]
    fn invalid_generated_index_is_not_published() {
        let root = crate::vcf_workflow::Stage::new(&std::env::temp_dir()).unwrap();
        for gvcf in [false, true] {
            let out = root.path.join("invalid");
            let result = publish_bundle_with(&out, "diagnostic", gvcf, |vcf| {
                let mut side = vcf.as_os_str().to_os_string();
                side.push(".csi");
                fs::write(side, b"invalid index")?;
                Ok(())
            });
            assert!(result.is_err());
            assert!(!out.exists());
            assert_eq!(fs::read_dir(&root.path).unwrap().count(), 0);
        }
    }
}
