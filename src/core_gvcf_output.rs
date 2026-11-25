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
