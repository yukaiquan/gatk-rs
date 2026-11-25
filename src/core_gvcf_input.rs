//! Bounded experimental gVCF transport; decoding does not broaden schema admission.
use std::{
    fs::{self, File},
    io::Read,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const LIMIT: u64 = 1 << 20;
pub fn read(path: &Path, csi: bool) -> Result<String> {
    read_mode(path, csi, false)
}
pub fn read_associated(path: &Path) -> Result<String> {
    read_mode(path, true, true)
}
fn read_mode(path: &Path, csi: bool, association: bool) -> Result<String> {
    if !path.to_str().is_some_and(|s| s.ends_with(".g.vcf.gz")) {
        if csi {
            return Err("explicit CSI requires BGZF .g.vcf.gz input".into());
        }
        return super::combine_gvcfs::native::read_small(path);
    }
    let file = File::open(path)?;
    if !file.metadata()?.is_file() || file.metadata()?.len() > LIMIT {
        return Err("BGZF input must be regular and at most 1 MiB compressed".into());
    }
    // Never silently select a sidecar or fall back from the explicit format.
    for suffix in [if csi { ".tbi" } else { ".csi" }, ".idx"] {
        match fs::symlink_metadata(format!("{}{suffix}", path.display())) {
            Ok(_) => {
                return Err("conflicting index sidecar for selected gVCF index format".into());
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    let index = File::open(format!(
        "{}.{}",
        path.display(),
        if csi { "csi" } else { "tbi" }
    ))?;
    if !index.metadata()?.is_file() || index.metadata()?.len() > LIMIT {
        return Err("index must be regular and at most 1 MiB".into());
    }
    if association {
        return gatk_rust::csi_association::read_checked(file, index);
    }
    if csi {
        // CSI is a complete bounded BGZF artifact, not a permissive BAM stream.
        crate::vcf_csi::validate(
            crate::vcf_index_stream::Lines::complete(index).with_decoded_limit(LIMIT),
        )?;
    } else {
        crate::vcf_input::require_compressed_index(path).map_err(|e| e.message)?;
    }
    let mut reader = crate::vcf_index_stream::Lines::complete(file).with_decoded_limit(LIMIT);
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    Ok(String::from_utf8(bytes)?)
}
