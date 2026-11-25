//! Bounded experimental gVCF transport; decoding does not broaden schema admission.
use std::{
    fs::{self, File},
    io::Read,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const LIMIT: u64 = 1 << 20;
pub fn read(path: &Path) -> Result<String> {
    if !path.to_str().is_some_and(|s| s.ends_with(".g.vcf.gz")) {
        return super::combine_gvcfs::native::read_small(path);
    }
    let file = File::open(path)?;
    if !file.metadata()?.is_file() || file.metadata()?.len() > LIMIT {
        return Err("BGZF input must be regular and at most 1 MiB compressed".into());
    }
    // This narrow transport supports TBI only; never silently select sidecars.
    for suffix in [".csi", ".idx"] {
        match fs::symlink_metadata(format!("{}{suffix}", path.display())) {
            Ok(_) => {
                return Err("experimental compressed gVCF requires only TBI, not CSI/IDX".into());
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    let index = File::open(format!("{}.tbi", path.display()))?;
    if !index.metadata()?.is_file() || index.metadata()?.len() > LIMIT {
        return Err("TBI must be regular and at most 1 MiB".into());
    }
    crate::vcf_input::require_compressed_index(path).map_err(|e| e.message)?;
    let mut reader = crate::vcf_index_stream::Lines::complete(file).with_decoded_limit(LIMIT);
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    Ok(String::from_utf8(bytes)?)
}
