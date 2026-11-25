//! Transport for internal diagnostics only. CSI is structural, not association proof.
use std::{
    fs::{self, File},
    io::Read,
    path::Path,
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const LIMIT: u64 = 1 << 20;
fn file(path: &Path) -> Result<File> {
    let f = File::open(path)?;
    if !f.metadata()?.is_file() || f.metadata()?.len() > LIMIT {
        return Err("diagnostic input requires regular file <=1 MiB".into());
    }
    Ok(f)
}
pub fn read(path: &Path, csi: bool) -> Result<String> {
    let name = path.to_str().ok_or("input path")?;
    let data = if name.ends_with(".g.vcf.gz") {
        if !csi {
            return Err("diagnostic BGZF requires explicit CSI".into());
        }
        for suffix in [".tbi", ".idx"] {
            match fs::symlink_metadata(format!("{name}{suffix}")) {
                Ok(_) => return Err("ambiguous sidecar".into()),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
                Err(e) => return Err(e.into()),
            }
        }
        let index = file(Path::new(&format!("{name}.csi")))?;
        crate::vcf_csi::validate(
            crate::vcf_index_stream::Lines::complete(index).with_decoded_limit(LIMIT),
        )?;
        let mut data = String::new();
        crate::vcf_index_stream::Lines::complete(file(path)?)
            .with_decoded_limit(LIMIT)
            .read_to_string(&mut data)?;
        data
    } else {
        if csi || !(name.ends_with(".g.vcf") || name.ends_with(".gvcf")) {
            return Err("plain .g.vcf/.gvcf or explicit CSI BGZF required".into());
        }
        let mut data = String::new();
        file(path)?.take(LIMIT + 1).read_to_string(&mut data)?;
        data
    };
    if data.len() as u64 > LIMIT {
        return Err("decoded input budget".into());
    }
    Ok(data)
}
