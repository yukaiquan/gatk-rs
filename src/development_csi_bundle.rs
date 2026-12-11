//! Development-only VCF/gVCF bundle. Native indexer is an explicit executable,
//! never looked up on PATH. Atomic visibility, not power-loss durability.
use std::{
    fs, io,
    path::{Path, PathBuf},
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
struct Stage(PathBuf);
impl Drop for Stage {
    fn drop(&mut self) {
        if let Err(e) = fs::remove_dir_all(&self.0)
            && e.kind() != io::ErrorKind::NotFound
        {
            eprintln!("bundle staging cleanup failed: {e}");
        }
    }
}
fn stage(parent: &Path) -> Result<Stage> {
    #[cfg(not(target_os = "linux"))]
    return Err("Linux atomic directory publication required".into());
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::DirBuilderExt;
        let time = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        for i in 0..100 {
            let p = parent.join(format!(".gatk-dev-csi-{}-{time}-{i}", std::process::id()));
            match fs::DirBuilder::new().mode(0o700).create(&p) {
                Ok(()) => return Ok(Stage(p)),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => (),
                Err(e) => return Err(e.into()),
            }
        }
        Err("cannot reserve private bundle stage".into())
    }
}
/// Publish final.vcf.gz and final.vcf.gz.csi together into one new directory.
/// `indexer` must name the matching installed Rust gatkrs build explicitly.
pub fn publish(target: &Path, text: &str, indexer: &Path) -> Result<()> {
    publish_named(target, text, indexer, "final.vcf.gz")
}
/// Publish a validated development Caller product; this does not admit new inputs.
pub fn publish_gvcf(target: &Path, text: &str, indexer: &Path) -> Result<()> {
    publish_named(target, text, indexer, "sample.g.vcf.gz")
}
fn publish_named(target: &Path, text: &str, indexer: &Path, filename: &str) -> Result<()> {
    if !indexer.is_absolute() || !indexer.is_file() {
        return Err("absolute native gatkrs executable required".into());
    }
    publish_with(
        target,
        text,
        filename,
        crate::output_pair::write_new_file,
        |vcf| {
            let output = std::process::Command::new(indexer)
                .env("PATH", "")
                .arg("IndexFeatureFile")
                .arg("-I")
                .arg(vcf)
                .args(["--rust-index-format", "CSI"])
                .output()?;
            if !output.status.success() {
                return Err(format!(
                    "native CSI index stage failed: {}",
                    String::from_utf8_lossy(&output.stderr)
                )
                .into());
            }
            Ok(())
        },
    )
}
fn publish_with(
    target: &Path,
    text: &str,
    filename: &str,
    write: impl FnOnce(&Path, &[u8]) -> io::Result<()>,
    index: impl FnOnce(&Path) -> Result<()>,
) -> Result<()> {
    if text.len() > 1 << 20 {
        return Err("decoded bundle budget exceeds 1 MiB".into());
    }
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
        Err(e) if e.kind() == io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }
    let stage = stage(&parent)?;
    let vcf = stage.0.join(filename);
    let mut bytes = Vec::new();
    crate::bgzf_output::write(&mut bytes, text.as_bytes())?;
    if bytes.len() > 1 << 20 {
        return Err("compressed bundle budget exceeds 1 MiB".into());
    }
    write(&vcf, &bytes)?;
    index(&vcf)?;
    let csi = stage.0.join(format!("{filename}.csi"));
    let decoded =
        crate::csi_association::read_checked(fs::File::open(&vcf)?, fs::File::open(csi)?)?;
    if decoded != text || fs::read(&vcf)? != bytes {
        return Err("staged bundle differs from generated text/bytes".into());
    }
    crate::directory_publish::publish(&stage.0, &target)?;
    Ok(())
}
#[cfg(all(test, target_os = "linux"))]
mod tests {
    use super::*;
    #[test]
    fn gvcf_partial_sidecar_is_removed_with_stage() {
        let root = stage(&std::env::temp_dir()).unwrap();
        let target = root.0.join("result");
        assert!(
            publish_with(
                &target,
                "placeholder",
                "sample.g.vcf.gz",
                crate::output_pair::write_new_file,
                |p| {
                    assert_eq!(p.file_name().unwrap(), "sample.g.vcf.gz");
                    fs::write(p.with_file_name("sample.g.vcf.gz.csi"), b"partial")?;
                    Err("injected gVCF index failure".into())
                },
            )
            .is_err()
        );
        assert!(!target.exists());
        assert_eq!(fs::read_dir(&root.0).unwrap().count(), 0);
    }
    #[test]
    fn partial_writes_and_index_failures_never_publish() {
        let root = stage(&std::env::temp_dir()).unwrap();
        let target = root.0.join("result");
        assert!(
            publish_with(
                &target,
                "placeholder",
                "final.vcf.gz",
                |p, _| {
                    fs::write(p, b"partial")?;
                    Err(io::Error::other("injected write/flush failure"))
                },
                |_| unreachable!()
            )
            .is_err()
        );
        assert_eq!(fs::read_dir(&root.0).unwrap().count(), 0);
        for partial in [false, true] {
            assert!(
                publish_with(
                    &target,
                    "placeholder",
                    "final.vcf.gz",
                    crate::output_pair::write_new_file,
                    |p| {
                        if partial {
                            fs::write(p.with_file_name("final.vcf.gz.csi"), b"partial")?;
                        }
                        Err("injected sidecar failure".into())
                    }
                )
                .is_err()
            );
            assert!(!target.exists());
            assert_eq!(fs::read_dir(&root.0).unwrap().count(), 0);
        }
    }
    #[test]
    fn malformed_sidecar_and_existing_target_fail_closed() {
        let root = stage(&std::env::temp_dir()).unwrap();
        let target = root.0.join("result");
        assert!(
            publish_with(
                &target,
                "placeholder",
                "final.vcf.gz",
                crate::output_pair::write_new_file,
                |p| {
                    fs::write(p.with_file_name("final.vcf.gz.csi"), b"invalid")?;
                    Ok(())
                }
            )
            .is_err()
        );
        assert_eq!(fs::read_dir(&root.0).unwrap().count(), 0);
        fs::create_dir(&target).unwrap();
        assert!(
            publish_with(
                &target,
                "placeholder",
                "final.vcf.gz",
                |_, _| panic!("must reject before write"),
                |_| unreachable!()
            )
            .is_err()
        );
        assert!(target.is_dir());
    }
}
