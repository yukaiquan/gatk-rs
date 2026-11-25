//! Installed diagnostic example, not a production calling command.
#[allow(dead_code)]
#[path = "../src/bgzf_output.rs"]
mod bgzf;
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/artificial_long_shard.rs"]
mod shard;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
struct Stage(PathBuf, bool);
impl Drop for Stage {
    fn drop(&mut self) {
        if !self.1
            && self.0.exists()
            && let Err(e) = fs::remove_dir_all(&self.0)
        {
            eprintln!("staging cleanup failed at {}: {e}", self.0.display());
        }
    }
}
fn stage(parent: &Path) -> Result<Stage> {
    #[cfg(not(target_os = "linux"))]
    return Err("Linux required".into());
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::DirBuilderExt;
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        for n in 0..100 {
            let p = parent.join(format!(
                ".gatkrs-artificial-stage-{}-{stamp}-{n}",
                std::process::id()
            ));
            match fs::DirBuilder::new().mode(0o700).create(&p) {
                Ok(()) => return Ok(Stage(p, false)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e.into()),
            }
        }
        Err("cannot allocate private stage".into())
    }
}
fn execute(a: &[String]) -> Result<()> {
    if a.len() != 6 || a[0] != "--artificial-contract" {
        return Err(
            "expected --artificial-contract REF.fa A.g.vcf B.g.vcf /absolute/gatkrs NEW_DIRECTORY"
                .into(),
        );
    }
    let reference = fs::canonicalize(&a[1])?;
    let left = gatk_rust::diagnostic_gvcf_input::read(Path::new(&a[2]), false)?;
    let right = gatk_rust::diagnostic_gvcf_input::read(Path::new(&a[3]), false)?;
    let indexer = Path::new(&a[4]);
    if !indexer.is_absolute() || !indexer.metadata()?.is_file() {
        return Err("absolute installed gatkrs path required".into());
    }
    let indexer = fs::canonicalize(indexer)?;
    let target = Path::new(&a[5]);
    let name = target.file_name().ok_or("target directory name")?;
    let parent = fs::canonicalize(
        target
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new(".")),
    )?;
    let target = parent.join(name);
    match fs::symlink_metadata(&target) {
        Ok(_) => return Err("output directory already exists".into()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e.into()),
    }
    let mut staging = stage(&parent)?;
    let merged_path = staging.0.join("merged.g.vcf.gz");
    let mut merge_session = gatk_rust::reference_session::Session::open(&reference)?;
    {
        let (merged, _unused) = shard::run_high(&mut merge_session, &left, &right)?;
        let mut bytes = Vec::new();
        bgzf::write(&mut bytes, merged.as_bytes())?;
        gatk_rust::output_pair::write_new_file(&merged_path, &bytes)?;
    }
    drop(left);
    drop(right);
    let status = Command::new(indexer)
        .env_clear()
        .args(["IndexFeatureFile", "--rust-index-format", "CSI", "-I"])
        .arg(&merged_path)
        .status()?;
    if !status.success() {
        return Err(format!("gatkrs CSI indexing failed: {status}").into());
    }
    // Reopen reference and the actual on-disk merged artifact; no retained merge inputs.
    let mut session = gatk_rust::reference_session::Session::open(&reference)?;
    let final_vcf =
        shard::genotype_high_file(&mut session, &merged_path, shard::MergedSource::Rust, true)?;
    gatk_rust::output_pair::write_new_file(&staging.0.join("final.vcf"), final_vcf.as_bytes())?;
    gatk_rust::output_pair::write_new_file(&staging.0.join("ACCEPTANCE.txt"),b"Artificial two-sample single-SNP contract only. Merge, native CSI generation, and independent merged-file genotype completed. Not an original-oracle comparison or production certification.\n")?;
    session.check_unchanged()?;
    merge_session.check_unchanged()?;
    gatk_rust::directory_publish::publish(&staging.0, &target)?;
    staging.1 = true;
    println!("PASS artificial acceptance bundle: {}", target.display());
    Ok(())
}
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args == ["--help"] {
        println!(
            "Artificial high-coordinate acceptance only (Linux).\n--artificial-contract REF.fa A.g.vcf B.g.vcf /absolute/gatkrs NEW_DIRECTORY\nRequires audited artificial schemas, two samples, one SNP above 2^29, one fully validated contig in (2^29, 2^29+4096]. Never accepts general production data. Publishes a new directory atomically without replacement."
        );
        return;
    }
    if let Err(e) = execute(&args) {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
