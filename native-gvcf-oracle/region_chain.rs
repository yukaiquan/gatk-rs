//! Shared plain-file region handoff used by the explicit RustRegionBatch CLI.
//! The input profile is unchanged.
//! Caller owns private staging paths. Each file is published independently;
//! a successful merge remains if later genotyping fails. This is not a transaction.
use gatk_rust::{diagnostic_gvcf_input, output_pair, reference_session::Session};
use std::path::Path;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// Stores only the audited reference, never sample or genotype evidence.
pub struct Context {
    reference: Session,
}
impl Context {
    pub fn open(reference: &Path) -> Result<Self> {
        Ok(Self {
            reference: Session::open(reference)?,
        })
    }
    pub fn combine(&mut self, a: &str, b: &str, new_merged: &Path) -> Result<()> {
        let merged = super::native::merge_region_session(&mut self.reference, a, b)?;
        self.reference.check_unchanged()?;
        output_pair::write_new_file(new_merged, merged.as_bytes())?;
        Ok(())
    }
    pub fn genotype(&mut self, merged: &Path, new_final: &Path) -> Result<()> {
        // Open the actual saved bytes. No Combine result or sample data is passed.
        let text = diagnostic_gvcf_input::read(merged, false)?;
        let result = super::input::genotype_session(
            &mut self.reference,
            &text,
            super::input::Producer::Rust,
            true,
        )?;
        self.reference.check_unchanged()?;
        output_pair::write_new_file(new_final, result.as_bytes())?;
        Ok(())
    }
    pub fn completed_requests(&self) -> u64 {
        self.reference.completed_requests()
    }
    pub fn audited_bytes(&self) -> u64 {
        self.reference.audited_bytes()
    }
}

/// One independent region request; paths are read serially, not preloaded.
pub struct Request<'a> {
    pub first: &'a Path,
    pub second: &'a Path,
    pub destination: &'a Path,
}
impl Context {
    /// At most 32 requests per call, ordered results and isolated ordinary errors.
    /// Each successful directory is atomic; the batch as a whole is not atomic.
    pub fn batch(
        &mut self,
        requests: &[Request<'_>],
    ) -> Result<Vec<std::result::Result<(), String>>> {
        if requests.is_empty() || requests.len() > 32 {
            return Err("region batch requires 1..32 independent requests".into());
        }
        Ok(requests
            .iter()
            .map(|request| self.publish_request(request).map_err(|e| e.to_string()))
            .collect())
    }
    fn publish_request(&mut self, request: &Request<'_>) -> Result<()> {
        use std::{
            fs,
            sync::atomic::{AtomicU64, Ordering},
        };
        static NEXT: AtomicU64 = AtomicU64::new(0);
        self.reference.check_unchanged()?;
        match fs::symlink_metadata(request.destination) {
            Ok(_) => return Err("batch destination already exists".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
        let parent = request
            .destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let parent = fs::canonicalize(parent)?;
        let name = request
            .destination
            .file_name()
            .ok_or("batch destination must name a new directory")?;
        let destination = parent.join(name);
        let stage = parent.join(format!(
            ".gatk-region-batch-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(&stage)?;
        let result = (|| -> Result<()> {
            let a = diagnostic_gvcf_input::read(request.first, false)?;
            let b = diagnostic_gvcf_input::read(request.second, false)?;
            let merged = stage.join("merged.g.vcf");
            self.combine(&a, &b, &merged)?;
            // genotype independently reopens this request's actual saved file.
            self.genotype(&merged, &stage.join("final.vcf"))?;
            self.reference.check_unchanged()?;
            gatk_rust::directory_publish::publish(&stage, &destination)?;
            Ok(())
        })();
        match result {
            Ok(()) => Ok(()),
            Err(primary) => match fs::remove_dir_all(&stage) {
                Ok(()) => Err(primary),
                Err(cleanup) => Err(format!(
                    "{primary}; staging cleanup failed at {}: {cleanup}",
                    stage.display()
                )
                .into()),
            },
        }
    }
}
