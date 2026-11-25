//! Internal plain-file region handoff. No public CLI or new input profile.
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
