//! General (non-profile) BAM/CRAM -> GVCF -> joint VCF pipeline.
//!
//! Unlike the bounded profiles elsewhere in this crate, this module aims to
//! run on arbitrary real data. It follows the published GATK 4.7 algorithms
//! closely; on the simulated test cohorts its records are identical to
//! GATK 4.7.0.0's (scripts/general/identical.py). See docs/GENERAL-PIPELINE.md.
//!
//! Much of it is translated from GATK 4.7.0.0 (Copyright 2021 Broad Institute,
//! Inc., Apache License 2.0) and changed; NOTICE lists the other sources.

pub mod align;
pub mod assembly;
pub mod caller;
pub mod cmath;
pub mod combine;
pub mod genotype;
pub mod gkl;
pub mod gsw;
pub mod gvcf;
pub mod hc;
#[cfg(target_arch = "x86_64")]
mod intel_libm;
pub mod io;
pub mod jmath;
pub mod joint;
pub mod pileup;
pub mod read;
pub mod realign;
pub mod rta;
pub mod vcfout;
