//! BAM or CRAM -> GVCF -> joint VCF.
//!
//! It follows the published GATK 4.7 algorithms closely; on the test cohorts
//! its records are identical to GATK 4.7.0.0's (scripts/general/identical.py).
//! See docs/GENERAL-PIPELINE.md.
//!
//! Much of it is translated from GATK 4.7.0.0 (Copyright 2021 Broad Institute,
//! Inc., Apache License 2.0) and changed; NOTICE lists the other sources.

pub mod activity;
pub mod align;
mod annotation;
mod band;
pub mod bytes;
pub mod caller;
pub mod cmath;
pub mod combine;
pub mod compress;
pub mod cram_mates;
pub mod crew;
pub mod few;
pub mod files;
pub mod filters;
pub mod genotype;
pub mod gkl;
pub mod gsw;
pub mod gvcf;
pub mod hc;
pub mod header;
mod inflate;
mod info;
pub mod inputs;
mod intel_libm;
pub mod io;
pub mod jmath;
pub mod joint;
pub mod number;
pub mod pcr_error;
pub mod pileup;
pub mod progress;
pub mod read;
pub mod realign;
pub mod rta;
#[cfg(any(test, not(target_arch = "x86_64")))]
mod sse;
pub mod vcfout;
