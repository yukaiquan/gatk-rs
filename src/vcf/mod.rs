//! Reading, checking and writing VCF files, shared by the VCF tools.
//!
//! The calling pipeline has its own, faster GVCF reader and writer in `calling`.
pub(crate) mod attributes;
pub(crate) mod bgzf_lines;
pub(crate) mod canonical;
pub(crate) mod csi;
pub(crate) mod filter_order;
pub(crate) mod genotype;
pub(crate) mod genotypes;
pub(crate) mod input;
pub(crate) mod output;
pub(crate) mod properties;
pub(crate) mod quality;
pub(crate) mod scan;
pub(crate) mod stage;
pub(crate) mod tabix;
pub(crate) mod tribble;
