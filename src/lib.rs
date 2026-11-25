//! Experimental reusable calling foundations; no variant caller is exposed yet.
pub mod activity;
pub mod activity_evidence;
pub mod activity_posterior;
pub mod activity_regions;
pub mod assembly_paths;
pub mod caller_quality;
pub mod candidate_events;
pub mod candidate_likelihoods;
pub mod diploid_genotyping;
pub mod experimental_vcf;
pub use reference::fai_access;
pub use reference::session as reference_session;
pub mod fragment_quality;
pub mod haplotype_alignment;
pub mod likelihood_postprocess;
pub mod multi_site;
pub mod output_pair;
pub mod pairhmm;
pub mod pcr_error;
pub mod read_clipping;
pub mod read_threading;
pub mod region_calls;

#[allow(dead_code)]
mod bam;
#[allow(dead_code)]
mod bam_index;
mod format_error;
#[allow(dead_code)]
mod interval;
#[allow(dead_code)]
mod reference;
use format_error::Failure;
pub mod bounded_caller;

#[path = "../joint-oracle/site-qual/model.rs"]
pub mod allele_frequency;
pub mod bounded_annotations;
pub mod isolated_snp_annotations;
pub mod nonref_likelihoods;
pub mod number_g;
pub mod reference_confidence;
pub mod reference_confidence_bam;

pub mod paired_evidence;

mod dangling_tail;

pub mod inbreeding_coeff;

#[cfg(test)]
mod bgzf_output;
pub mod diagnostic_gvcf_input;
#[allow(dead_code)]
mod tabix;
#[allow(dead_code)]
mod vcf_csi;
#[allow(dead_code)]
mod vcf_index_stream;

pub mod directory_publish;

pub mod csi_association;

pub mod poly_number_g;

pub mod poly_subset;

pub mod poly_af;
pub mod poly_nonref;
