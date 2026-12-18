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

pub mod bgzf_output;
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

pub mod mixed_ploidy_input;

pub mod combined_block_input;

pub mod retained_mixed_calls;

pub mod mixed_af;

pub mod auto_mixed_calls;
pub mod called_frequencies;
pub mod final_quality_annotations;
pub mod genotype_depth_cleanup;
pub mod narrow_vcf_info;
pub mod sample_strand_bias;

pub mod offline_mixed_merge;

pub mod tetraploid_caller_likelihoods;

pub mod tetraploid_reference;

pub mod tetraploid_gvcf;

pub mod absolute_deletion_gvcf_dev;
pub mod absolute_six_deletion_replay;
pub mod deletion_annotations_dev;
pub mod deletion_pair_replay;
pub mod rust_caller_replay;

pub mod absolute_reference_dev;

pub mod absolute_pair_replay;

pub mod absolute_pair_genotype;

pub mod development_csi_bundle;

pub mod absolute_empty_trio;
pub mod general;
