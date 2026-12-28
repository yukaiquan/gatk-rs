//! The commands of `gatkrs`, one module each.
use crate::Failure;

mod calling;
mod count_reads;
mod count_variants;
mod fasta_reference_maker;
mod gather_vcfs;
mod get_sample_name;
mod index_feature_file;
mod make_vcf_sample_name_map;
mod mark_duplicates;
mod pileup;
mod rust_vcf_workflow;
mod select_variants;
mod validate_variants;
mod variant_filtration;
mod variants_to_table;

type Run = fn(&[String]) -> Result<(), Failure>;

/// Every command and the function that runs it on the arguments after its name.
pub(crate) const TOOLS: &[(&str, Run)] = &[
    ("HaplotypeCaller", calling::haplotype_caller),
    ("CombineGVCFs", calling::combine_gvcfs),
    ("GenotypeGVCFs", calling::genotype_gvcfs),
    ("SelectVariants", select_variants::run),
    ("VariantFiltration", variant_filtration::run),
    ("VariantsToTable", variants_to_table::run),
    ("CountVariants", count_variants::run),
    ("ValidateVariants", validate_variants::run),
    ("GatherVcfs", gather_vcfs::run),
    ("IndexFeatureFile", index_feature_file::run),
    ("MarkDuplicates", mark_duplicates::run),
    ("CountReads", count_reads::run),
    ("Pileup", pileup::run),
    ("GetSampleName", get_sample_name::run),
    ("FastaReferenceMaker", fasta_reference_maker::run),
    ("MakeVcfSampleNameMap", make_vcf_sample_name_map::run),
    ("RustVcfWorkflow", rust_vcf_workflow::run),
];

/// Run the command `name`.
pub(crate) fn run(name: &str, args: &[String]) -> Result<(), Failure> {
    match TOOLS.iter().find(|(tool, _)| *tool == name) {
        Some((_, run)) => run(args),
        None => Err(Failure::cli(format!(
            "unsupported tool: {name}; gatkrs --help lists the tools"
        ))),
    }
}
