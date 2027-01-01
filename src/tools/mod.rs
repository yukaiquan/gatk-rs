//! The commands of `gatkrs`, one module each.
use crate::Failure;

mod calling;
mod count_reads;
mod count_variants;
mod fasta_reference_maker;
mod gather_vcfs;
mod get_sample_name;
mod index_feature_file;
mod jexl;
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

/// The commands of GATK's engine that leave its options for logging, memory
/// and cloud access to [`crate::options::without_no_effect`].
const ENGINE: &[&str] = &[
    "SelectVariants",
    "VariantFiltration",
    "VariantsToTable",
    "CountVariants",
    "ValidateVariants",
    "IndexFeatureFile",
    "CountReads",
    "Pileup",
    "GetSampleName",
    "FastaReferenceMaker",
];

/// Run the command `name`.
pub(crate) fn run(name: &str, args: &[String]) -> Result<(), Failure> {
    dispatch(name, args).map_err(|failure| with_input(args, failure))
}

/// Say which file an error in the input is about, if the command reads one only.
fn with_input(args: &[String], failure: Failure) -> Failure {
    let keys = ["-V", "--variant", "-I", "--input", "--INPUT"];
    let given = args.windows(2).filter(|x| keys.contains(&x[0].as_str()));
    let mut given: Vec<&String> = given.map(|x| &x[1]).collect();
    given.dedup();
    // An error in the command line, or one that names a file already.
    let mut values = args.iter().filter(|a| a.len() > 3 && !a.starts_with('-'));
    let clear = failure.code == 1 || values.any(|a| failure.message.contains(a.as_str()));
    match given[..] {
        [input] if !clear => failure.about(std::path::Path::new(input)),
        _ => failure,
    }
}

fn dispatch(name: &str, args: &[String]) -> Result<(), Failure> {
    match TOOLS.iter().find(|(tool, _)| *tool == name) {
        Some((_, run)) if ENGINE.contains(&name) => {
            let args = crate::options::without_no_effect(args);
            match name {
                "IndexFeatureFile" => run(&args),
                _ => run(&crate::options::without_defaults(&args)),
            }
        }
        Some((_, run)) => run(args),
        None => Err(Failure::cli(format!(
            "unsupported tool: {name}; gatkrs --help lists the tools"
        ))),
    }
}
