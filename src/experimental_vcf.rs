//! Experimental single-site serialization; no caller annotations or confidence.
use crate::{assembly_paths::AssemblyPaths, diploid_genotyping::genotype_site};
/// Computes the bounded site first, then renders a complete one-record VCF 4.2.
/// Missing QUAL/FILTER/INFO explicitly mean unavailable/not applied, never PASS.
pub fn render_single_site_vcf(
    assembly: &AssemblyPaths,
    matrix: &[Vec<f64>],
    contig: &str,
    start: u32,
    contig_length: u32,
    sample: &str,
) -> Result<String, &'static str> {
    render_vcf(
        assembly,
        matrix,
        contig,
        start,
        contig_length,
        sample,
        false,
    )
}
/// Opt-in regional SNP serialization from complete haplotype likelihood rows.
pub fn render_multi_snp_vcf(
    assembly: &AssemblyPaths,
    matrix: &[Vec<f64>],
    contig: &str,
    start: u32,
    contig_length: u32,
    sample: &str,
) -> Result<String, &'static str> {
    render_vcf(assembly, matrix, contig, start, contig_length, sample, true)
}
fn render_vcf(
    assembly: &AssemblyPaths,
    matrix: &[Vec<f64>],
    contig: &str,
    start: u32,
    contig_length: u32,
    sample: &str,
    multiple: bool,
) -> Result<String, &'static str> {
    if sample.is_empty()
        || sample == "."
        || sample.len() > 255
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err(
            "sample requires 1..255 ASCII letters/digits/underscore/dot/hyphen, excluding dot alone",
        );
    }
    if contig == "."
        || contig_length == 0
        || contig_length > i32::MAX as u32
        || start == 0
        || u64::from(start) + assembly.graph.reference_bases.len() as u64
            > u64::from(contig_length) + 1
    {
        return Err("reference slice must fit an explicit positive contig length");
    }
    let genotypes = if multiple {
        crate::multi_site::genotype_snps(assembly, matrix, contig, start)?
    } else {
        vec![genotype_site(assembly, matrix, contig, start)?]
    };
    let mut records = String::new();
    for g in genotypes {
        let e = &g.event;
        let gt = g
            .likelihoods
            .genotype
            .map_or("./.".to_string(), |a| format!("{}/{}", a[0], a[1]));
        let pl = g
            .likelihoods
            .pl
            .iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(",");
        records.push_str(&format!(
            "{}\t{}\t.\t{}\t{}\t.\t.\t.\tGT:PL\t{gt}:{pl}\n",
            e.contig,
            e.start,
            String::from_utf8_lossy(&e.reference),
            String::from_utf8_lossy(&e.alternate)
        ));
    }
    let source = if multiple {
        "gatk-rust-experimental-regional-snps"
    } else {
        "gatk-rust-experimental-single-site"
    };
    Ok(format!(
        "##fileformat=VCFv4.2\n##source={source}\n##gatk_rust_scope=Experimental_candidate_genotype_not_complete_HaplotypeCaller\n##gatk_rust_unavailable=QUAL_GQ_DP_AD_annotations_reference_confidence\n##contig=<ID={contig},length={contig_length}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Unphased bounded diploid assignment\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled genotype likelihoods\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n{records}"
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly_paths::{CandidatePath, prune_and_extract};
    #[test]
    fn missing_confidence_and_metadata_guards() {
        let mut a = prune_and_extract(2, b"ACGT", &[], 0).unwrap();
        a.candidates.push(CandidatePath {
            bases: b"AGGT".to_vec(),
            score: -1.0,
        });
        let matrix = vec![vec![-1.0, -10.0], vec![-10.0, -1.0]];
        let v = render_single_site_vcf(&a, &matrix, "syn", 101, 104, "sample").unwrap();
        assert!(v.contains("syn\t102\t.\tC\tG\t.\t.\t.\tGT:PL\t0/1:84,0,84"));
        assert!(!v.contains("PASS"));
        assert!(render_single_site_vcf(&a, &matrix, "syn", 101, 103, "sample").is_err());
        assert!(render_single_site_vcf(&a, &matrix, "syn", 101, 104, "bad\nsample").is_err());
        assert!(render_single_site_vcf(&a, &matrix, "syn", 101, 104, ".").is_err());
    }
}
