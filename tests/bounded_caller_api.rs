//! Direct typed-API audit harness. Environment reads belong only to this test.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{env, path::Path};
#[test]
#[ignore = "synthetic inputs supplied by scripts/shared_caller_api_audit.py"]
fn explicit_config() {
    let get = |key| env::var(key).unwrap();
    let evidence = match get("GATK_RS_API_PROFILE").as_str() {
        "whole" => EvidenceProfile::WholeContig,
        "quiet" => EvidenceProfile::QuietInterval,
        "padded" => EvidenceProfile::QuietPadded,
        "disconnected" => EvidenceProfile::Disconnected,
        "shared_reference" => EvidenceProfile::SharedReference,
        "shared_snp" => EvidenceProfile::SharedSnp,
        "shared_indel" => EvidenceProfile::SharedIndel,
        _ => panic!("invalid harness profile"),
    };
    let config = Config {
        bam: get("GATK_RS_API_BAM").into(),
        fasta: get("GATK_RS_API_FASTA").into(),
        intervals: env::var("GATK_RS_API_INTERVALS").ok(),
        pcr_model: match get("GATK_RS_API_MODEL").as_str() {
            "NONE" => PcrModel::None,
            "CONSERVATIVE" => PcrModel::Conservative,
            _ => panic!("invalid harness model"),
        },
        evidence,
        read_access: match get("GATK_RS_API_ACCESS").as_str() {
            "scan" => ReadAccess::Scan,
            "indexed" => ReadAccess::Indexed,
            _ => panic!("invalid harness access"),
        },
        clipping: Clipping::DisjointIndel,
        inactive: match env::var("GATK_RS_API_INACTIVE").as_deref() {
            Ok("covered_reference") => InactivePolicy::CoveredReference,
            Ok("reject") | Err(env::VarError::NotPresent) => InactivePolicy::Reject,
            _ => panic!("invalid harness inactive policy"),
        },
    };
    let result = bounded_caller::call(&config).unwrap();
    // Repeated invocation in the same process must not rely on hidden mutable state.
    assert_eq!(result, bounded_caller::call(&config).unwrap());
    let output = get("GATK_RS_API_OUTPUT");
    let trace = get("GATK_RS_API_TRACE");
    gatk_rust::output_pair::write_new_pair(
        (Path::new(&output), result.vcf.as_bytes()),
        (Path::new(&trace), result.trace.as_bytes()),
    )
    .unwrap();
}
