//! Historical environment adapter for the shared, explicit library calling API.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{env, path::Path};
fn flag(name: &str, error: &'static str) -> Result<bool, Box<dyn std::error::Error>> {
    match env::var(name).as_deref() {
        Ok("1") => Ok(true),
        Err(env::VarError::NotPresent) => Ok(false),
        _ => Err(error.into()),
    }
}
fn run() -> Result<bounded_caller::CallOutput, Box<dyn std::error::Error>> {
    let bam = env::var("GATK_RS_OWNERSHIP_BAM")?.into();
    let fasta = env::var("GATK_RS_OWNERSHIP_FASTA")?.into();
    let pcr_model = match env::var("GATK_RS_OWNERSHIP_MODEL")?.as_str() {
        "NONE" => PcrModel::None,
        "CONSERVATIVE" => PcrModel::Conservative,
        _ => return Err("unsupported PCR model".into()),
    };
    let quiet = flag(
        "GATK_RS_OWNERSHIP_QUIET_INTERVAL",
        "invalid test-only quiet interval option",
    )?;
    let disconnected = flag(
        "GATK_RS_OWNERSHIP_DISCONNECTED",
        "disconnected audit requires quiet-interval option",
    )?;
    if disconnected && !quiet {
        return Err("disconnected audit requires quiet-interval option".into());
    }
    let padded = flag(
        "GATK_RS_OWNERSHIP_PADDED_READS",
        "padded-read audit requires explicit quiet-interval option",
    )?;
    if padded && !quiet {
        return Err("padded-read audit requires explicit quiet-interval option".into());
    }
    if disconnected && !padded {
        return Err("disconnected audit requires padded-read option".into());
    }
    let shared = flag(
        "GATK_RS_OWNERSHIP_SHARED_DOMAINS",
        "shared-domain audit requires disconnected and padded-read options",
    )?;
    if shared && !(disconnected && padded) {
        return Err("shared-domain audit requires disconnected and padded-read options".into());
    }
    let snp = flag(
        "GATK_RS_OWNERSHIP_SHARED_SNP",
        "shared SNP audit requires shared-domain option",
    )?;
    if snp && !shared {
        return Err("shared SNP audit requires shared-domain option".into());
    }
    let indel_error =
        "shared indel audit requires shared domains, disjoint clipping and no shared SNP option";
    let indel = flag("GATK_RS_OWNERSHIP_SHARED_INDEL", indel_error)?;
    if indel
        && !(shared && !snp && env::var("GATK_RS_OWNERSHIP_DISJOINT_CLIP").as_deref() == Ok("1"))
    {
        return Err(indel_error.into());
    }
    let clipping = if flag(
        "GATK_RS_OWNERSHIP_DISJOINT_CLIP",
        "invalid test-only disjoint clipping option",
    )? {
        Clipping::DisjointIndel
    } else {
        Clipping::InternalIndel
    };
    let read_access = if flag(
        "GATK_RS_OWNERSHIP_INDEXED",
        "invalid test-only indexed option",
    )? {
        ReadAccess::Indexed
    } else {
        ReadAccess::Scan
    };
    let evidence = if indel {
        EvidenceProfile::SharedIndel
    } else if snp {
        EvidenceProfile::SharedSnp
    } else if shared {
        EvidenceProfile::SharedReference
    } else if disconnected {
        EvidenceProfile::Disconnected
    } else if padded {
        EvidenceProfile::QuietPadded
    } else if quiet {
        EvidenceProfile::QuietInterval
    } else {
        EvidenceProfile::WholeContig
    };
    bounded_caller::call(&Config {
        bam,
        fasta,
        intervals: env::var("GATK_RS_OWNERSHIP_INTERVALS").ok(),
        pcr_model,
        evidence,
        read_access,
        clipping,
        inactive: InactivePolicy::Reject,
    })
}
#[test]
#[ignore = "input-driven independent activity attachment audit"]
fn audit() {
    let bounded_caller::CallOutput { vcf, trace } = run().unwrap();
    let output = std::env::var("GATK_RS_OWNERSHIP_OUTPUT").unwrap();
    let diagnostic = std::env::var("GATK_RS_OWNERSHIP_TRACE").unwrap();
    gatk_rust::output_pair::write_new_pair(
        (Path::new(&output), vcf.as_bytes()),
        (Path::new(&diagnostic), trace.as_bytes()),
    )
    .unwrap();
}
