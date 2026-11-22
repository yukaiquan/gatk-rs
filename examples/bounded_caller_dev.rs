//! Isolated developer prototype, not a registered or supported GATK command.
use gatk_rust::bounded_caller::{
    self, Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{collections::BTreeMap, path::PathBuf};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args == ["--help"] {
        println!(
            "DEVELOPER PROTOTYPE: bounded_caller_dev --bam INPUT.bam --reference REF.fa --interval CONTIG:START-END --access scan|indexed --output NEW.vcf\nSingle sample, unpaired, quiet contiguous interval only. Ordinary VCF, no gVCF. Fixed CONSERVATIVE PCR model; strict shared-API admission. Not HaplotypeCaller."
        );
        return Ok(());
    }
    let mut values = BTreeMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2
            || !["--bam", "--reference", "--interval", "--access", "--output"]
                .contains(&pair[0].as_str())
            || values.insert(pair[0].as_str(), pair[1].as_str()).is_some()
        {
            return Err("unknown, duplicate or missing argument; use --help".into());
        }
    }
    if values.len() != 5 {
        return Err("all five named parameters are required".into());
    }
    let bam = PathBuf::from(values["--bam"]);
    let fasta = PathBuf::from(values["--reference"]);
    let output = PathBuf::from(values["--output"]);
    let name = output
        .file_name()
        .and_then(|v| v.to_str())
        .ok_or("invalid output filename")?;
    let lower = name.to_ascii_lowercase();
    if !name.ends_with(".vcf")
        || lower.ends_with(".g.vcf")
        || lower.ends_with(".gvcf")
        || name == ".vcf"
    {
        return Err(
            "output must be a new ordinary .vcf; compressed and gVCF formats unsupported".into(),
        );
    }
    if bam.extension().and_then(|v| v.to_str()) != Some("bam")
        || ![Some("fa"), Some("fasta")].contains(&fasta.extension().and_then(|v| v.to_str()))
    {
        return Err("only local .bam and indexed .fa/.fasta inputs supported".into());
    }
    if !bam.is_file() || !fasta.is_file() {
        return Err("inputs must be existing local regular files".into());
    }
    if std::fs::symlink_metadata(&output).is_ok() {
        return Err("output already exists".into());
    }
    let interval = values["--interval"];
    if interval.contains(';')
        || interval.contains(',')
        || !interval.contains(':')
        || !interval.contains('-')
    {
        return Err("exactly one explicit contiguous interval required".into());
    }
    let read_access = match values["--access"] {
        "scan" => ReadAccess::Scan,
        "indexed" => ReadAccess::Indexed,
        _ => return Err("access must be scan or indexed".into()),
    };
    let result = bounded_caller::call(&Config {
        bam,
        fasta,
        intervals: Some(interval.into()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    })?;
    gatk_rust::output_pair::write_new_file(&output, result.vcf.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("bounded_caller_dev: {e}");
        std::process::exit(2);
    }
}
