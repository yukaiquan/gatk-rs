//! Explicit disjoint single-SNP/reference-only experiments; never inference fallback.
use crate::Failure;
use gatk_rust::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::{collections::BTreeMap, fs, path::Path};
const HELP: &str = "EXPERIMENTAL, not general HaplotypeCaller.\nUsage: gatkrs HaplotypeCaller --rust-experimental true -R REF.fa -I READS.bam -L CONTIG:START-END -ERC GVCF -O NEW.g.vcf --create-output-variant-index false\nDefault: bounded unpaired single-sample isolated heterozygous SNP plus reference blocks. Optional --rust-reference-only true selects the separate MAPQ60 forward reference-only block profile. No reference-only fallback, paired reads, multiple sites, indels, ordinary VCF or other ploidies. See docs/HAPLOTYPE-EXPERIMENTAL.md.";
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args == ["--help"] {
        println!("{HELP}");
        return Ok(());
    }
    let mut options = BTreeMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        if !matches!(
            key.as_str(),
            "--rust-experimental"
                | "-R"
                | "-I"
                | "-L"
                | "-ERC"
                | "-O"
                | "--create-output-variant-index"
                | "--rust-reference-only"
        ) {
            return Err(Failure::cli(format!(
                "unsupported HaplotypeCaller argument: {key}"
            )));
        }
        let value = iter
            .next()
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        if value.starts_with('-') || options.insert(key.as_str(), value.as_str()).is_some() {
            return Err(Failure::cli("duplicate/missing option value"));
        }
    }
    if [
        "--rust-experimental",
        "-R",
        "-I",
        "-L",
        "-ERC",
        "-O",
        "--create-output-variant-index",
    ]
    .iter()
    .any(|k| !options.contains_key(k))
        || options
            .get("--rust-reference-only")
            .is_some_and(|v| *v != "true")
        || options.get("--rust-experimental") != Some(&"true")
        || options.get("-ERC") != Some(&"GVCF")
        || options.get("--create-output-variant-index") != Some(&"false")
    {
        return Err(Failure::cli(HELP));
    }
    execute(&options).map_err(|e| Failure::from(e.to_string()))
}
fn execute(o: &BTreeMap<&str, &str>) -> Result<(), Box<dyn std::error::Error>> {
    let dest = o["-O"];
    if !Path::new(dest)
        .file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|s| {
            s.strip_suffix(".g.vcf")
                .is_some_and(|s| !s.trim().is_empty())
        })
    {
        return Err("new plain .g.vcf required".into());
    }
    let (contig, range) = o["-L"]
        .split_once(':')
        .ok_or("one explicit interval required")?;
    let (start, end) = range.split_once('-').ok_or("explicit start-end required")?;
    if contig.is_empty()
        || !start.bytes().all(|b| b.is_ascii_digit())
        || !end.bytes().all(|b| b.is_ascii_digit())
    {
        return Err("one explicit interval required".into());
    }
    let (start, end) = (start.parse::<u32>()?, end.parse::<u32>()?);
    if start == 0 || end < start || end > 2000 {
        return Err("bounded interval required".into());
    }
    for suffix in ["", ".idx", ".tbi", ".csi"] {
        match fs::symlink_metadata(format!("{dest}{suffix}")) {
            Ok(_) => return Err("existing output or sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    if o.get("--rust-reference-only") == Some(&"true") {
        let output = gatk_rust::reference_confidence_bam::call(
            Path::new(o["-I"]),
            Path::new(o["-R"]),
            contig,
            start as usize,
            end as usize,
            gatk_rust::reference_confidence_bam::OutputMode::Blocks,
        )?;
        gatk_rust::output_pair::write_new_file(Path::new(dest), output.as_bytes())?;
        return Ok(());
    }
    let config = Config {
        bam: o["-I"].into(),
        fasta: o["-R"].into(),
        intervals: Some(o["-L"].into()),
        pcr_model: PcrModel::Conservative,
        evidence: EvidenceProfile::QuietInterval,
        read_access: ReadAccess::Scan,
        clipping: Clipping::DisjointIndel,
        inactive: InactivePolicy::CoveredReference,
    };
    let output = gatk_rust::isolated_snp_annotations::call(&config)?;
    gatk_rust::output_pair::write_new_file(Path::new(dest), output.as_bytes())?;
    Ok(())
}
