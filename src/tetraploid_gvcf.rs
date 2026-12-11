//! Bounded developer-only 4/6-ploid SNP gVCF; public CLI remains unchanged.
use crate::{bounded_caller::Config, reference_session::Session};
pub fn call(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    call_for_ploidy(config, 4)
}
pub fn call_for_ploidy(
    config: &Config,
    ploidy: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    let source = match ploidy {
        4 => "gatk-rust-tetraploid-snp-development",
        6 => "gatk-rust-hexaploid-snp-development",
        _ => return Err("development ploidy must be 4 or 6".into()),
    };
    let reference_gt = vec!["0"; ploidy].join("/");
    let mut audit = Session::open(&config.fasta)?;
    let variant = crate::isolated_snp_annotations::polyploid_variant(config, ploidy)?;
    let fields: Vec<_> = variant.trim_end().split('\t').collect();
    if fields.len() != 10 {
        return Err("one variant row required".into());
    }
    let contig = fields[0];
    let pos: usize = fields[1].parse()?;
    let blocks = crate::tetraploid_reference::from_bam_for_ploidy(config, ploidy)?;
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let bases = reference.fetch(0, 1, reference.entries[0].length)?;
    let mut rows = std::collections::BTreeMap::new();
    for line in blocks.lines() {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 6 {
            return Err("block shape".into());
        }
        let start: usize = f[0].parse()?;
        let end: usize = f[1].parse()?;
        if start <= pos && pos <= end {
            return Err("reference block spans event".into());
        }
        rows.insert(start,format!("{contig}\t{start}\t.\t{}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t{reference_gt}:{}:{}:{}:{}\n",bases[start-1] as char,f[2],f[3],f[4],f[5]));
    }
    rows.insert(pos, variant);
    let output = crate::isolated_snp_annotations::serialize(
        config,
        &rows.into_values().collect::<String>(),
        source,
    )?;
    audit.check_unchanged()?;
    Ok(output)
}
