//! Development-only v1 admission by exact independent Caller replay, not brand trust.
//! No signed provenance claim: possession of matching artificial BAM/FASTA is required.
use crate::bounded_caller::{
    Clipping, Config, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess,
};
use std::path::{Path, PathBuf};
pub struct Product {
    pub ploidy: usize,
    pub bam: PathBuf,
    pub gvcf: PathBuf,
}
fn snapshot(path: &Path) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    use std::io::Read;
    let mut bytes = Vec::new();
    std::fs::File::open(path)?
        .take((1 << 20) + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 1 << 20 {
        return Err("replay input byte budget".into());
    }
    Ok(bytes)
}
/// Classification is evidence based, not error fallback. The selected emitter
/// still validates all flags, groups, qualities, geometry, budgets and EOF.
fn exact_reference(config: &Config) -> Result<bool, Box<dyn std::error::Error>> {
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    if reference.entries.len() != 1 || reference.entries[0].length > 2000 {
        return Err("v1 reference bounds".into());
    }
    let bases = reference.fetch(0, 1, reference.entries[0].length)?;
    let mut bam = crate::bam::Bam::new(std::fs::File::open(&config.bam)?)?;
    let mut count = 0;
    let mut exact = true;
    while let Some(r) = bam.next_record()? {
        count += 1;
        if count > 128 {
            return Err("v1 read budget".into());
        }
        let start = usize::try_from(r.position).ok();
        exact &= r.reference == 0
            && matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            && start
                .and_then(|s| s.checked_add(r.bases.len()).and_then(|e| bases.get(s..e)))
                .is_some_and(|b| b == r.bases);
    }
    Ok(count > 0 && exact)
}
/// Versioned artifact with full bounded input digests, verified by exact replay.
/// MD5 is an accidental-change binding, not an authenticated signature.
pub fn produce(config: &Config, ploidy: usize) -> Result<String, Box<dyn std::error::Error>> {
    if config.clipping != Clipping::DisjointIndel
        || config.evidence != EvidenceProfile::QuietInterval
        || config.inactive != InactivePolicy::CoveredReference
        || config.pcr_model != PcrModel::Conservative
        || config.read_access != ReadAccess::Scan
    {
        return Err("v1 requires the verified quiet scan profile".into());
    }
    let reference = snapshot(&config.fasta)?;
    let bam = snapshot(&config.bam)?;
    let interval = config.intervals.as_ref().ok_or("v1 interval required")?;
    if interval
        .bytes()
        .any(|b| b.is_ascii_whitespace() || b == b';')
    {
        return Err("v1 interval encoding".into());
    }
    let text = match ploidy {
        2 if exact_reference(config)? => {
            let (contig, range) = interval.split_once(':').ok_or("interval")?;
            let (start, end) = range.split_once('-').ok_or("interval")?;
            let text = crate::reference_confidence_bam::call_replay_reference(
                &config.bam,
                &config.fasta,
                contig,
                start.parse()?,
                end.parse()?,
            )?;
            let records = text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| format!("{l}\n"))
                .collect::<String>();
            crate::isolated_snp_annotations::serialize(
                config,
                &records,
                "gatk-rust-reference-only-development",
            )?
        }
        2 => crate::isolated_snp_annotations::call(config)?,
        4 | 6 => crate::tetraploid_gvcf::call_for_ploidy(config, ploidy)?,
        _ => return Err("v1 ploidy".into()),
    };
    if reference != snapshot(&config.fasta)? || bam != snapshot(&config.bam)? {
        return Err("v1 source changed".into());
    }
    let first = "##fileformat=VCFv4.2\n";
    let rest = text.strip_prefix(first).ok_or("v1 serialization version")?;
    Ok(format!(
        "{first}##gatkrs_replay_contract=v1;ploidy={ploidy};interval={interval};reference_md5={:x};bam_md5={:x}\n{rest}",
        md5::compute(reference),
        md5::compute(bam)
    ))
}
pub fn merge(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 3 || start == 0 || end < start || end - start >= 4096 {
        return Err("v1 replay window/cohort budget".into());
    }
    let mut session = crate::reference_session::Session::open(reference)?;
    let mut texts = Vec::new();
    let mut sources = Vec::new();
    let mut ploidies = Vec::new();
    for product in products {
        let mut source = match product.ploidy {
            2 => "gatk-rust-isolated-snp-development",
            4 => "gatk-rust-tetraploid-snp-development",
            6 => "gatk-rust-hexaploid-snp-development",
            _ => return Err("v1 ploidy".into()),
        };
        ploidies.push(product.ploidy);
        let input = snapshot(&product.bam)?;
        let text = String::from_utf8(snapshot(&product.gvcf)?)?;
        if !text.starts_with("##fileformat=VCFv4.2\n") {
            return Err("v1 fileformat".into());
        }
        let config = Config {
            fasta: reference.to_owned(),
            bam: product.bam.clone(),
            intervals: Some(format!("{contig}:{start}-{end}")),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Scan,
        };
        let replay = produce(&config, product.ploidy)?;
        if product.ploidy == 2
            && replay
                .lines()
                .any(|l| l == "##source=gatk-rust-reference-only-development")
        {
            source = "gatk-rust-reference-only-development";
        }
        if text != replay
            || input != snapshot(&product.bam)?
            || text.as_bytes() != snapshot(&product.gvcf)?
        {
            return Err("v1 product/replay or input stability mismatch".into());
        }
        texts.push(text);
        sources.push(source);
    }
    ploidies.sort_unstable();
    if ploidies != [2, 4, 6] {
        return Err("v1 requires one sample of each 2/4/6 ploidy".into());
    }
    let result = session.request(|v| {
        let cs = v.contigs();
        let i = cs.iter().position(|(n, _)| *n == contig).ok_or("contig")?;
        let length = cs[i].1;
        let w = v.record_window(contig, start, end)?;
        let bases = v.fetch_acgt_window(i, start, end)?;
        crate::offline_mixed_merge::merge_with_sources(
            &texts,
            &w,
            contig,
            length,
            (start, end),
            &bases,
            &sources,
        )
        .map_err(Into::into)
    })?;
    session.check_unchanged()?;
    Ok(result)
}

/// Separate low-coordinate two-diploid distinct SNP contract; original v1 remains unchanged.
pub fn merge_distinct(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().any(|p| p.ploidy != 2)
        || start == 0
        || end < start
        || end > 2000
    {
        return Err("distinct replay cohort/window budget".into());
    }
    let reference_before = snapshot(reference)?;
    let mut session = crate::reference_session::Session::open(reference)?;
    let mut originals = Vec::new();
    let mut texts = Vec::new();
    for p in products {
        let original = (snapshot(&p.bam)?, snapshot(&p.gvcf)?);
        let config = Config {
            fasta: reference.to_owned(),
            bam: p.bam.clone(),
            intervals: Some(format!("{contig}:{start}-{end}")),
            clipping: Clipping::DisjointIndel,
            evidence: EvidenceProfile::QuietInterval,
            inactive: InactivePolicy::CoveredReference,
            pcr_model: PcrModel::Conservative,
            read_access: ReadAccess::Scan,
        };
        let replay = crate::isolated_snp_annotations::call(&config)?;
        if replay.as_bytes() != original.1 {
            return Err("distinct Caller product/replay mismatch".into());
        }
        texts.push(String::from_utf8(original.1.clone())?);
        originals.push(original);
    }
    let result = session.request(|v| {
        let cs = v.contigs();
        if cs.len() != 1 || cs[0].0 != contig || cs[0].1 > 2000 {
            return Err("distinct reference bounds".into());
        }
        let length = cs[0].1;
        let w = v.record_window(contig, start, end)?;
        let bases = v.fetch_acgt_window(0, start, end)?;
        crate::offline_mixed_merge::merge_distinct_replayed(
            &texts,
            &w,
            contig,
            length,
            (start, end),
            &bases,
        )
        .map_err(Into::into)
    })?;
    session.check_unchanged()?;
    if snapshot(reference)? != reference_before {
        return Err("distinct reference changed".into());
    }
    for (p, old) in products.iter().zip(originals) {
        if old != (snapshot(&p.bam)?, snapshot(&p.gvcf)?) {
            return Err("distinct input changed".into());
        }
    }
    Ok(result)
}

/// Standalone finalization of the persisted, exact-replayed distinct diploid merge.
pub fn genotype_distinct(
    reference: &Path,
    contig: &str,
    start: u64,
    end: u64,
    products: &[Product],
    merged: &Path,
) -> Result<String, Box<dyn std::error::Error>> {
    if products.len() != 2
        || products.iter().any(|p| p.ploidy != 2)
        || start == 0
        || end < start
        || end > 2000
    {
        return Err("distinct replay cohort/window budget".into());
    }
    let original = snapshot(merged)?;
    let text = String::from_utf8(original.clone())?;
    let before = products
        .iter()
        .map(|p| Ok((snapshot(&p.bam)?, snapshot(&p.gvcf)?)))
        .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
    let reference_before = snapshot(reference)?;
    let mut session = crate::reference_session::Session::open(reference)?;
    let expected = merge_distinct(reference, contig, start, end, products)?;
    if text != expected {
        return Err("persisted distinct merge/replay mismatch".into());
    }
    let parsed = session.request(|v| {
        let w = v.record_window(contig, start, end)?;
        crate::combined_block_input::parse_distinct_output(&text, &w, start, end)
            .map_err(Into::into)
    })?;
    let contigs = session.request(|v| {
        Ok(v.contigs()
            .iter()
            .map(|(n, l)| (n.to_string(), *l))
            .collect::<Vec<_>>())
    })?;
    let output = crate::absolute_pair_genotype::render(
        &text,
        &parsed,
        &contigs,
        "gatk-rust-distinct-pair-final-development-v1",
        true,
    )?;
    session.check_unchanged()?;
    if snapshot(reference)? != reference_before || snapshot(merged)? != original {
        return Err("distinct reference/merge changed".into());
    }
    for (p, old) in products.iter().zip(before) {
        if old != (snapshot(&p.bam)?, snapshot(&p.gvcf)?) {
            return Err("distinct receipt changed".into());
        }
    }
    if output.len() > 1 << 20 {
        return Err("distinct output budget".into());
    }
    Ok(output)
}

#[cfg(test)]
mod distinct_tests {
    use super::*;
    #[test]
    fn invalid_distinct_cohort_fails_before_files() {
        let product = |ploidy| Product {
            ploidy,
            bam: "absent.bam".into(),
            gvcf: "absent.g.vcf".into(),
        };
        for (start, end, products) in [
            (0, 10, vec![product(2), product(2)]),
            (1, 2001, vec![product(2), product(2)]),
            (1, 10, vec![product(2), product(6)]),
            (1, 10, vec![product(2)]),
        ] {
            assert_eq!(
                genotype_distinct(
                    Path::new("absent.fa"),
                    "placeholder",
                    start,
                    end,
                    &products,
                    Path::new("absent.g.vcf")
                )
                .unwrap_err()
                .to_string(),
                "distinct replay cohort/window budget"
            );
            assert_eq!(
                merge_distinct(Path::new("absent.fa"), "placeholder", start, end, &products)
                    .unwrap_err()
                    .to_string(),
                "distinct replay cohort/window budget"
            );
        }
    }
}
