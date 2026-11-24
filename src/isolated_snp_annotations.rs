//! Strict isolated heterozygous SNP gVCF development profile.
use crate::{
    allele_frequency::{self, Evidence},
    bounded_annotations,
    bounded_caller::{self, Config},
    nonref_likelihoods,
};
use std::{collections::HashMap, fs::File};
/// Original FIRST_DOMINATES normal approximation, with tie/continuity rules.
/// Exact small-sample permutation branch remains explicitly unsupported.
pub fn rank_sum(alt: &[u32], reference: &[u32]) -> Result<f64, &'static str> {
    if alt.is_empty()
        || reference.is_empty()
        || alt.len().max(reference.len()) < 10
        || alt.len() + reference.len() > 128
    {
        return Err("rank sum requires nonempty groups and at least one group >=10");
    }
    let mut ranks: Vec<_> = alt
        .iter()
        .map(|&x| (x, true))
        .chain(reference.iter().map(|&x| (x, false)))
        .collect();
    ranks.sort_unstable_by_key(|x| x.0);
    let n = ranks.len();
    let mut i = 0;
    let mut sum = 0.0;
    let mut ties = 0.0;
    while i < n {
        let mut j = i + 1;
        while j < n && ranks[j].0 == ranks[i].0 {
            j += 1;
        }
        let count = (j - i) as f64;
        let rank = (i + 1 + j) as f64 / 2.0;
        sum += rank * ranks[i..j].iter().filter(|x| x.1).count() as f64;
        if j - i != n {
            ties += count.powi(3) - count;
        }
        i = j;
    }
    let a = alt.len() as f64;
    let b = reference.len() as f64;
    let u = sum - a * (a + 1.0) / 2.0;
    let sigma = (a * b / 12.0 * ((a + b + 1.0) - ties / ((a + b) * (a + b - 1.0)))).sqrt();
    Ok((u - a * b / 2.0 + if ties == 0.0 { 0.0 } else { 0.5 }) / sigma)
}
/// Returns a candidate variant data row for comparison only. Entire BAM is
/// revalidated against one discovered SNP; no supplied variant coordinates.
pub fn variant_row(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    use bounded_caller::{Clipping, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess};
    if config.pcr_model != PcrModel::Conservative
        || config.evidence != EvidenceProfile::QuietInterval
        || config.read_access != ReadAccess::Scan
        || config.clipping != Clipping::DisjointIndel
        || config.inactive != InactivePolicy::CoveredReference
    {
        return Err("isolated SNP requires the verified quiet-interval scan profile".into());
    }
    let (_ordinary, sites) = bounded_caller::call_with_allele_evidence(config)?;
    if sites.len() != 1 || sites[0].reference.len() != 1 || sites[0].alternate.len() != 1 {
        return Err("one isolated SNP required".into());
    }
    let s = &sites[0];
    let mut input = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let len = reference.entries[0].length;
    let bases = reference.fetch(0, 1, len)?;
    let mut all = HashMap::new();
    let mut starts = HashMap::new();
    while let Some(r) = input.next_record()? {
        if all.len() >= 128
            || r.flags & !16 != 0
            || r.reference != 0
            || r.position < 0
            || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || r.qualities.iter().any(|&q| q != 40)
            || r.position as usize + r.bases.len() > bases.len()
        {
            return Err("single-M unpaired Q40 SNP diagnostic evidence required".into());
        }
        let count = starts.entry(r.position).or_insert(0);
        *count += 1;
        if *count > 50 {
            return Err("downsampling unsupported".into());
        }
        for (i, &b) in r.bases.iter().enumerate() {
            let p = r.position as usize + i;
            if b != bases[p] && !(p + 1 == s.position as usize && b == s.alternate[0]) {
                return Err("other mismatch unsupported".into());
            }
        }
        if all.insert(r.read_name.clone(), r).is_some() {
            return Err("duplicate read name".into());
        }
    }
    let n = nonref_likelihoods::from_biallelic(&s.matrix)?;
    if n.genotype != Some([0, 1]) || n.evidence_count != all.len() {
        return Err("heterozygous site with all reads selected required".into());
    }
    let ad = n.ad.ok_or("missing AD")?;
    let mut sb = [0u32; 4];
    let mut mq = 0u64;
    let mut bqs = [Vec::new(), Vec::new()];
    let mut mqs = [Vec::new(), Vec::new()];
    let mut positions = [Vec::new(), Vec::new()];
    for (i, name) in s.read_names.iter().enumerate() {
        let r = all.get(name).ok_or("read metadata missing")?;
        let offset = s.position as i64 - 1 - i64::from(r.position);
        if offset < 0 || offset as usize >= r.bases.len() {
            return Err("nonspanning evidence unsupported".into());
        }
        let offset = offset as usize;
        mq += u64::from(r.mapping_quality).pow(2);
        let difference = s.matrix[0][i] - s.matrix[1][i];
        let allele = if difference > 0.2 {
            0
        } else if difference < -0.2 {
            1
        } else {
            return Err("uninformative evidence unsupported".into());
        };
        sb[2 * allele + usize::from(r.flags & 16 != 0)] += 1;
        bqs[allele].push(u32::from(r.qualities[offset]));
        mqs[allele].push(u32::from(r.mapping_quality));
        positions[allele].push(offset.min(r.bases.len() - 1 - offset) as u32);
    }
    let p = allele_frequency::calculate_single(&Evidence::Present {
        depth: n.evidence_count as u32,
        pl: n.pl.map(|x| x as u32),
    })?;
    let eh =
        bounded_annotations::excess_het_single(&[n.pl[0] as u32, n.pl[1] as u32, n.pl[2] as u32])?;
    let info = format!(
        "BaseQRankSum={:.3};DP={};ExcessHet={};MLEAC={},{};MLEAF={},{};MQRankSum={:.3};RAW_MQandDP={},{};ReadPosRankSum={:.3}",
        rank_sum(&bqs[1], &bqs[0])?,
        n.evidence_count,
        eh,
        p.mle_snp_count,
        p.mle_nonref_count,
        bounded_annotations::vcf_double(p.mle_snp_count as f64 / 2.0)?,
        bounded_annotations::vcf_double(p.mle_nonref_count as f64 / 2.0)?,
        rank_sum(&mqs[1], &mqs[0])?,
        mq,
        n.evidence_count,
        rank_sum(&positions[1], &positions[0])?
    );
    let contig = &input.references[0].name;
    Ok(format!(
        "{contig}\t{}\t.\t{}\t{},<NON_REF>\t{:.2}\t.\t{info}\tGT:AD:DP:GQ:PL:SB\t0/1:{},{},{}:{}:{}:{}:{},{},{},{}\n",
        s.position,
        s.reference[0] as char,
        s.alternate[0] as char,
        p.qual,
        ad[0],
        ad[1],
        ad[2],
        n.evidence_count,
        n.gq.min(99),
        n.pl.iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        sb[0],
        sb[1],
        sb[2],
        sb[3]
    ))
}

/// Compute complete data rows without publication. Native-merger producer schema
/// admission is a separate boundary.
pub fn diagnostic_records(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    let row = variant_row(config)?;
    let fields: Vec<_> = row.trim_end().split('\t').collect();
    let position: usize = fields[1].parse()?;
    let alt = fields[4].as_bytes()[0];
    let interval = config.intervals.as_ref().ok_or("one explicit interval")?;
    let (_, range) = interval.split_once(':').ok_or("interval")?;
    let (a, z) = range.split_once('-').ok_or("interval")?;
    let start: usize = a.parse()?;
    let end: usize = z.parse()?;
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let len = reference.entries[0].length;
    let bases = reference.fetch(0, 1, len)?;
    let mut input = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reads = Vec::new();
    while let Some(r) = input.next_record()? {
        if reads.len() >= 128 {
            return Err("read budget".into());
        }
        reads.push(crate::reference_confidence::ReferenceRead {
            start: r.position as usize,
            bases: r.bases,
            qualities: r.qualities,
        });
    }
    let sites =
        crate::reference_confidence::snp_flanking_sites(&bases, &reads, start, end, position, alt)?;
    let blocks = crate::reference_confidence::reference_blocks(&sites)?;
    let mut rows = std::collections::BTreeMap::new();
    rows.insert(position, row.clone());
    for b in blocks {
        rows.insert(b.start,format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",fields[0],b.start,bases[b.start-1] as char,b.end,b.dp,b.gq,b.min_dp,b.pl[0],b.pl[1],b.pl[2]));
    }
    Ok(rows.values().cloned().collect())
}

/// Complete development gVCF with truthful Rust provenance, never an upstream
/// HaplotypeCaller provenance claim. Native producer schema admission is separate.
pub fn call(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    let records = diagnostic_records(config)?;
    let bam = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let sample = bam
        .text
        .lines()
        .filter(|l| l.starts_with("@RG\t"))
        .flat_map(|l| l.split('\t'))
        .find_map(|s| s.strip_prefix("SM:"))
        .ok_or("sample required")?;
    let contig = &bam.references[0];
    let mut out = format!(
        "##fileformat=VCFv4.2\n##source=gatk-rust-isolated-snp-development\n##contig=<ID={},length={}>\n##ALT=<ID=NON_REF,Description=\"Any non-reference allele\">\n",
        contig.name, contig.length
    );
    for (id, number, kind, description) in [
        ("END", "1", "Integer", "End position of reference block"),
        (
            "BaseQRankSum",
            "1",
            "Float",
            "ALT versus REF base quality rank sum",
        ),
        ("DP", "1", "Integer", "Read depth"),
        (
            "ExcessHet",
            "1",
            "Float",
            "Phred scaled excess heterozygosity probability",
        ),
        ("MLEAC", "A", "Integer", "Maximum likelihood allele counts"),
        (
            "MLEAF",
            "A",
            "Float",
            "Maximum likelihood allele frequencies",
        ),
        (
            "MQRankSum",
            "1",
            "Float",
            "ALT versus REF mapping quality rank sum",
        ),
        (
            "RAW_MQandDP",
            "2",
            "Integer",
            "Sum of squared mapping qualities and read count",
        ),
        (
            "ReadPosRankSum",
            "1",
            "Float",
            "ALT versus REF read position rank sum",
        ),
    ] {
        out += &format!(
            "##INFO=<ID={id},Number={number},Type={kind},Description=\"{description}\">\n"
        );
    }
    for (id, number, kind, description) in [
        ("GT", "1", "String", "Genotype"),
        ("AD", "R", "Integer", "Allelic depths"),
        ("DP", "1", "Integer", "Read depth"),
        ("GQ", "1", "Integer", "Genotype quality"),
        ("MIN_DP", "1", "Integer", "Minimum block depth"),
        ("PL", "G", "Integer", "Phred scaled genotype likelihoods"),
        (
            "SB",
            "4",
            "Integer",
            "REF forward, REF reverse, ALT forward, ALT reverse counts",
        ),
    ] {
        out += &format!(
            "##FORMAT=<ID={id},Number={number},Type={kind},Description=\"{description}\">\n"
        );
    }
    let mut lower = 0;
    for upper in (1..=60).chain([70, 80, 90, 99, 100]) {
        out += &format!(
            "##GVCFBlock{lower}-{upper}=minGQ={lower}(inclusive),maxGQ={upper}(exclusive)\n"
        );
        lower = upper;
    }
    out += &format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n");
    out += &records;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rank_sum_direction_and_ties() {
        assert_eq!(rank_sum(&[40; 12], &[40; 12]).unwrap(), 0.0);
        let a: Vec<_> = (0..10).collect();
        let b: Vec<_> = (10..20).collect();
        assert!(rank_sum(&a, &b).unwrap() < 0.0);
        assert_eq!(rank_sum(&a, &b).unwrap(), -rank_sum(&b, &a).unwrap());
        assert!(rank_sum(&[0; 9], &[1; 9]).is_err());
        assert!(rank_sum(&[], &[1; 10]).is_err());
        assert!(rank_sum(&[0; 65], &[1; 64]).is_err());
    }
}
