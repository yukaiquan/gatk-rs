//! Bounded developer-only single deletion annotations and gVCF computation.
//! Reuses GATK 4.7.0.0-derived AF and rank-sum kernels (Apache-2.0).
use crate::{
    bounded_annotations, bounded_caller, isolated_snp_annotations::rank_sum, mixed_af,
    nonref_likelihoods,
};
use std::{collections::HashMap, fs::File};
pub fn variant_row(config: &bounded_caller::Config) -> Result<String, Box<dyn std::error::Error>> {
    let (_, sites) = bounded_caller::call_with_allele_evidence(config)?;
    if sites.len() != 1 {
        return Err("one assembled deletion required".into());
    }
    let s = &sites[0];
    if s.reference.len() != 2
        || s.alternate.len() != 1
        || s.reference[0] != s.alternate[0]
        || s.reference[0] == s.reference[1]
    {
        return Err("anchored non-homopolymer one-base deletion required".into());
    }
    let n = nonref_likelihoods::from_biallelic(&s.matrix)?;
    if n.genotype != Some([0, 1]) {
        return Err("diploid heterozygous deletion required".into());
    }
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let bases = reference.fetch(0, 1, reference.entries[0].length)?;
    let anchor = s.position as usize - 1;
    if bases.get(anchor..anchor + 2) != Some(s.reference.as_slice())
        || bases.get(anchor + 2) == Some(&s.reference[1])
    {
        return Err("deletion reference context mismatch/repeat".into());
    }
    let mut bam = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reads = HashMap::new();
    while let Some(r) = bam.next_record()? {
        if reads.len() >= 128
            || r.flags & !16 != 0
            || r.reference != 0
            || r.position < 0
            || r.qualities.len() != r.bases.len()
            || r.qualities.iter().any(|q| !(20..=40).contains(q))
        {
            return Err("bounded unpaired deletion metadata required".into());
        }
        let (mut rp, mut qp, mut gaps) = (r.position as usize, 0usize, 0);
        let mut anchor_offset = None;
        for &(len, op) in &r.cigar {
            let len = len as usize;
            if len == 0 {
                return Err("empty CIGAR operation".into());
            }
            match op {
                0 => {
                    let end = rp.checked_add(len).ok_or("reference overflow")?;
                    let qe = qp.checked_add(len).ok_or("query overflow")?;
                    if bases.get(rp..end).is_none() || r.bases.get(qp..qe) != bases.get(rp..end) {
                        return Err("other mismatch or truncation".into());
                    }
                    if (rp..end).contains(&anchor) {
                        anchor_offset = Some(qp + anchor - rp);
                    }
                    rp = end;
                    qp = qe;
                }
                2 if len == 1 && rp == anchor + 1 && qp > 0 && qp < r.bases.len() => {
                    gaps += 1;
                    rp += 1;
                }
                _ => return Err("only full M or anchored internal 1D supported".into()),
            }
        }
        if qp != r.bases.len() || gaps > 1 || rp <= anchor + 2 {
            return Err("full spanning evidence required".into());
        }
        let offset = anchor_offset.ok_or("anchor not covered")?;
        if reads.insert(r.read_name.clone(), (r, offset)).is_some() {
            return Err("duplicate read identity".into());
        }
    }
    if reads.len() != n.evidence_count || s.read_names.len() != n.evidence_count {
        return Err("all evidence must be locus spanning".into());
    }
    let mut bq = [vec![], vec![]];
    let mut mqv = [vec![], vec![]];
    let mut pos = [vec![], vec![]];
    let mut sb = [0u32; 4];
    let mut mq = 0u64;
    for (i, name) in s.read_names.iter().enumerate() {
        let (r, offset) = reads.get(name).ok_or("missing matrix identity")?;
        let delta = s.matrix[0][i] - s.matrix[1][i];
        let allele = if delta > 0.2 {
            0
        } else if delta < -0.2 {
            1
        } else {
            return Err("uninformative evidence unsupported".into());
        };
        bq[allele].push(u32::from(r.qualities[*offset]));
        mqv[allele].push(u32::from(r.mapping_quality));
        pos[allele].push((*offset).min(r.bases.len() - 1 - offset) as u32);
        sb[2 * allele + usize::from(r.flags & 16 != 0)] += 1;
        mq += u64::from(r.mapping_quality).pow(2);
    }
    let pl = n.pl.map(|p| p as u32);
    // Default AF pseudocounts: reference 10, concrete indel and NON_REF .00125.
    let af = mixed_af::calculate(
        &[mixed_af::Input {
            ploidy: 2,
            pl: Some(&pl),
        }],
        &[10.0, 0.00125, 0.00125],
        None,
    )?;
    let eh = bounded_annotations::excess_het_single(&[pl[0], pl[1], pl[2]])?;
    let ad = n.ad.ok_or("missing AD")?;
    Ok(format!(
        "{}\t{}\t.\t{}\t{},<NON_REF>\t{:.2}\t.\tBaseQRankSum={:.3};DP={};ExcessHet={};MLEAC={},{};MLEAF={},{};MQRankSum={:.3};RAW_MQandDP={},{};ReadPosRankSum={:.3}\tGT:AD:DP:GQ:PL:SB\t0/1:{},{},{}:{}:{}:{}:{},{},{},{}\n",
        bam.references[0].name,
        s.position,
        std::str::from_utf8(&s.reference)?,
        std::str::from_utf8(&s.alternate)?,
        af.qual,
        rank_sum(&bq[1], &bq[0])?,
        n.evidence_count,
        eh,
        af.mle[0],
        af.mle[1],
        bounded_annotations::vcf_double(af.mle[0] as f64 / 2.0)?,
        bounded_annotations::vcf_double(af.mle[1] as f64 / 2.0)?,
        rank_sum(&mqv[1], &mqv[0])?,
        mq,
        n.evidence_count,
        rank_sum(&pos[1], &pos[0])?,
        ad[0],
        ad[1],
        ad[2],
        n.evidence_count,
        n.gq.min(99),
        pl.iter().map(u32::to_string).collect::<Vec<_>>().join(","),
        sb[0],
        sb[1],
        sb[2],
        sb[3]
    ))
}

/// Complete comparison data rows only; publication remains a separate boundary.
pub fn records(config: &bounded_caller::Config) -> Result<String, Box<dyn std::error::Error>> {
    let row = variant_row(config)?;
    let fields: Vec<_> = row.trim_end().split('\t').collect();
    let anchor: usize = fields[1].parse()?;
    let contig = fields[0];
    let interval = config
        .intervals
        .as_ref()
        .ok_or("explicit interval required")?;
    let (name, range) = interval.split_once(':').ok_or("interval")?;
    let (a, z) = range.split_once('-').ok_or("interval")?;
    if name != contig {
        return Err("contig mismatch".into());
    }
    let mut reference = crate::reference::Reference::open(&config.fasta)?;
    let bases = reference.fetch(0, 1, reference.entries[0].length)?;
    let mut bam = crate::bam::Bam::new(File::open(&config.bam)?)?;
    let mut reads = Vec::new();
    while let Some(r) = bam.next_record()? {
        if reads.len() >= 128 || r.position < 0 {
            return Err("read bounds".into());
        }
        let (mut query, mut rb, mut rq) = (0usize, Vec::new(), Vec::new());
        for &(len, op) in &r.cigar {
            let len = len as usize;
            match op {
                0 => {
                    let end = query.checked_add(len).ok_or("query overflow")?;
                    rb.extend_from_slice(r.bases.get(query..end).ok_or("CIGAR bases")?);
                    rq.extend_from_slice(r.qualities.get(query..end).ok_or("CIGAR qualities")?);
                    query = end;
                }
                2 if len == 1 => {
                    rb.push(b'-');
                    rq.push(0);
                }
                _ => return Err("complex CIGAR unsupported".into()),
            }
        }
        if query != r.bases.len() {
            return Err("CIGAR length mismatch".into());
        }
        reads.push(crate::reference_confidence::ReferenceRead {
            start: r.position as usize,
            bases: rb,
            qualities: rq,
        });
    }
    let sites = crate::reference_confidence::deletion_flanking_sites(
        &bases,
        &reads,
        a.parse()?,
        z.parse()?,
        anchor,
    )?;
    let mut rows = std::collections::BTreeMap::new();
    rows.insert(anchor, row.clone());
    for b in crate::reference_confidence::reference_blocks(&sites)? {
        rows.insert(b.start,format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",contig,b.start,bases[b.start-1] as char,b.end,b.dp,b.gq,b.min_dp,b.pl[0],b.pl[1],b.pl[2]));
    }
    Ok(rows.into_values().collect())
}

/// Explicit developer gVCF. Does not change HaplotypeCaller or replay admission.
pub fn call(config: &bounded_caller::Config) -> Result<String, Box<dyn std::error::Error>> {
    use bounded_caller::{Clipping, EvidenceProfile, InactivePolicy, PcrModel, ReadAccess};
    use std::io::Read;
    if config.clipping != Clipping::DisjointIndel
        || config.evidence != EvidenceProfile::QuietInterval
        || config.inactive != InactivePolicy::CoveredReference
        || config.pcr_model != PcrModel::Conservative
        || config.read_access != ReadAccess::Scan
    {
        return Err("deletion requires verified quiet scan profile".into());
    }
    let paths = [
        config.bam.clone(),
        config.fasta.clone(),
        crate::reference::fai_path(&config.fasta),
        crate::reference::dict_path(&config.fasta)?,
    ];
    let snapshot = |path: &std::path::Path| -> Result<Vec<u8>, Box<dyn std::error::Error>> {
        let file = File::open(path)?;
        if !file.metadata()?.is_file() {
            return Err("regular input required".into());
        }
        let mut b = Vec::new();
        file.take((1 << 20) + 1).read_to_end(&mut b)?;
        if b.len() > 1 << 20 {
            return Err("development byte budget".into());
        }
        Ok(b)
    };
    let before = paths
        .iter()
        .map(|p| snapshot(p))
        .collect::<Result<Vec<_>, _>>()?;
    let rows = records(config)?;
    let text = crate::isolated_snp_annotations::serialize(
        config,
        &rows,
        "gatk-rust-single-deletion-development",
    )?;
    for (path, old) in paths.iter().zip(before) {
        if snapshot(path)? != old {
            return Err("source changed during deletion calculation".into());
        }
    }
    Ok(text)
}
