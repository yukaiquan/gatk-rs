//! Exact-reference-only absolute-window producer; no mismatch fallback.
use crate::{
    bam, bam_index,
    bounded_caller::{Config, absolute_window},
    interval,
    reference_confidence::{ReferenceRead, reference_blocks, reference_sites},
};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
};
pub fn call(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    absolute_window::with_window(config, |b, len, a, z| compute(config, b, len, a, z))
}
pub(crate) fn compute(
    config: &Config,
    b: &absolute_window::Bases,
    len: u32,
    a: u32,
    z: u32,
) -> Result<String, Box<dyn std::error::Error>> {
    compute_for_ploidy(config, b, len, a, z, 2)
}
pub fn call_hexaploid(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    absolute_window::with_window(config, |b, len, a, z| {
        compute_for_ploidy(config, b, len, a, z, 6)
    })
}
pub(crate) fn compute_for_ploidy(
    config: &Config,
    b: &absolute_window::Bases,
    len: u32,
    a: u32,
    z: u32,
    ploidy: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    compute_profile(config, b, len, a, z, (ploidy, false))
}
/// Explicit empty-BAM six-ploid development producer; covered-reference defaults stay strict.
pub fn call_empty_hexaploid(config: &Config) -> Result<String, Box<dyn std::error::Error>> {
    absolute_window::with_window(config, |b, len, a, z| {
        compute_profile(config, b, len, a, z, (6, true))
    })
}
pub(crate) fn empty_in_session(
    config: &Config,
    session: &mut crate::reference_session::Session,
) -> Result<String, Box<dyn std::error::Error>> {
    absolute_window::with_session(config, session, |b, n, a, z| {
        compute_profile(config, b, n, a, z, (6, true))
    })
}
fn compute_profile(
    config: &Config,
    b: &absolute_window::Bases,
    len: u32,
    a: u32,
    z: u32,
    profile: (usize, bool),
) -> Result<String, Box<dyn std::error::Error>> {
    let (ploidy, empty) = profile;
    if !matches!(ploidy, 2 | 6) {
        return Err("absolute reference ploidy must be 2 or 6".into());
    }
    let mut input = bam::Bam::new(File::open(&config.bam)?)?;
    let name = config
        .intervals
        .as_deref()
        .and_then(|s| s.split_once(':'))
        .ok_or("interval")?
        .0;
    if input.references.len() != 1
        || input.references[0].name != name
        || input.references[0].length as u32 != len
    {
        return Err("reference/BAM dictionary mismatch".into());
    }
    let mut groups = HashSet::new();
    let mut sample = None;
    for l in input.text.lines().filter(|s| s.starts_with("@RG\t")) {
        let id: Vec<_> = l
            .split('\t')
            .filter_map(|s| s.strip_prefix("ID:"))
            .collect();
        let sm: Vec<_> = l
            .split('\t')
            .filter_map(|s| s.strip_prefix("SM:"))
            .collect();
        if id.len() != 1
            || sm.len() != 1
            || id[0].is_empty()
            || sm[0].is_empty()
            || !groups.insert(id[0].as_bytes().to_vec())
            || sample.is_some_and(|s| s != sm[0])
        {
            return Err("unique read groups/one sample required".into());
        }
        sample = Some(sm[0]);
    }
    let sample = sample.ok_or("sample required")?;
    if sample == "."
        || sample.len() > 255
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err("sample identifier".into());
    }
    let query =
        interval::IntervalSet::new(vec![interval::Interval::parse(&format!("{name}:{a}-{z}"))?]);
    let index = bam_index::BamIndex::adjacent(&config.bam, 1)?;
    let header_end = input.reader.virtual_position();
    let mut indexed = Vec::new();
    index.visit(&mut input, &query, |r| {
        if indexed.len() >= 128 {
            return Err("reference record budget".into());
        }
        indexed.push(r.clone());
        Ok(())
    })?;
    input.reader.seek_virtual(header_end)?;
    let mut records = Vec::new();
    let mut names = HashSet::new();
    let mut starts = HashMap::new();
    let mut last = -1;
    while let Some(r) = input.next_record()? {
        if records.len() >= 128
            || r.reference != 0
            || r.position < last
            || r.position < a as i32 - 1
            || r.alignment_end() > z as i32
            || r.flags & !16 != 0
            || r.mapping_quality != 60
            || !r.well_formed(&input.references)
            || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || !(30..=512).contains(&r.bases.len())
            || r.has_indel_quality_tags
            || r.qualities.iter().any(|q| !(20..=40).contains(q))
            || r.read_group.as_ref().is_none_or(|g| !groups.contains(g))
            || !names.insert(r.read_name.clone())
        {
            return Err("unsupported absolute reference evidence".into());
        }
        last = r.position;
        let n = starts.entry(r.position).or_insert(0);
        *n += 1;
        if *n > 50 {
            return Err("downsampling unsupported".into());
        }
        if b.slice(r.position as usize, r.alignment_end() as usize)? != r.bases {
            return Err("reference-only input has mismatch".into());
        }
        records.push(r);
    }
    if (!empty && records.is_empty()) || (empty && !records.is_empty()) || records != indexed {
        return Err(if empty {
            "empty BAM and CSI agreement required"
        } else {
            "nonempty exact reference CSI agreement required"
        }
        .into());
    }
    let reads: Vec<_> = records
        .into_iter()
        .map(|r| ReferenceRead {
            start: r.position as usize - b.start,
            bases: r.bases,
            qualities: r.qualities,
        })
        .collect();
    let mut rows = String::new();
    if ploidy == 6 {
        let sites = crate::tetraploid_reference::reference_sites_for_ploidy(
            &b.data,
            &reads,
            a as usize - b.start,
            z as usize - b.start,
            ploidy,
        )?;
        for block in crate::tetraploid_reference::blocks(&sites)? {
            let p = block.start.checked_add(b.start).ok_or("POS overflow")?;
            let end = block.end.checked_add(b.start).ok_or("END overflow")?;
            let gt = vec!["0"; ploidy].join("/");
            let pl = block
                .pl
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            rows += &format!(
                "{name}\t{p}\t.\t{}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t{gt}:{}:{}:{}:{pl}\n",
                b.at(p - 1)? as char,
                block.dp,
                block.gq,
                block.min_dp
            );
        }
    } else {
        let sites = reference_sites(&b.data, &reads, a as usize - b.start, z as usize - b.start)?;
        for block in reference_blocks(&sites)? {
            let p = block.start.checked_add(b.start).ok_or("POS overflow")?;
            let end = block.end.checked_add(b.start).ok_or("END overflow")?;
            rows += &format!(
                "{name}\t{p}\t.\t{}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",
                b.at(p - 1)? as char,
                block.dp,
                block.gq,
                block.min_dp,
                block.pl[0],
                block.pl[1],
                block.pl[2]
            );
        }
    }
    crate::isolated_snp_annotations::serialize(
        config,
        &rows,
        if empty {
            "gatk-rust-absolute-empty-six-development-v1"
        } else if ploidy == 6 {
            "gatk-rust-absolute-six-reference-development-v1"
        } else {
            "gatk-rust-absolute-reference-development-v1"
        },
    )
}
