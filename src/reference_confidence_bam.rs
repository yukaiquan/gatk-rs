//! Strict full-scan BAM adapter for reference-only confidence. No variant calling.
use crate::{
    bam, reference,
    reference_confidence::{ReferenceRead, reference_blocks, reference_sites},
};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    path::Path,
};
#[derive(Clone, Copy)]
pub enum OutputMode {
    BasePairs,
    Blocks,
}
fn bounded(path: &Path) -> Result<File, Box<dyn std::error::Error>> {
    let f = File::open(path)?;
    let m = f.metadata()?;
    if !m.is_file() || m.len() > 64 * 1024 * 1024 {
        return Err("regular input <=64 MiB required".into());
    }
    Ok(f)
}
fn identifier(s: &str) -> bool {
    !s.is_empty()
        && s != "."
        && s.len() <= 255
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}
/// Compute only; scan and validate every BAM record, including outside the request.
/// No filtering/downsampling: unsupported records and any reference mismatch reject.
/// Blocks admit strand flag 0x10; BasePairs keeps its previous forward-only scope.
pub fn call(
    bam_path: &Path,
    fasta_path: &Path,
    contig: &str,
    start: usize,
    end: usize,
    mode: OutputMode,
) -> Result<String, Box<dyn std::error::Error>> {
    call_profile(
        bam_path,
        fasta_path,
        contig,
        start,
        end,
        mode,
        // BAM SEQ/QUAL already use alignment orientation on either strand.
        // Only block emission is independently validated for reverse reads.
        (false, matches!(mode, OutputMode::Blocks)),
    )
}
/// Narrow Q20..=Q40, MAPQ40..60 reference profile for the separate Rust joint workflow.
/// The original reference-only entry keeps its MAPQ60/BQ20..60 contract.
pub fn call_joint_reference(
    bam_path: &Path,
    fasta_path: &Path,
    contig: &str,
    start: usize,
    end: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    call_profile(
        bam_path,
        fasta_path,
        contig,
        start,
        end,
        OutputMode::Blocks,
        (true, false),
    )
}
/// Replay-only exact-reference profile also accepts reverse-strand single-M
/// records, whose BAM bases already use alignment orientation. No filtering.
pub(crate) fn call_replay_reference(
    bam: &Path,
    fasta: &Path,
    contig: &str,
    start: usize,
    end: usize,
) -> Result<String, Box<dyn std::error::Error>> {
    call_profile(
        bam,
        fasta,
        contig,
        start,
        end,
        OutputMode::Blocks,
        (true, true),
    )
}
fn call_profile(
    bam_path: &Path,
    fasta_path: &Path,
    contig: &str,
    start: usize,
    end: usize,
    mode: OutputMode,
    profile: (bool, bool),
) -> Result<String, Box<dyn std::error::Error>> {
    let (joint, reverse) = profile;
    let mut input = bam::Bam::new(bounded(bam_path)?)?;
    drop(bounded(fasta_path)?);
    let mut reference = reference::Reference::open(fasta_path)?;
    if input.references.len() != 1
        || reference.entries.len() != 1
        || input.references[0].name != contig
        || reference.entries[0].name != contig
        || input.references[0].length as u64 != reference.entries[0].length
        || !identifier(contig)
    {
        return Err("one matching contig required".into());
    }
    let len = reference.entries[0].length as usize;
    if len == 0 || len > 2000 || start == 0 || start > end || end > len {
        return Err("reference/request bounds".into());
    }
    let bases = reference.fetch(0, 1, len as u64)?;
    let mut groups = HashSet::new();
    let mut sample = None;
    for l in input.text.lines().filter(|l| l.starts_with("@RG\t")) {
        let ids: Vec<_> = l
            .split('\t')
            .filter_map(|s| s.strip_prefix("ID:"))
            .collect();
        let sms: Vec<_> = l
            .split('\t')
            .filter_map(|s| s.strip_prefix("SM:"))
            .collect();
        if ids.len() != 1
            || sms.len() != 1
            || !identifier(ids[0])
            || !identifier(sms[0])
            || !groups.insert(ids[0].as_bytes().to_vec())
            || sample.is_some_and(|s| s != sms[0])
        {
            return Err("one sample and unique read groups required".into());
        }
        sample = Some(sms[0]);
    }
    let sample = sample
        .ok_or("sample required even for empty BAM")?
        .to_owned();
    let mut reads = Vec::new();
    let mut names = HashSet::new();
    let mut starts = HashMap::new();
    let mut last = -1;
    while let Some(r) = input.next_record()? {
        if joint && (r.qualities.is_empty() || r.qualities.iter().any(|q| !(20..=40).contains(q))) {
            return Err("joint reference requires BQ20..=BQ40".into());
        }
        if reads.len() >= 200 {
            return Err("record budget 200".into());
        }
        if r.reference != 0
            || r.position < 0
            || r.position < last
            || !reference_flags_supported(r.flags, reverse)
            || if joint {
                !(40..=60).contains(&r.mapping_quality)
            } else {
                r.mapping_quality != 60
            }
            || !r.well_formed(&input.references)
            || !matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || !(30..=512).contains(&r.bases.len())
            || r.has_indel_quality_tags
            || r.read_group.as_ref().is_none_or(|g| !groups.contains(g))
            || !names.insert(r.read_name.clone())
        {
            return Err(if reverse {
                "unsupported record: sorted unique forward/reverse unpaired MAPQ60 single-M declared reads required"
            } else {
                "unsupported record: sorted unique forward unpaired MAPQ60 single-M declared reads required"
            }.into());
        }
        last = r.position;
        let count = starts.entry(r.position).or_insert(0);
        *count += 1;
        if *count > 50 {
            return Err(
                "more than 50 reads at one start requires unimplemented downsampling".into(),
            );
        }
        reads.push(ReferenceRead {
            start: r.position as usize,
            bases: r.bases,
            qualities: r.qualities,
        });
    }
    // Validates complete read sequences, not just bases inside the requested interval.
    let sites = reference_sites(&bases, &reads, start, end)?;
    let blocks = reference_blocks(&sites)?;
    let mut out = format!(
        "##fileformat=VCFv4.2\n##source=gatk-rust-reference-only-development\n##contig=<ID={contig},length={len}>\n##ALT=<ID=NON_REF,Description=\"Any non-reference allele\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum block depth\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n"
    );
    if matches!(mode, OutputMode::Blocks) {
        let mut lower = 0;
        for upper in (1..=60).chain([70, 80, 90, 99, 100]) {
            out += &format!(
                "##GVCFBlock{lower}-{upper}=minGQ={lower}(inclusive),maxGQ={upper}(exclusive)\n"
            );
            lower = upper;
        }
    }
    out += &format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n");
    match mode {
        OutputMode::BasePairs => {
            for s in sites {
                out += &format!(
                    "{contig}\t{}\t.\t{}\t<NON_REF>\t.\t.\t.\tGT:AD:DP:GQ:PL\t0/0:{},0:{}:{}:{},{},{}\n",
                    s.position,
                    bases[s.position - 1] as char,
                    s.dp,
                    s.dp,
                    s.gq.min(99),
                    s.pl[0],
                    s.pl[1],
                    s.pl[2]
                );
            }
        }
        OutputMode::Blocks => {
            for b in blocks {
                out += &format!(
                    "{contig}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:GQ:MIN_DP:PL\t0/0:{}:{}:{}:{},{},{}\n",
                    b.start,
                    bases[b.start - 1] as char,
                    b.end,
                    b.dp,
                    b.gq,
                    b.min_dp,
                    b.pl[0],
                    b.pl[1],
                    b.pl[2]
                );
            }
        }
    }
    Ok(out)
}

// Strand is the only permitted flag difference. Do not discard pairing, duplicate,
// secondary, supplementary, unmapped or QC-failure flags as though they were strand.
fn reference_flags_supported(flags: u16, reverse: bool) -> bool {
    if reverse {
        flags & !16 == 0
    } else {
        flags == 0
    }
}
#[cfg(test)]
mod strand_tests {
    use super::reference_flags_supported;
    #[test]
    fn only_strand_bit_is_optional() {
        for flags in 0..=u16::MAX {
            assert_eq!(
                reference_flags_supported(flags, true),
                flags == 0 || flags == 16
            );
            assert_eq!(reference_flags_supported(flags, false), flags == 0);
        }
    }
}
