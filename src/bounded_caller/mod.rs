//! Restricted research calling flow. No supported caller CLI is exposed.
//! All inputs are explicit; this module reads no environment variables, invokes
//! no subprocesses, and returns fully computed artifacts without writing outputs.
use crate::{bam, bam_index, interval, reference};
use std::{
    collections::{BTreeMap, HashMap},
    fs::File,
    path::{Path, PathBuf},
};
pub(crate) mod absolute_window;
#[doc(hidden)]
pub mod event_ownership;
#[doc(hidden)]
pub mod event_window;
/// Restricted assembly diagnostic: no gVCF is emitted.
pub use absolute_window::{diagnose, diagnose_single_deletion, diagnose_single_insertion};

/// Only models verified by the bounded complete-call comparisons.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PcrModel {
    None,
    Conservative,
}
impl PcrModel {
    fn name(self) -> &'static str {
        match self {
            Self::None => "NONE",
            Self::Conservative => "CONSERVATIVE",
        }
    }
}
/// Coherent admission profiles, not independent switches that can silently conflict.
/// All profiles retain the same stringent read/quality/assembly/genotype limits.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EvidenceProfile {
    #[default]
    WholeContig,
    QuietInterval,
    QuietPadded,
    Disconnected,
    SharedReference,
    SharedSnp,
    SharedIndel,
}
impl EvidenceProfile {
    fn flags(self) -> (bool, bool, bool, bool, bool, bool) {
        use EvidenceProfile::*;
        (
            self != WholeContig,
            matches!(
                self,
                QuietPadded | Disconnected | SharedReference | SharedSnp | SharedIndel
            ),
            matches!(
                self,
                Disconnected | SharedReference | SharedSnp | SharedIndel
            ),
            matches!(self, SharedReference | SharedSnp | SharedIndel),
            self == SharedSnp,
            self == SharedIndel,
        )
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ReadAccess {
    #[default]
    Scan,
    Indexed,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Clipping {
    #[default]
    InternalIndel,
    DisjointIndel,
}
/// Empty output is opt-in and limited to fully covered reference-only domains.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum InactivePolicy {
    #[default]
    Reject,
    CoveredReference,
}
/// Explicit research API configuration. No candidate positions or oracle inputs.
#[derive(Clone, Debug)]
pub struct Config {
    pub bam: PathBuf,
    pub fasta: PathBuf,
    /// Semicolon-separated requests using the existing interval parser; None is whole contig.
    pub intervals: Option<String>,
    pub pcr_model: PcrModel,
    pub evidence: EvidenceProfile,
    pub read_access: ReadAccess,
    pub clipping: Clipping,
    pub inactive: InactivePolicy,
}
/// Complete in-memory result. Callers choose an independently validated publication policy.
#[derive(Debug, PartialEq, Eq)]
pub struct CallOutput {
    pub vcf: String,
    pub trace: String,
}
fn bounded_file(path: &Path) -> Result<File, Box<dyn std::error::Error>> {
    let f = File::open(path)?;
    let m = f.metadata()?;
    if !m.is_file() || m.len() > 64 * 1024 * 1024 {
        return Err("input must be a regular file <=64 MiB".into());
    }
    Ok(f)
}
use crate::{
    activity::{BandPass, smooth_none_states},
    activity_evidence::ref_vs_any_likelihoods,
    activity_posterior::from_snp_likelihoods,
    activity_regions::{RegionConfig, finalize_profile},
    caller_quality::{CappingPolicy, cap_qualities},
    candidate_events::mixed_haplotype_events,
    candidate_likelihoods::{PreparedRead, assemble_and_score},
    diploid_genotyping::annotate_biallelic,
    likelihood_postprocess::{FixedPostprocess, process_candidates},
    multi_site::genotype_mixed_sites,
    read_clipping::{MappedReadSlice, retained_indel_reference_span},
};
fn hard_clip_aligned_region(
    disjoint: bool,
    read: MappedReadSlice<'_>,
    start: u32,
    end: u32,
) -> Result<crate::read_clipping::ClippedRead, &'static str> {
    if disjoint {
        crate::read_clipping::hard_clip_disjoint_indel_region(read, start, end)
    } else {
        crate::read_clipping::hard_clip_internal_indel_region_preserving_hard_clips(
            read, start, end,
        )
    }
}
// The local-quality tier permits at most one contiguous run of <=5 bases
// below BQ39. Keeping the count and span bounded prevents silently admitting
// long or separated low-quality segments not covered by complete-call evidence.
fn supported_base_qualities(qualities: &[u8], developer: bool) -> bool {
    if !developer {
        return qualities.iter().all(|q| *q == 40);
    }
    if qualities.iter().any(|q| !(30..=41).contains(q)) {
        return false;
    }
    let low: Vec<_> = qualities
        .iter()
        .enumerate()
        .filter(|(_, q)| **q < 39)
        .map(|(i, _)| i)
        .collect();
    low.is_empty() || (low.len() <= 5 && low[low.len() - 1] - low[0] + 1 == low.len())
}

/// Max-marginalized concrete-allele evidence from the validated caller.
#[derive(Debug)]
pub struct AlleleEvidence {
    pub position: u32,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
    pub matrix: [Vec<f64>; 2],
    /// Original record names in exactly the matrix column order.
    pub read_names: Vec<Vec<u8>>,
}
/// Diagnostic evidence from the same validated caller path; does not emit gVCF.
pub fn call_with_allele_evidence(
    config: &Config,
) -> Result<(CallOutput, Vec<AlleleEvidence>), Box<dyn std::error::Error>> {
    let mut evidence = Vec::new();
    let output = call_impl(config, Some(&mut evidence), false, None, None, None)?;
    Ok((output, evidence))
}
/// Single-SNP producer-only admission; outer adapter enforces Q20..=Q40 values.
/// Existing ordinary caller and separated-site diagnostic never select this path.
pub(crate) fn call_with_q20_q40_evidence(
    config: &Config,
) -> Result<(CallOutput, Vec<AlleleEvidence>), Box<dyn std::error::Error>> {
    let mut evidence = Vec::new();
    let output = call_impl(config, Some(&mut evidence), true, None, None, None)?;
    Ok((output, evidence))
}
/// Compute only; errors publish no VCF, trace or temporary output.
/// This research API does not establish general HaplotypeCaller compatibility.
pub fn call(config: &Config) -> Result<CallOutput, Box<dyn std::error::Error>> {
    call_impl(config, None, false, None, None, None)
}
/// Independent single-SNP assembly/matrix diagnostic; never returns a VCF artifact.
pub struct PairedAlleleEvidence {
    pub position: u32,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
    pub matrix: [Vec<f64>; 2],
    pub identities: Vec<crate::paired_evidence::Identity>,
    pub covers_site: Vec<bool>,
}
pub struct PairedAssemblyDiagnostic {
    pub trace: String,
    pub sites: Vec<PairedAlleleEvidence>,
}
pub fn diagnose_paired_assembly(
    config: &Config,
) -> Result<PairedAssemblyDiagnostic, Box<dyn std::error::Error>> {
    diagnose_paired_profile(config, false)
}
pub fn diagnose_overlap_assembly(
    config: &Config,
) -> Result<PairedAssemblyDiagnostic, Box<dyn std::error::Error>> {
    diagnose_paired_profile(config, true)
}
fn diagnose_paired_profile(
    config: &Config,
    overlap: bool,
) -> Result<PairedAssemblyDiagnostic, Box<dyn std::error::Error>> {
    if config.evidence != EvidenceProfile::QuietInterval
        || config.read_access != ReadAccess::Scan
        || config.pcr_model != PcrModel::Conservative
        || config.clipping != Clipping::DisjointIndel
        || config.inactive != InactivePolicy::CoveredReference
    {
        return Err("paired diagnostic requires fixed quiet scan profile".into());
    }
    let (contig, range) = config
        .intervals
        .as_deref()
        .and_then(|s| s.split_once(':'))
        .ok_or("one paired diagnostic interval required")?;
    let (start, end) = range.split_once('-').ok_or("paired start-end required")?;
    let pairs = if overlap {
        crate::paired_evidence::PairedEvidence::load_overlap_diagnostic(
            &config.bam,
            start.parse()?,
            end.parse()?,
        )?
    } else {
        crate::paired_evidence::PairedEvidence::load(&config.bam, start.parse()?, end.parse()?)?
    };
    if contig != pairs.contig() {
        return Err("paired contig mismatch".into());
    }
    let mut sites = Vec::new();
    let output = call_impl(config, None, true, Some(&pairs), Some(&mut sites), None)?;
    if sites.len() != 1 || sites[0].reference.len() != 1 || sites[0].alternate.len() != 1 {
        return Err("paired diagnostic requires one independently assembled SNP".into());
    }
    Ok(PairedAssemblyDiagnostic {
        trace: output.trace,
        sites,
    })
}
fn trace_read_name(
    r: &bam::Record,
    paired: Option<&crate::paired_evidence::PairedEvidence>,
) -> String {
    if let Some(p) = paired {
        let id = p
            .identity_for(r)
            .expect("validated unchanged paired record");
        let hex = |s: &[u8]| s.iter().map(|b| format!("{b:02x}")).collect::<String>();
        format!(
            "{}/{}/{}",
            hex(&id.read_group),
            hex(&id.qname),
            if id.end == crate::paired_evidence::End::First {
                1
            } else {
                2
            }
        )
    } else {
        String::from_utf8_lossy(&r.read_name).into_owned()
    }
}
fn call_impl(
    config: &Config,
    mut evidence: Option<&mut Vec<AlleleEvidence>>,
    isolated_q20_q40: bool,
    paired: Option<&crate::paired_evidence::PairedEvidence>,
    mut paired_sink: Option<&mut Vec<PairedAlleleEvidence>>,
    window: Option<absolute_window::AuditedWindow<'_>>,
) -> Result<CallOutput, Box<dyn std::error::Error>> {
    let allow_covered_reference = config.inactive == InactivePolicy::CoveredReference
        && matches!(
            config.evidence,
            EvidenceProfile::WholeContig | EvidenceProfile::QuietInterval
        );
    let args = [&config.bam, &config.fasta];
    let pcr = crate::pcr_error::Model::parse(config.pcr_model.name())?;
    let (quiet_interval, padded_reads, disconnected, shared_domains, shared_snp, shared_indel) =
        config.evidence.flags();
    let disjoint_clip = config.clipping == Clipping::DisjointIndel;
    if shared_indel && !disjoint_clip {
        return Err("shared indel audit requires shared domains, disjoint clipping and no shared SNP option".into());
    }
    let k = 15;
    let mut bam = bam::Bam::new(bounded_file(Path::new(&args[0]))?)?;
    let (name, len, bases) = if let Some(absolute_window::AuditedWindow {
        name,
        len,
        start,
        data,
        ..
    }) = window
    {
        if bam.references.len() != 1
            || bam.references[0].name != name
            || u32::try_from(bam.references[0].length)? != len
        {
            return Err("one matching audited window contig required".into());
        }
        (
            name.to_owned(),
            len,
            absolute_window::Bases::new(start, data.to_vec())?,
        )
    } else {
        drop(bounded_file(Path::new(&args[1]))?);
        let mut fasta = reference::Reference::open(Path::new(&args[1]))?;
        if bam.references.len() != 1
            || fasta.entries.len() != 1
            || bam.references[0].name != fasta.entries[0].name
            || bam.references[0].length as u64 != fasta.entries[0].length
        {
            return Err("one matching contig required".into());
        }
        let len = bam.references[0].length as u32;
        if len == 0 || len > 2000 {
            return Err("whole contig length 1..2000 required".into());
        }
        (
            bam.references[0].name.clone(),
            len,
            absolute_window::Bases::new(1, fasta.fetch(0, 1, len as u64)?)?,
        )
    };
    let mut groups = HashMap::new();
    let mut sample = None;
    for line in bam.text.lines().filter(|l| l.starts_with("@RG\t")) {
        let ids: Vec<_> = line
            .split('\t')
            .filter_map(|s| s.strip_prefix("ID:"))
            .collect();
        let sms: Vec<_> = line
            .split('\t')
            .filter_map(|s| s.strip_prefix("SM:"))
            .collect();
        if ids.len() != 1
            || sms.len() != 1
            || ids[0].is_empty()
            || sms[0].is_empty()
            || groups.insert(ids[0].as_bytes().to_vec(), ()).is_some()
            || sample.as_ref().is_some_and(|s| s != sms[0])
        {
            return Err("unique declared groups and one sample required".into());
        }
        sample = Some(sms[0].to_owned());
    }
    let sample = sample.ok_or("sample required")?;
    if sample.is_empty()
        || sample == "."
        || sample.len() > 255
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
        || name.is_empty()
        || !name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err("invalid sample/contig identifier".into());
    }
    // Default test contract requires the whole contig. The explicit quiet-domain
    // audit additionally admits one contiguous union with complete evidence and
    // inactive smoothing guards. A separate opt-in admits two independently
    // finalized domains with disjoint evidence; neither is general interval calling.
    let interval_text = &config.intervals;
    let regions_query = interval::IntervalSet::new(
        interval_text
            .as_deref()
            .unwrap_or(&name)
            .split(';')
            .map(interval::Interval::parse)
            .collect::<Result<Vec<_>, _>>()?,
    )
    .resolve(
        &bam.references
            .iter()
            .map(|r| (r.name.clone(), r.length))
            .collect(),
    )?;
    let ranges: Vec<_> = regions_query
        .ranges(&name)
        .map(|(a, z)| (a, z.min(len as i32)))
        .collect();
    if !quiet_interval && ranges != vec![(1, len as i32)] {
        return Err(
            "partial caller intervals require separate activity/evidence semantics; unsupported"
                .into(),
        );
    }
    if ranges.len() != 1 && !disconnected {
        return Err(
            "quiet interval requires one contiguous union; disjoint domains unsupported".into(),
        );
    }
    if ranges.is_empty() || ranges.len() > 2 {
        return Err("disconnected audit supports one or two requested domains".into());
    }
    let domains: Vec<_> = ranges.iter().map(|&(a, z)| (a as u32, z as u32)).collect();
    let domain_start = domains[0].0;
    let domain_end = domains[domains.len() - 1].1;
    let domain_len: usize = domains.iter().map(|(a, z)| (z - a + 1) as usize).sum();
    let partial_domain = domains != vec![(1, len)];
    // Gaps have no activity storage slots; this is not whole-contig evaluation.
    let locus_index = |coordinate: usize| {
        let mut offset = 0;
        for &(a, z) in &domains {
            if coordinate >= a as usize - 1 && coordinate < z as usize {
                return Some(offset + coordinate - (a as usize - 1));
            }
            offset += (z - a + 1) as usize;
        }
        None
    };
    if disconnected && !padded_reads {
        return Err("disconnected audit requires padded-read option".into());
    }
    let mut shared_indel_events = Vec::new();
    let mut shared_snp_events = Vec::new();
    let evidence_domains: Vec<_> = domains
        .iter()
        .map(|&(a, z)| {
            if padded_reads {
                (a.saturating_sub(100).max(1), z.saturating_add(100).min(len))
            } else {
                (a, z)
            }
        })
        .collect();
    if !shared_domains && evidence_domains.windows(2).any(|w| w[0].1 >= w[1].0) {
        return Err("overlapping disconnected evidence padding unsupported".into());
    }
    let evidence_query = interval::IntervalSet::new(
        evidence_domains
            .iter()
            .map(|(a, z)| interval::Interval::parse(&format!("{name}:{a}-{z}")))
            .collect::<Result<Vec<_>, _>>()?,
    );
    let mut selections = Vec::new();
    let indexed = config.read_access == ReadAccess::Indexed;
    let mut queried = Vec::new();
    if indexed {
        let index = bam_index::BamIndex::adjacent(Path::new(&args[0]), bam.references.len())?;
        let header_end = bam.reader.virtual_position();
        let mut bytes = 0usize;
        index.visit(&mut bam, &evidence_query, |r| {
            bytes = bytes.saturating_add(r.bases.len() + r.qualities.len() + r.cigar.len() * 8);
            if queried.len() >= 1024 || bytes > 8 * 1024 * 1024 {
                return Err("indexed caller record budget".into());
            }
            queried.push(r.clone());
            Ok(())
        })?;
        bam.reader.seek_virtual(header_end)?;
    }
    let mut query_position = 0;
    let mut records = Vec::new();
    let mut normalized_gaps = Vec::new();
    let mut names = std::collections::HashSet::new();
    let mut last_position = -1;
    let mut pile = vec![Vec::new(); domain_len];

    let mut observed = BTreeMap::new();
    let mut scanned = 0;
    let mut paired_records = paired.map(|p| p.source_records().into_iter());
    let mut paired_names = std::collections::HashSet::new();
    while let Some(mut r) = if let Some(iter) = &mut paired_records {
        iter.next()
    } else {
        bam.next_record()?
    } {
        if indexed
            && r.reference == 0
            && r.position >= 0
            && evidence_query.overlaps(&name, r.position.saturating_add(1), r.alignment_end())
        {
            if queried.get(query_position) != Some(&r) {
                return Err("caller BAI/CSI query disagrees with full scan; rebuild index".into());
            }
            // Downstream activity, assembly and genotype evidence uses the
            // actual indexed record after independent complete-record validation.
            r = queried[query_position].clone();
            query_position += 1;
        }
        scanned += 1;
        if scanned > 100000 {
            return Err("scan budget".into());
        }
        if r.flags & (4 | 256 | 512 | 1024 | 2048) != 0 {
            continue;
        }
        if (paired.is_none() && r.flags & !16 != 0)
            || r.reference != 0
            || r.position < 0
            || r.alignment_end() > len as i32
            || !r.well_formed(&bam.references)
            || !(matches!(r.cigar.as_slice(), [(_, 0)])
                || matches!(r.cigar.as_slice(),[(a,0),(g,1|2),(b,0)] if *a>0 && *b>0 && (1..=32).contains(g)))
            || r.has_indel_quality_tags
            // Quality admission expands only for the validated developer configuration.
            || (r.mapping_quality != 60
                && (config.evidence != EvidenceProfile::QuietInterval
                    || config.pcr_model != PcrModel::Conservative
                    || config.clipping != Clipping::DisjointIndel
                    || !(40..=60).contains(&r.mapping_quality)))
            || r.bases.len() > 512
            || r.bases.len() <= k
            || r.bases.iter().any(|b| !b"ACGT".contains(b))
            || !(paired.is_some_and(|p| p.overlap_diagnostic()) && r.qualities.iter().all(|q| *q<=40))
                && !(isolated_q20_q40 && r.qualities.iter().all(|q| (20..=40).contains(q))) && !supported_base_qualities(&r.qualities,
                config.evidence == EvidenceProfile::QuietInterval
                    && config.pcr_model == PcrModel::Conservative
                    && config.clipping == Clipping::DisjointIndel)
            || r.read_group
                .as_ref()
                .is_none_or(|g| !groups.contains_key(g))
        {
            return Err("unsupported primary evidence: require unpaired high-quality declared single-M or one internal short-gap reads".into());
        }
        if !padded_reads
            && (r.position < domain_start as i32 - 1 || r.alignment_end() > domain_end as i32)
        {
            return Err("quiet interval must contain every retained read completely".into());
        }
        let duplicate = if let Some(p) = paired {
            !paired_names.insert(
                p.identity_for(&r)
                    .ok_or("paired record identity lost")?
                    .clone(),
            )
        } else {
            !names.insert(r.read_name.clone())
        };
        if duplicate || r.position < last_position {
            return Err("duplicate read name or unsorted input".into());
        }
        last_position = r.position;
        if padded_reads
            && !evidence_query.overlaps(&name, r.position.saturating_add(1), r.alignment_end())
        {
            selections.push(format!(
                "EXCLUDE\t{}\toutside_padded_shard\n",
                trace_read_name(&r, paired)
            ));
            continue;
        }

        let shared_evidence = disconnected
            && evidence_domains
                .iter()
                .filter(|&&(a, z)| r.position < z as i32 && r.alignment_end() >= a as i32)
                .count()
                > 1;
        if shared_evidence && !shared_domains {
            return Err("read crosses disconnected evidence domains".into());
        }
        if records.len() >= 256 {
            return Err("retained read budget 256".into());
        }
        // Derive actual pre-assembly pileup flags from CIGAR; inserted bases consume no reference.
        let (mut rp, mut qp) = (r.position as usize, 0usize);
        for (index, &(n, op)) in r.cigar.iter().enumerate() {
            match op {
                0 => {
                    for j in 0..n as usize {
                        let Some(locus) = locus_index(rp + j) else {
                            continue;
                        };
                        let adjacent = (j == 0 && index > 0)
                            || (j + 1 == n as usize && index + 1 < r.cigar.len());
                        pile[locus].push((
                            adjacent || r.bases[qp + j] != bases.at(rp + j)?,
                            r.qualities[qp + j],
                            false,
                        ));
                    }
                    rp += n as usize;
                    qp += n as usize;
                }
                1 => qp += n as usize,
                2 => {
                    for coordinate in rp..rp + n as usize {
                        if let Some(locus) = locus_index(coordinate) {
                            pile[locus].push((true, 30, true));
                        }
                    }
                    rp += n as usize;
                }
                _ => return Err("unsupported CIGAR".into()),
            }
        }
        // This manifest checks completeness only; it never seeds candidate assembly.
        let read_events = mixed_haplotype_events(
            &name,
            r.position as u32 + 1,
            bases.slice(r.position as usize, r.alignment_end() as usize)?,
            &r.bases,
        )?;
        let external = read_events
            .iter()
            .any(|e| !domains.iter().any(|&(a, z)| e.start >= a && e.end <= z));
        let eligible_shared_snp = shared_snp && (shared_evidence || external);
        let eligible_shared_indel = shared_indel && (shared_evidence || external);
        if eligible_shared_indel && !read_events.is_empty() {
            if read_events.len() != 1
                || r.cigar.len() != 3
                || r.cigar[1].0 != 1
                || read_events[0].reference.len() == read_events[0].alternate.len()
                || (read_events[0].reference.len() != 1 && read_events[0].alternate.len() != 1)
            {
                return Err(
                    "shared indel audit requires exactly one one-base internal indel".into(),
                );
            }
            let e = &read_events[0];
            let raw = r.position as u32 + r.cigar[0].0;
            let raw_end = raw + if r.cigar[1].1 == 2 { r.cigar[1].0 } else { 0 };
            if raw != e.start || raw_end != e.end {
                return Err("shared indel normalization changes event coordinates".into());
            }
            shared_indel_events.push((e.start, e.end, external));
        }
        if eligible_shared_snp && !read_events.is_empty() {
            if read_events.len() != 1
                || read_events[0].reference.len() != 1
                || read_events[0].alternate.len() != 1
            {
                return Err(
                    "shared SNP audit requires exactly one SNP per shared or external read".into(),
                );
            }
            shared_snp_events.push((read_events[0].start, read_events[0].end, external));
        }
        for e in read_events {
            if (eligible_shared_snp || eligible_shared_indel) && external {
                // Defer admission until activity is known. This event must be outside
                // every active padded region, so clipping removes it before assembly.
                continue;
            }
            if padded_reads && !domains.iter().any(|&(a, z)| e.start >= a && e.end <= z) {
                return Err("out-of-domain event in padded evidence remains unsupported".into());
            }
            if shared_domains && shared_evidence && !eligible_shared_snp && !eligible_shared_indel {
                return Err("nonreference shared evidence remains unsupported".into());
            }
            if e.reference.len() != e.alternate.len()
                && r.cigar.len() == 3
                && !eligible_shared_indel
            {
                normalized_gaps.push((r.position as u32 + r.cigar[0].0, e.start, e.end));
            }
            let value = (e.reference, e.alternate);
            if observed
                .insert(e.start, value.clone())
                .is_some_and(|old| old != value)
            {
                return Err("ambiguous observed allele mapping".into());
            }
        }
        records.push(r);
    }
    if indexed && query_position != queried.len() {
        return Err("caller BAI/CSI query contains extra records".into());
    }
    let probs: Vec<_> = (0..domain_len)
        .map(|i| {
            ref_vs_any_likelihoods(&pile[i], 2, 18)
                .and_then(|e| from_snp_likelihoods(&e.log10_likelihoods))
                .map(|p| p.probability)
        })
        .collect::<Result<_, _>>()?;
    let config = BandPass::default();
    // A discontinuity finalizes the preceding profile; never smooth across a gap.
    let mut regions = Vec::new();
    let mut offset = 0;
    for &(a, z) in &domains {
        let count = (z - a + 1) as usize;
        let domain_probs = &probs[offset..offset + count];
        if partial_domain {
            let guard = config.max_radius + 1;
            if count < 2 * guard
                || domain_probs[..guard]
                    .iter()
                    .chain(domain_probs[count - guard..].iter())
                    .any(|p| *p != 0.0)
            {
                return Err(
                    "quiet interval endpoints require a zero-evidence smoothing guard".into(),
                );
            }
        }
        let profile = smooth_none_states(a, len, domain_probs, config)?;
        if partial_domain
            && (profile.probabilities[0] != 0.0 || profile.probabilities[count - 1] != 0.0)
        {
            return Err("quiet interval endpoint is not inactive".into());
        }
        regions.extend(finalize_profile(
            &profile,
            len,
            RegionConfig {
                active_threshold: config.active_threshold,
                min_size: 50,
                max_size: 300,
                padding: 100,
            },
        )?);
        offset += count;
    }
    let active: Vec<_> = regions.iter().filter(|r| r.active).collect();
    // Never turn absence of activity alone into evidence for a reference result.
    // The full input/index validation above completes before this admission check.
    let covered_reference = allow_covered_reference
        && domains.len() == 1
        && observed.is_empty()
        && probs.iter().all(|p| *p == 0.0)
        && pile.iter().all(|locus| (4..=128).contains(&locus.len()))
        && records.iter().all(|r| {
            matches!(r.cigar.as_slice(), [(_, 0)])
                && bases
                    .slice(r.position as usize, r.alignment_end() as usize)
                    .is_ok_and(|b| r.bases == b)
        });
    if (active.is_empty() && !covered_reference) || active.len() > 2 {
        return Err("require one or two active regions".into());
    }
    if shared_snp_events
        .iter()
        .map(|&(start, end, _)| (start, end))
        .collect::<std::collections::BTreeSet<_>>()
        .len()
        > 1
    {
        return Err("shared SNP audit supports one shared event locus".into());
    }
    for &(start, end, external) in &shared_snp_events {
        let owner = if external {
            None
        } else {
            Some(event_ownership::owner(start, end, &regions)?)
        };
        for (id, region) in regions.iter().enumerate().filter(|(_, r)| r.active) {
            if Some(id) != owner && start <= region.padded_end && end >= region.padded_start {
                return Err("shared SNP intersects foreign active padding".into());
            }
        }
    }
    if shared_indel_events
        .iter()
        .map(|&(start, end, _)| (start, end))
        .collect::<std::collections::BTreeSet<_>>()
        .len()
        > 1
    {
        return Err("shared indel audit supports one shared event locus".into());
    }
    for &(start, end, external) in &shared_indel_events {
        let owner = if external {
            None
        } else {
            Some(event_ownership::owner(start, end, &regions)?)
        };
        for (id, region) in regions.iter().enumerate().filter(|(_, r)| r.active) {
            if Some(id) != owner && start <= region.padded_end && end >= region.padded_start {
                return Err("shared indel intersects foreign active padding".into());
            }
        }
    }
    for &(raw, normalized, end) in &normalized_gaps {
        let a = event_ownership::owner(raw, raw, &regions);
        let b = event_ownership::owner(normalized, end, &regions);
        if a.is_err() || b.is_err() || a != b {
            return Err("normalization changes or obscures active-core ownership".into());
        }
    }
    let mut trace = String::new();
    if padded_reads {
        for &(a, z) in &evidence_domains {
            trace.push_str(&format!("EVIDENCE_DOMAIN\t{a}\t{z}\n"));
        }
        for selection in selections {
            trace.push_str(&selection);
        }
        for r in &records {
            let ids: Vec<_> = regions
                .iter()
                .enumerate()
                .filter(|(_, region)| {
                    region.active
                        && r.position < region.padded_end as i32
                        && r.alignment_end() >= region.padded_start as i32
                })
                .map(|(id, _)| id.to_string())
                .collect();
            trace.push_str(&format!(
                "SELECT\t{}\t{}\n",
                trace_read_name(r, paired),
                if ids.is_empty() {
                    "no_active_padding".to_owned()
                } else {
                    ids.join(",")
                }
            ));
        }
    }

    if partial_domain {
        for &(a, z) in &domains {
            trace.push_str(&format!("DOMAIN\t{a}\t{z}\tquiet_guard_51\n"));
        }
    }
    if indexed {
        trace.push_str(&format!(
            "INDEX_AUDIT\t{}\tfull_scan_equal\n",
            query_position
        ));
    }
    let mut offset = 0;
    for &(a, z) in &domains {
        for coordinate in a..=z {
            let p = probs[offset];
            trace.push_str(&format!("ACTIVITY\t{coordinate}\t{p:.17e}\n"));
            offset += 1;
        }
    }
    for r in &regions {
        trace.push_str(&format!(
            "REGION\t{}\t{}\t{}\t{}\t{}\n",
            r.start,
            r.end,
            r.padded_start,
            r.padded_end,
            u8::from(r.active)
        ));
    }
    let mut body = BTreeMap::new();
    for (region_id, region) in regions.iter().enumerate().filter(|(_, r)| r.active) {
        if region.padded_end - region.padded_start + 1 > 512 {
            return Err("assembly window budget".into());
        }
        let reference =
            bases.slice(region.padded_start as usize - 1, region.padded_end as usize)?;
        let mut attached = Vec::new();
        for r in records.iter().filter(|r| {
            r.position < region.padded_end as i32 && r.alignment_end() >= region.padded_start as i32
        }) {
            let gap = vec![45; r.bases.len()];
            let c = hard_clip_aligned_region(
                disjoint_clip,
                MappedReadSlice {
                    start: r.position as u32 + 1,
                    cigar: &r
                        .cigar
                        .iter()
                        .map(|(n, o)| {
                            format!(
                                "{n}{}",
                                match o {
                                    0 => 'M',
                                    1 => 'I',
                                    2 => 'D',
                                    _ => '?',
                                }
                            )
                        })
                        .collect::<String>(),
                    bases: &r.bases,
                    base_qualities: &r.qualities,
                    insertion_qualities: &gap,
                    deletion_qualities: &gap,
                },
                region.padded_start,
                region.padded_end,
            )?;
            if c.bases.len() <= k {
                return Err("short assembly-attached read unsupported".into());
            }
            trace.push_str(&format!(
                "ATTACH\t{}\t{}\t{}\t{}\t{}\n",
                region_id,
                trace_read_name(r, paired),
                c.start,
                c.cigar,
                String::from_utf8_lossy(&c.bases)
            ));
            attached.push((r, c));
        }
        if attached.len() < 4 || attached.len() > 128 {
            return Err("regional depth outside 4..128".into());
        }
        let segments: Vec<_> = attached.iter().map(|(_, c)| c.bases.clone()).collect();
        // Assemble on the full active region first; never supply observed events as candidate hints.
        let assembly = if paired.is_some() {
            crate::assembly_paths::prune_recover_tails_and_extract(k, reference, &segments, 0)?
        } else {
            crate::assembly_paths::prune_and_extract(k, reference, &segments, 0).map_err(|error| {
                if window.is_some() && error == "repeated kmer within a sequence unsupported"
                    && let Some((sequence, first, second)) = crate::assembly_paths::repeated_kmer_location(k, reference, &segments) {
                        let source = if sequence == 0 { "reference".to_owned() } else { format!("attached-read[{}]", sequence - 1) };
                        return format!("{error}: core={}-{} padded={}-{} source={source} k={k} zero-based-offsets={first},{second}", region.start, region.end, region.padded_start, region.padded_end);
                }
                error.to_owned()
            })?
        };
        let mut events = Vec::new();
        for h in &assembly.candidates {
            events.extend(mixed_haplotype_events(
                &name,
                region.padded_start,
                reference,
                &h.bases,
            )?);
        }
        for e in &events {
            let owner = event_ownership::owner(e.start, e.end, &regions)?;
            trace.push_str(&format!(
                "OWN\t{}\t{}\t{}\t{}\t{}\n",
                region_id,
                owner,
                e.start,
                String::from_utf8_lossy(&e.reference),
                String::from_utf8_lossy(&e.alternate)
            ));
        }
        let all_events = events;
        if paired.is_some() && all_events.is_empty() {
            return Err(format!("paired assembly lost owned event: core={}-{} attached={} candidates={} raw_events={}",region.start,region.end,attached.len(),assembly.candidates.len(),all_events.len()).into());
        }
        let events = event_ownership::select(&all_events, region_id, &regions)?;

        if all_events
            .iter()
            .any(|e| event_ownership::owner(e.start, e.end, &regions).is_ok_and(|i| i != region_id))
            && all_events
                .iter()
                .any(|e| e.reference.len() != 1 || e.alternate.len() != 1)
        {
            return Err("overlapping mixed/indel event ownership remains unsupported".into());
        }
        let indels: std::collections::BTreeSet<_> = events
            .iter()
            .filter(|e| e.reference.len() != e.alternate.len())
            .map(|e| (e.start, e.reference.clone(), e.alternate.clone()))
            .collect();
        if indels.len() > 1 {
            return Err("at most one short indel per active core".into());
        }
        let core = (region.start, region.end);
        let padded = (region.padded_start, region.padded_end);
        let (left, right) = if window.is_some_and(|w| w.single_deletion) {
            bases.single_deletion_window(&events, core, padded)?
        } else if window.is_some_and(|w| w.single_insertion) {
            bases.single_insertion_window(&events, core, padded)?
        } else {
            bases.event_window(&events, core, padded)?
        };
        let first = events.iter().map(|e| e.start).min().ok_or("no events")?;
        let last = events.iter().map(|e| e.end).max().ok_or("no events")?;
        let trimmed_ref = bases.slice(left as usize - 1, right as usize)?;
        let prefix = (left - region.padded_start) as usize;
        let suffix = (region.padded_end - right) as usize;
        // Foreign SNPs may be discarded only outside the final scoring window;
        // any crossing event or foreign indel remains unsupported.
        for e in &all_events {
            let owned = event_ownership::owner(e.start, e.end, &regions)? == region_id;
            if !owned && e.start <= right && e.end >= left {
                return Err("foreign event remains in genotyping window".into());
            }
            if owned && (e.start < left || e.end > right) {
                return Err("owned event lost to trimming".into());
            }
        }
        let mut expected = Vec::new();
        for h in &assembly.candidates {
            if h.bases.len() <= prefix + suffix {
                return Err("nonreference trim flank".into());
            }
            let projected = h.bases[prefix..h.bases.len() - suffix].to_vec();
            let before = mixed_haplotype_events(&name, region.padded_start, reference, &h.bases)?;
            let after = mixed_haplotype_events(&name, left, trimmed_ref, &projected)?;
            event_ownership::verify_projection(&before, &after, left, right)?;
            expected.push(projected);
        }
        expected.sort();
        let before = expected.len();
        expected.dedup();
        if expected.len() != before
            && !all_events.iter().any(|e| {
                event_ownership::owner(e.start, e.end, &regions).is_ok_and(|i| i != region_id)
            })
        {
            return Err("unexplained candidate merge unsupported".into());
        }
        trace.push_str(&format!(
            "MERGE\t{}\t{}\t{}\n",
            region_id,
            before,
            expected.len()
        ));
        let mut reads = Vec::new();
        let mut scoring_segments = Vec::new();
        let mut prepared = Vec::new();
        for (r, c) in &attached {
            let end = c.start + retained_indel_reference_span(&c.cigar)? - 1;
            if end < left || c.start > right {
                trace.push_str(&format!(
                    "OUTSIDE\t{}\t{}\n",
                    region_id,
                    trace_read_name(r, paired)
                ));
                continue;
            }
            // Apply the second clipping to already attached reads, preserving hard-clip CIGAR.
            let d = hard_clip_aligned_region(
                disjoint_clip,
                MappedReadSlice {
                    start: c.start,
                    cigar: &c.cigar,
                    bases: &c.bases,
                    base_qualities: &c.base_qualities,
                    insertion_qualities: &c.insertion_qualities,
                    deletion_qualities: &c.deletion_qualities,
                },
                left,
                right,
            )?;
            if d.bases.len() <= k
                || (paired.is_none()
                    && (d.start > first
                        || d.start + retained_indel_reference_span(&d.cigar)? - 1 < last))
            {
                return Err("short or partial-site evidence unsupported".into());
            }
            prepared.push((r, d));
        }
        prepared.sort_by(|(a, x), (b, y)| {
            (x.start, a.flags & 16, &a.read_name).cmp(&(y.start, b.flags & 16, &b.read_name))
        });
        trace.push_str(&format!(
            "WINDOW\t{}\t{}\t{}\t{}\n",
            region_id,
            left,
            right,
            String::from_utf8_lossy(trimmed_ref)
        ));
        let quals = |v: &[u8]| v.iter().map(u8::to_string).collect::<Vec<_>>().join(",");
        for (r, d) in &prepared {
            let (ins, del) = crate::pcr_error::adjust(
                &d.bases,
                &d.insertion_qualities,
                &d.deletion_qualities,
                pcr,
            )?;
            let q = cap_qualities(
                &d.base_qualities,
                &ins,
                &del,
                r.mapping_quality,
                CappingPolicy::default(),
            )?;
            trace.push_str(&format!(
                "READ\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                region_id,
                trace_read_name(r, paired),
                d.start,
                d.cigar,
                String::from_utf8_lossy(&d.bases),
                quals(&q.bases),
                quals(&q.insertion_open),
                quals(&q.deletion_open),
                quals(&q.gap_continuation)
            ));
            scoring_segments.push(d.bases.clone());
            reads.push(PreparedRead {
                bases: d.bases.clone(),
                base_qualities: q.bases,
                insertion_open: q.insertion_open,
                deletion_open: q.deletion_open,
                gap_continuation: q.gap_continuation,
            });
        }
        let scored = if paired.is_some() {
            crate::candidate_likelihoods::assemble_and_score_tails(
                k,
                trimmed_ref,
                &scoring_segments,
                0,
                &reads,
            )?
        } else {
            assemble_and_score(k, trimmed_ref, &scoring_segments, 0, &reads)?
        };
        let mut actual: Vec<_> = scored
            .assembly
            .candidates
            .iter()
            .map(|h| h.bases.clone())
            .collect();
        actual.sort();
        if actual != expected {
            return Err("trimmed graph changes candidate set".into());
        }
        for h in &scored.assembly.candidates {
            trace.push_str(&format!(
                "HAP\t{}\t{}\n",
                region_id,
                String::from_utf8_lossy(&h.bases)
            ));
        }
        let post = process_candidates(
            &scored,
            &reads.iter().map(|r| r.bases.len()).collect::<Vec<_>>(),
            FixedPostprocess {
                log10_cap: -4.5,
                include_reference_in_best: true,
                expected_error_rate: 0.02,
            },
        )?;
        if !post.rejected_indices.is_empty() {
            return Err("read disqualification unsupported".into());
        }
        let calls = genotype_mixed_sites(&scored.assembly, &post.filtered, &name, left)?;
        for g in calls {
            let e = &g.event;
            let a = annotate_biallelic(&g.likelihoods)?;
            if let Some(ref mut sink) = evidence {
                sink.push(AlleleEvidence {
                    position: e.start,
                    reference: e.reference.clone(),
                    alternate: e.alternate.clone(),
                    matrix: g.likelihoods.allele_likelihoods.clone(),
                    read_names: prepared.iter().map(|(r, _)| r.read_name.clone()).collect(),
                });
            }
            if let (Some(p), Some(sink)) = (paired, paired_sink.as_deref_mut()) {
                let identities = prepared
                    .iter()
                    .map(|(r, _)| p.identity_for(r).cloned().ok_or("matrix identity missing"))
                    .collect::<Result<Vec<_>, _>>()?;
                let covers_site = prepared
                    .iter()
                    .map(|(_, d)| d.start <= e.start && d.start + d.bases.len() as u32 > e.start)
                    .collect();
                sink.push(PairedAlleleEvidence {
                    position: e.start,
                    reference: e.reference.clone(),
                    alternate: e.alternate.clone(),
                    matrix: g.likelihoods.allele_likelihoods.clone(),
                    identities,
                    covers_site,
                });
            }
            let ad = a.allele_depths.ok_or("no-call")?;
            if e.start < region.start
                || e.end > region.end
                || observed.get(&e.start) != Some(&(e.reference.clone(), e.alternate.clone()))
                || g.likelihoods.genotype != Some([0, 1])
                || a.gq < 30
                || ad.iter().any(|n| *n < 2)
            {
                return Err("ownership or heterozygous support outside scope".into());
            }
            let row = format!(
                "{}\t{}\t.\t{}\t{}\t.\t.\t.\tGT:PL:GQ:AD\t0/1:{}:{}:{},{}",
                name,
                e.start,
                String::from_utf8_lossy(&e.reference),
                String::from_utf8_lossy(&e.alternate),
                g.likelihoods
                    .pl
                    .iter()
                    .map(i32::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                a.gq.min(99),
                ad[0],
                ad[1]
            );
            if body.insert(e.start, row).is_some() {
                return Err("duplicate regional call".into());
            }
        }
    }
    if body.len() != observed.len() {
        return Err("observed mismatch omitted".into());
    }
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n##source=gatk-rust-test-only-overlapping-padding-ownership\n##contig=<ID={},length={}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Informative allele depths\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n{}\n",
        name,
        len,
        sample,
        body.values().cloned().collect::<Vec<_>>().join("\n")
    );
    if body.is_empty() {
        // Keep the header's newline, but do not emit a blank data record.
        vcf.pop();
    }
    Ok(CallOutput { vcf, trace })
}
