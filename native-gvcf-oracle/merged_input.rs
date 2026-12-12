//! Strict whole merged-gVCF validation, not reconstruction of producer files.
use super::block;
use super::joint::projection;
use super::overlap_remap;
use super::schema;
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, PartialEq)]
pub enum Producer {
    Original,
    Rust,
    #[allow(dead_code)] // Not enabled by the older developer entry.
    RustPair,
    #[allow(dead_code)] // Used by installed CLI, not the older developer entry.
    RustShared,
    #[allow(dead_code)] // Installed CLI only; older developer entry keeps its original admission.
    RustSeparated,
    #[allow(dead_code)] // Installed plain paired producer only.
    RustPaired,
    #[allow(dead_code)] // Installed plain overlapping producer only.
    RustOverlapping,
    #[allow(dead_code)]
    RustRemoteReference,
    #[allow(dead_code)]
    RustDeletionOverlap,
}
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Snp,
    Insertion,
    DualInsertion,
    DistinctSnp,
    Deletion,
}
pub struct Validated {
    #[allow(dead_code)] // Consumed by installed shared-phase inference only.
    pub phase: BTreeMap<u32, super::joint::Phase>,
    pub zero_depth: bool,
}
fn id(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 100
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
}
fn number(s: &str) -> Result<u32> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("unsigned decimal required".into());
    }
    let n: u32 = s.parse()?;
    if n > 1_000_000 {
        return Err("integer budget".into());
    }
    Ok(n)
}
fn vector<const N: usize>(s: &str) -> Result<[u32; N]> {
    s.split(',')
        .map(number)
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "array cardinality".into())
}
fn fields(s: &str) -> Result<BTreeMap<&str, &str>> {
    let mut out = BTreeMap::new();
    for term in s.split(';') {
        let (k, v) = term.split_once('=').ok_or("INFO value required")?;
        if v.is_empty() || out.insert(k, v).is_some() {
            return Err("empty/duplicate INFO".into());
        }
    }
    Ok(out)
}
/// Validate every record before any inference or publication. The original text
/// is then passed unchanged to the existing joint model.
pub fn validate(reference: &str, text: &str, producer: Producer) -> Result<Validated> {
    validate_plain(reference, text, producer, 2, Shape::Snp)
}
#[allow(dead_code)]
pub fn validate_three(reference: &str, text: &str, producer: Producer) -> Result<Validated> {
    if matches!(
        producer,
        Producer::RustPair | Producer::RustShared | Producer::RustSeparated | Producer::RustPaired
    ) {
        return Err("three-sample Rust-pair unsupported".into());
    }
    let checked = validate_plain(reference, text, producer, 3, Shape::Snp)?;
    if producer == Producer::RustOverlapping && !checked.zero_depth {
        return Err("three-sample overlap requires canonical uncovered evidence".into());
    }
    Ok(checked)
}
#[allow(dead_code)]
pub fn validate_cohort(
    reference: &str,
    text: &str,
    producer: Producer,
    count: usize,
) -> Result<Validated> {
    if !((4..=5).contains(&count)
        || ((4..=12).contains(&count) && producer == Producer::RustRemoteReference))
        || matches!(
            producer,
            Producer::RustPair
                | Producer::RustShared
                | Producer::RustSeparated
                | Producer::RustPaired
        )
    {
        return Err("four/five original or native merged samples required".into());
    }
    if producer == Producer::RustOverlapping && count != 5 {
        return Err("only three/five overlap cohorts validated".into());
    }
    let checked = validate_plain(reference, text, producer, count, Shape::Snp)?;
    if producer == Producer::RustOverlapping && !checked.zero_depth {
        return Err("overlap cohort requires canonical uncovered evidence".into());
    }
    Ok(checked)
}
/// Internal independently reopened insertion contract. Public SNP readers stay unchanged.
#[allow(dead_code)]
pub fn validate_insertion(reference: &str, text: &str, producer: Producer) -> Result<Validated> {
    if matches!(
        producer,
        Producer::RustPair
            | Producer::RustShared
            | Producer::RustSeparated
            | Producer::RustPaired
            | Producer::RustOverlapping
            | Producer::RustRemoteReference
    ) {
        return Err("insertion Rust-pair producer unsupported".into());
    }
    validate_plain(reference, text, producer, 2, Shape::Insertion)
}
/// Select a disjoint variant FORMAT contract before validation; never retry on error.
#[allow(dead_code)]
pub fn validate_insertion_profile(
    reference: &str,
    text: &str,
    producer: Producer,
) -> Result<Validated> {
    let mut events = text
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"));
    let event = events.next().ok_or("insertion event required")?;
    if events.next().is_some() {
        return Err("one insertion event required".into());
    }
    match event.split('\t').nth(8) {
        Some("GT:AD:DP:GQ:MIN_DP:PL:SB") => validate_insertion(reference, text, producer),
        Some("GT:AD:DP:GQ:PL:SB") => validate_dual_insertion(reference, text, producer),
        _ => Err("unsupported insertion contributor FORMAT".into()),
    }
}
/// Separate exact-two-contributor contract; the exact-one validator remains unchanged.
#[allow(dead_code)]
pub fn validate_dual_insertion(
    reference: &str,
    text: &str,
    producer: Producer,
) -> Result<Validated> {
    if matches!(
        producer,
        Producer::RustPair
            | Producer::RustShared
            | Producer::RustSeparated
            | Producer::RustPaired
            | Producer::RustOverlapping
            | Producer::RustRemoteReference
    ) {
        return Err("dual insertion Rust-pair unsupported".into());
    }
    validate_plain(reference, text, producer, 2, Shape::DualInsertion)
}
/// One independently reopened two-ALT SNP; no source reconstruction or retention hints.
#[allow(dead_code)]
pub fn validate_distinct(reference: &str, text: &str, producer: Producer) -> Result<Validated> {
    if matches!(
        producer,
        Producer::RustPair
            | Producer::RustShared
            | Producer::RustSeparated
            | Producer::RustPaired
            | Producer::RustOverlapping
            | Producer::RustRemoteReference
    ) {
        return Err("distinct Rust-pair unsupported".into());
    }
    validate_plain(reference, text, producer, 2, Shape::DistinctSnp)
}
/// Internal single-base deletion plus its canonical interior star, independently read.
#[allow(dead_code)]
pub fn validate_deletion(reference: &str, text: &str, producer: Producer) -> Result<Validated> {
    if matches!(
        producer,
        Producer::RustPair
            | Producer::RustShared
            | Producer::RustSeparated
            | Producer::RustPaired
            | Producer::RustOverlapping
            | Producer::RustRemoteReference
    ) {
        return Err("deletion Rust-pair unsupported".into());
    }
    validate_plain(reference, text, producer, 2, Shape::Deletion)
}
fn validate_plain(
    reference: &str,
    text: &str,
    producer: Producer,
    sample_count: usize,
    shape: Shape,
) -> Result<Validated> {
    if reference.len() > 8192 || text.len() > 1 << 20 {
        return Err("input byte budget".into());
    }
    let mut fasta = reference.lines();
    let contig = fasta
        .next()
        .and_then(|l| l.strip_prefix('>'))
        .and_then(|l| {
            if matches!(
                producer,
                Producer::RustPair
                    | Producer::RustShared
                    | Producer::RustSeparated
                    | Producer::RustPaired
                    | Producer::RustOverlapping
                    | Producer::RustRemoteReference
            ) {
                l.split_whitespace().next()
            } else {
                Some(l)
            }
        })
        .filter(|x| id(x))
        .ok_or("one simple FASTA contig required")?;
    let bases = fasta.collect::<String>();
    if bases.is_empty()
        || bases.len()
            > if matches!(
                producer,
                Producer::RustPair
                    | Producer::RustShared
                    | Producer::RustSeparated
                    | Producer::RustPaired
                    | Producer::RustOverlapping
                    | Producer::RustRemoteReference
            ) {
                2000
            } else {
                4096
            }
        || !bases.bytes().all(|b| b"ACGT".contains(&b))
    {
        return Err("bounded ACGT reference required".into());
    }
    validate_profile(
        contig,
        bases.len() as u64,
        text,
        producer,
        |pos| {
            bases
                .as_bytes()
                .get(pos as usize - 1)
                .copied()
                .ok_or_else(|| "reference coordinate".into())
        },
        false,
        sample_count,
        shape,
    )
}
/// Validate with absolute coordinates and the full contig length, never a rebased window.
#[allow(dead_code)]
pub fn validate_reference(
    contig: &str,
    length: u64,
    text: &str,
    producer: Producer,
    base_at: impl FnMut(u64) -> Result<u8>,
) -> Result<Validated> {
    validate_profile(
        contig,
        length,
        text,
        producer,
        base_at,
        false,
        2,
        Shape::Snp,
    )
}
#[allow(dead_code)]
pub fn validate_indexed(
    contig: &str,
    length: u64,
    text: &str,
    producer: Producer,
    base_at: impl FnMut(u64) -> Result<u8>,
) -> Result<Validated> {
    validate_profile(contig, length, text, producer, base_at, true, 2, Shape::Snp)
}
#[allow(clippy::too_many_arguments)]
fn validate_profile(
    contig: &str,
    length: u64,
    text: &str,
    producer: Producer,
    mut base_at: impl FnMut(u64) -> Result<u8>,
    allow_region: bool,
    sample_count: usize,
    shape: Shape,
) -> Result<Validated> {
    let distinct = shape == Shape::DistinctSnp;
    let dual_insertion = shape == Shape::DualInsertion;
    let insertion = matches!(shape, Shape::Insertion | Shape::DualInsertion);
    let deletion = shape == Shape::Deletion;
    if !id(contig) || length == 0 || text.len() > 1 << 20 {
        return Err("reference/input contract".into());
    }
    let template = match producer {
        Producer::Original => include_str!("merged-original-schema.txt"),
        Producer::Rust => include_str!("merged-rust-schema.txt"),
        Producer::RustPaired => include_str!("rust-paired-schema.txt"),
        Producer::RustOverlapping => include_str!("rust-overlapping-schema.txt"),
        Producer::RustDeletionOverlap => include_str!("rust-snp-schema.txt"),
        Producer::RustPair => include_str!("rust-snp-schema.txt"),
        Producer::RustShared => include_str!("rust-shared-schema.txt"),
        Producer::RustSeparated => include_str!("rust-separated-schema.txt"),
        Producer::RustRemoteReference => include_str!("rust-remote-reference-schema.txt"),
    };
    let mut required: BTreeSet<String> = template.lines().map(str::to_owned).collect();
    let shared = matches!(producer, Producer::RustShared);
    let separated = matches!(producer, Producer::RustSeparated);
    let remote = producer == Producer::RustRemoteReference;
    let multi = remote
        && text
            .lines()
            .any(|l| l == "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1");
    if multi && !matches!(sample_count, 6 | 12) {
        return Err("multi-contributor six/twelve sample contract".into());
    }
    let two_sites = shared || separated || remote;
    if remote && !(3..=12).contains(&sample_count) {
        return Err("remote merged input requires 3–12 samples".into());
    }
    if remote {
        required.remove("##source=gatk-rust-snp-remote-reference-development-v1");
        required.insert(
            if multi {
                "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1"
            } else {
                "##source=gatk-rust-native-combine-remote-reference-dev-v1"
            }
            .into(),
        );
    } else if matches!(producer, Producer::RustOverlapping) {
        required.remove("##source=gatk-rust-overlapping-paired-snp-development-v1");
        required.insert("##source=gatk-rust-native-combine-overlapping-snp-dev-v1".into());
    } else if matches!(producer, Producer::RustPaired) {
        required.remove("##source=gatk-rust-nonoverlapping-paired-snp-development-v1");
        required.insert("##source=gatk-rust-native-combine-paired-snp-dev-v1".into());
    } else if separated {
        required.remove("##source=gatk-rust-separated-snps-development");
        required.insert("##source=gatk-rust-native-combine-separated-dev".into());
    } else if shared {
        required.remove("##source=gatk-rust-joint-snps-diagnostic-v1");
        required.insert("##source=gatk-rust-native-combine-shared-dev".into());
    } else if producer == Producer::RustDeletionOverlap {
        required.remove("##source=gatk-rust-isolated-snp-development");
        required.insert("##source=gatk-rust-native-combine-deletion-overlap-dev-v1".into());
    } else if matches!(producer, Producer::RustPair) {
        required.remove("##source=gatk-rust-isolated-snp-development");
        required.insert("##source=gatk-rust-native-combine-dev".to_string());
    }
    required.insert(format!("##contig=<ID={contig},length={length}>"));
    let mut provenance = Vec::new();
    let mut seen = BTreeSet::new();
    let lines: Vec<_> = text.lines().collect();
    if lines.first() != Some(&"##fileformat=VCFv4.2")
        || lines.iter().any(|l| l.len() > 65536 || l.contains('\r'))
    {
        return Err("fileformat/physical line contract".into());
    }
    let header_at = lines
        .iter()
        .position(|l| l.starts_with("#CHROM\t"))
        .ok_or("sample header required")?;
    if header_at > 128 {
        return Err("header budget".into());
    }
    let mut region = None;
    let mut region_metadata = 0;
    for line in &lines[..header_at] {
        if !seen.insert(*line) {
            return Err("duplicate metadata".into());
        }
        if line.starts_with("##GATKCommandLine=") {
            provenance.push(*line);
        } else if allow_region
            && matches!(producer, Producer::Original | Producer::Rust)
            && **line == *"##FILTER=<ID=PASS,Description=\"All filters passed\">"
        {
            region_metadata |= 1;
        } else if allow_region
            && matches!(producer, Producer::Original | Producer::Rust)
            && schema::region_metadata::version(line)
        {
            if region_metadata & 2 != 0 {
                return Err("duplicate region version".into());
            }
            region_metadata |= 2;
        } else if allow_region
            && matches!(producer, Producer::Original | Producer::Rust)
            && line.starts_with("##bcftools_viewCommand=")
        {
            if region.is_some() {
                return Err("duplicate region command".into());
            }
            region = Some(schema::region_metadata::command(line, contig, length)?);
            region_metadata |= 4;
        } else if !required.remove(*line) {
            return Err("unexpected/conflicting merged declaration".into());
        }
    }
    if !required.is_empty() {
        return Err("missing merged declaration".into());
    }
    if region_metadata != 0 && region_metadata != 7 {
        return Err("incomplete region producer metadata".into());
    }
    let head: Vec<_> = lines[header_at].split('\t').collect();

    if head.len() != 9 + sample_count
        || head[..9]
            != [
                "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
            ]
        || head[9..].iter().any(|s| !id(s))
        || head[9..].windows(2).any(|w| w[0] >= w[1])
    {
        return Err(if sample_count > 2 {
            "requested distinct sorted cohort sample columns required"
        } else {
            "two distinct sorted sample columns required"
        }
        .into());
    }
    let expected = match producer {
        Producer::Original => vec!["HaplotypeCaller".to_string(), "CombineGVCFs".to_string()],
        Producer::Rust => head[9..]
            .iter()
            .map(|s| format!("HaplotypeCaller_{s}"))
            .collect(),
        Producer::RustPair
        | Producer::RustShared
        | Producer::RustSeparated
        | Producer::RustPaired
        | Producer::RustOverlapping
        | Producer::RustRemoteReference
        | Producer::RustDeletionOverlap => Vec::new(),
    };
    if provenance.len() != expected.len() {
        return Err("provenance declaration count does not match selected producer".into());
    }
    for name in expected {
        let prefix = format!("##GATKCommandLine=<ID={name},");
        let p: Vec<_> = provenance
            .iter()
            .filter(|l| l.starts_with(&prefix))
            .collect();
        if p.len() != 1 {
            return Err("merged provenance mode/sample mismatch".into());
        }
        schema::validate_command_provenance(p[0], &name)?;
    }
    let records = &lines[header_at + 1..];
    if records.is_empty() || records.len() > 4096 {
        return Err("record budget".into());
    }
    if region.is_some() && records.len() != 5 {
        return Err("region profile requires five merged records".into());
    }
    let mut deletion_anchor: Option<Vec<&str>> = None;
    let mut star_seen = false;
    let mut absent = Vec::new();
    let mut previous = None;
    let mut phase: BTreeMap<u32, super::joint::Phase> = BTreeMap::new();
    let mut previous_separated_site: Option<u32> = None;
    let mut shared_phase_mode = None;
    let mut shared_contributor = None;
    let mut sites = 0;
    let mut zero_depth = false;
    let mut contributor = None;
    let mut contributors = BTreeSet::new();
    let mut flat_tail = BTreeSet::new();
    for (index, line) in records.iter().enumerate() {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 9 + sample_count
            || f.iter().any(|s| s.is_empty())
            || f[0] != contig
            || f[2] != "."
            || f[5] != "."
            || f[6] != "."
        {
            return Err("merged row layout/QUAL/FILTER".into());
        }
        let pos = number(f[1])?;
        if pos == 0
            || f[3].len()
                != if deletion && f[4] != "<NON_REF>" && f[4] != "*,<NON_REF>" {
                    2
                } else {
                    1
                }
            || u64::from(pos) + f[3].len() as u64 - 1 > length
            || previous.is_some_and(|e| pos != e + 1)
        {
            return Err("reference/contiguous record coordinates".into());
        }
        for (offset, base) in f[3].bytes().enumerate() {
            if base_at(u64::from(pos) + offset as u64)? != base {
                return Err("complete REF span mismatch".into());
            }
        }
        if deletion && f[4] == "*,<NON_REF>" {
            let anchor = deletion_anchor.as_ref().ok_or("orphan interior star")?;
            let anchor_pos = number(anchor[1])?;
            let anchor_info = fields(anchor[7])?;
            if star_seen
                || pos != anchor_pos + 1
                || previous != Some(anchor_pos)
                || f[3] != &anchor[3][1..]
                || f[7] != format!("DP={}", anchor_info["DP"])
                || f[8..] != anchor[8..]
            {
                return Err("unverified deletion interior evidence or position".into());
            }
            // This narrow frozen profile preserves all per-sample evidence at the interior.
            // Other block boundaries/evidence changes are rejected, never guessed from the anchor.
            star_seen = true;
            previous = Some(pos);
            continue;
        }
        let end = if f[4] == "<NON_REF>" {
            let mut ends = Vec::new();
            for (sample, value) in f[9..].iter().enumerate() {
                if region.is_some() && *value == "./." {
                    if index != 0 && index + 1 != records.len() {
                        return Err("missing evidence only allowed in outer blocks".into());
                    }
                    absent.push((index, sample));
                    continue;
                }
                let b = block::Block::decode_merged_reference(
                    f[1],
                    f[7],
                    f[8],
                    value,
                    index + 1 == records.len(),
                    u32::try_from(length)?,
                )?;
                if region.is_some() && (b.min_dp == 0 || b.gq == 0) {
                    return Err("region reference evidence must be positive and nonflat".into());
                }
                if b.dp > 200 {
                    return Err("reference depth budget".into());
                }
                if b.min_dp > 0 && b.gq == 0 {
                    flat_tail.insert(sample);
                }
                ends.push(b.end);
            }
            if ends.is_empty() || ends.iter().any(|e| *e != ends[0]) {
                return Err("reference block ends disagree".into());
            }
            ends[0]
        } else {
            if let Some((start, end)) = region
                && (index != 2 || u64::from(pos) < start || u64::from(pos) > end)
            {
                return Err("SNP outside declared region/profile".into());
            }
            sites += 1;
            if sites > if two_sites { 2 } else { 1 } {
                return Err("exactly one SNP required".into());
            }
            let alt = f[4]
                .strip_suffix(",<NON_REF>")
                .ok_or("NON_REF last required")?;
            let allele_valid = if distinct {
                let a: Vec<_> = alt.split(',').collect();
                a.len() == 2
                    && a[0] != a[1]
                    && a.iter()
                        .all(|v| v.len() == 1 && b"ACGT".contains(&v.as_bytes()[0]) && *v != f[3])
            } else if deletion {
                f[3].len() == 2 && f[3].as_bytes()[0] != f[3].as_bytes()[1] && alt == &f[3][..1]
            } else if insertion {
                alt.len() == 2
                    && alt.starts_with(f[3])
                    && alt.as_bytes()[1] != f[3].as_bytes()[0]
                    && alt.bytes().all(|b| b"ACGT".contains(&b))
            } else {
                alt.len() == 1 && b"ACGT".contains(&alt.as_bytes()[0]) && alt != f[3]
            };
            if separated || remote {
                if previous_separated_site.is_some_and(|p| pos.saturating_sub(p) < 250) {
                    return Err("separated SNP distance contract".into());
                }
                previous_separated_site = Some(pos);
            }
            if two_sites {
                contributor = None;
            }
            let site_phased = shared && f[8] == "GT:AD:DP:GQ:MIN_DP:PGT:PID:PL:PS:SB";
            if shared {
                if shared_phase_mode.is_some_and(|mode| mode != site_phased) {
                    return Err("mixed phased/unphased shared sites".into());
                }
                shared_phase_mode = Some(site_phased);
            }
            let expected_format = if site_phased {
                "GT:AD:DP:GQ:MIN_DP:PGT:PID:PL:PS:SB"
            } else if dual_insertion || distinct {
                "GT:AD:DP:GQ:PL:SB"
            } else {
                "GT:AD:DP:GQ:MIN_DP:PL:SB"
            };
            if !allele_valid || f[8] != expected_format {
                return Err(if deletion {
                    "one single-base deletion plus reference FORMAT required"
                } else if insertion {
                    "one nonrepeat single-base insertion plus reference FORMAT required"
                } else {
                    "one SNP plus reference FORMAT required"
                }
                .into());
            }
            let info = fields(f[7])?;
            let keys = [
                "BaseQRankSum",
                "DP",
                "ExcessHet",
                "MQRankSum",
                "RAW_MQandDP",
                "ReadPosRankSum",
            ];
            if info.len() != keys.len() || keys.iter().any(|k| !info.contains_key(k)) {
                return Err("unsupported merged INFO set".into());
            }
            for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum", "ExcessHet"] {
                let n: f64 = info[key].parse()?;
                if !n.is_finite() || (key == "ExcessHet" && n != 0.0) {
                    return Err("nonfinite/unverified INFO".into());
                }
            }
            let mut depth = 0;
            let mut contributor_depth = 0;
            let mut distinct_alleles = BTreeSet::new();
            for (sample, value) in f[9..].iter().enumerate() {
                if distinct {
                    let (dp, allele) = distinct_sample(value)?;
                    if !distinct_alleles.insert(allele) {
                        return Err("different ALT contributors required".into());
                    }
                    depth += dp;
                    contributor_depth += dp;
                    if multi && contributors.contains(&sample) {
                        return Err("single-event producer reused across remote SNPs".into());
                    }
                    contributor = Some(sample);
                    contributors.insert(sample);
                    continue;
                }
                let mut v: Vec<_> = value.split(':').collect();
                if site_phased {
                    if v.len() == 8 && v[0] == "./." && v[1] == "." && v[5] == "." && v[6] == "." {
                        v = vec![v[0], v[1], v[2], v[3], v[4], v[7]];
                    } else if v.len() == 10
                        && v[0] == ".|."
                        && v[1] != "."
                        && matches!(v[5], "0|1" | "1|0")
                    {
                        let ps = number(v[8])?;
                        let expected_pid = format!("{}_{}_{}", pos, f[3], alt);
                        if let Some((_, first)) = phase.first_key_value() {
                            if first.sample != sample || first.pid != v[6] || first.ps != ps {
                                return Err("shared phase sample/anchor mismatch".into());
                            }
                        } else if ps != pos || v[6] != expected_pid || v[5] != "0|1" {
                            return Err("shared phase first anchor mismatch".into());
                        }
                        if phase
                            .insert(
                                pos,
                                super::joint::Phase {
                                    sample,
                                    pgt: v[5].into(),
                                    pid: v[6].into(),
                                    ps,
                                },
                            )
                            .is_some()
                        {
                            return Err("multiple phased contributors".into());
                        }
                        v = vec!["./.", v[1], v[2], v[3], v[4], v[7], v[9]];
                    } else {
                        return Err("shared phased sample fields required".into());
                    }
                }
                if dual_insertion {
                    if v.len() != 6 || v[1] == "." {
                        return Err("two explicit insertion contributors required".into());
                    }
                    // Absent MIN_DP is not zero and is not borrowed from DP.
                    // Projection already treats it as missing for variant samples.
                    v.insert(4, ".");
                }
                if !(6..=7).contains(&v.len()) || v[0] != "./." {
                    return Err("missing or typed merged genotype".into());
                }
                let dp = number(v[2])?;
                if dp > 200
                    || (((sample_count == 4 && !remote) || insertion || deletion)
                        && dp == 0
                        && !(producer == Producer::RustDeletionOverlap && sample_count == 3))
                {
                    return Err("site depth budget".into());
                }
                depth += dp;
                let args = [v[2], v[3], v[4], v[5], v[1]].map(str::to_owned);
                let projected = projection::project_fields_capped(&args)?;
                if v[1] == "." {
                    if v.len() != 6 || v[4] != v[2] {
                        return Err("reference fields/minimum depth required".into());
                    }
                    if dp == 0 {
                        if projected != "./.\t.\t.\t.\t." {
                            return Err("zero projection mismatch".into());
                        }
                        zero_depth = true;
                    } else if !projected.starts_with("0/0\t") {
                        return Err("positive flat reference unverified".into());
                    }
                } else {
                    if (!multi
                        && (sample_count == 2 || remote)
                        && !dual_insertion
                        && contributor.is_some())
                        || contributors.len() >= if multi { sample_count - 1 } else { 2 }
                        || v.len() != 7
                        || v[4] != "."
                        || !projected.starts_with("0/1\t")
                    {
                        return Err("exactly one heterozygous contributor required".into());
                    }
                    if two_sites && !remote {
                        if shared_contributor.is_some_and(|s| s != sample) {
                            return Err("two-site contributor changed across sites".into());
                        }
                        shared_contributor = Some(sample);
                    }
                    if multi && contributors.contains(&sample) {
                        return Err("single-event producer reused across remote SNPs".into());
                    }
                    contributor = Some(sample);
                    contributors.insert(sample);
                    let ad = vector::<3>(v[1])?;
                    let sb = vector::<4>(v[6])?;
                    if ad[0] == 0
                        || ad[1] == 0
                        || ad[2] != 0
                        || ad[0] + ad[1] != dp
                        || sb[0] + sb[1] != ad[0]
                        || sb[2] + sb[3] != ad[1]
                    {
                        return Err("inconsistent AD/DP/SB".into());
                    }
                    contributor_depth += dp;
                }
            }
            if multi
                && !f[9..].iter().any(|sample| {
                    let v: Vec<_> = sample.split(':').collect();
                    v.len() == 6 && v[2].parse::<u32>().is_ok_and(|d| d > 0) && v[4] != "."
                })
            {
                return Err("multi-contributor site requires covered reference".into());
            }
            let mq = vector::<2>(info["RAW_MQandDP"])?;
            if contributor.is_none()
                || (dual_insertion && contributors.len() != 2)
                || number(info["DP"])? != depth
                || mq[1] != contributor_depth
                || mq[0] > mq[1] * 254 * 254
            {
                return Err("site depth/raw MQ consistency".into());
            }
            if deletion {
                deletion_anchor = Some(f.clone());
            }
            pos
        };
        if u64::from(end) > length {
            return Err("record beyond contig".into());
        }
        if let Some((start, stop)) = region {
            let (pos, end) = (u64::from(pos), u64::from(end));
            let fits = match index {
                0 => end < start,
                1 => pos <= start && start <= end,
                2 => true,
                3 => pos <= stop && stop <= end,
                4 => pos > stop,
                _ => false,
            };
            if !fits {
                return Err("records disagree with extraction boundaries".into());
            }
        }
        previous = Some(end);
    }
    if deletion && !star_seen {
        return Err("canonical interior star required".into());
    }
    if sites != if two_sites { 2 } else { 1 }
        || (shared && shared_phase_mode == Some(true) && phase.len() != 2)
        || contributor.is_none()
        || contributors.iter().any(|s| flat_tail.contains(s))
    {
        return Err("one SNP/reference-tail scope".into());
    }
    if matches!(
        producer,
        Producer::RustPair
            | Producer::RustShared
            | Producer::RustSeparated
            | Producer::RustPaired
            | Producer::RustOverlapping
            | Producer::RustRemoteReference
    ) && zero_depth
        && !remote
        && !(matches!(sample_count, 3 | 5) && producer == Producer::RustOverlapping)
    {
        return Err("Rust-pair zero-depth site not validated".into());
    }
    if remote {
        if (!multi && contributors.len() != 2) || (multi && contributors.len() < 3) || !zero_depth {
            return Err("two distinct remote contributors and uncovered evidence required".into());
        }
        let mut uncovered = BTreeSet::new();
        for line in records {
            let f: Vec<_> = line.split('\t').collect();
            if f[4] == "<NON_REF>" {
                continue;
            }
            let mut site_zero = 0;
            for (i, sample) in f[9..].iter().enumerate() {
                let v: Vec<_> = sample.split(':').collect();
                if v[2] == "0" {
                    if contributors.contains(&i)
                        || v[3] != "0"
                        || v[4] != "0"
                        || v[5] != "0,0,0,0,0,0"
                        || !uncovered.insert(i)
                    {
                        return Err(
                            "canonical reference track uncovered at one SNP required".into()
                        );
                    }
                    site_zero += 1;
                }
            }
            if site_zero > sample_count - 2 {
                return Err("remote SNP uncovered sample budget".into());
            }
        }
        if uncovered.is_empty() {
            return Err("remote reference coverage pattern unsupported".into());
        }
    }
    if region.is_some()
        && (zero_depth || absent != vec![(0, contributor.unwrap()), (4, contributor.unwrap())])
    {
        return Err("region missing evidence must belong to SNP contributor outer blocks".into());
    }
    Ok(Validated { zero_depth, phase })
}

/// Session-backed native merged input; annotation evidence stays byte-for-byte intact.
/// Existing short-reference contracts only, not artificial high-coordinate admission.
#[allow(dead_code)]
pub fn genotype_session(
    session: &mut gatk_rust::reference_session::Session,
    text: &str,
    producer: Producer,
    indexed_region_contract: bool,
) -> Result<String> {
    if session.audited_bytes() > 1 << 20
        || matches!(
            producer,
            Producer::RustPair
                | Producer::RustShared
                | Producer::RustSeparated
                | Producer::RustPaired
                | Producer::RustOverlapping
                | Producer::RustRemoteReference
        )
    {
        return Err("native session reference/producer budget".into());
    }
    session.request(|view| {
        let contigs = view.contigs();
        let limit = if indexed_region_contract { 16384 } else { 4096 };
        if contigs.len() != 1
            || contigs[0].1 > limit
            || (!indexed_region_contract && !view.all_acgt())
        {
            return Err("native session contig contract".into());
        }
        let (name, length) = (contigs[0].0.to_owned(), contigs[0].1);
        let checked = validate_profile(
            &name,
            length,
            text,
            producer,
            |pos| Ok(view.fetch_acgt_window(0, pos, pos)?[0]),
            indexed_region_contract,
            2,
            Shape::Snp,
        )?;
        if checked.zero_depth {
            super::joint::native_zero_depth_snp(text)
        } else {
            super::joint::native_joint(text)
        }
    })
}

// Reverse only the Number=G mapping for validation, not file reconstruction.
// Every unused real ALT must map exactly to NON_REF, as in the native merger.
fn distinct_sample(value: &str) -> Result<(u32, usize)> {
    let v: Vec<_> = value.split(':').collect();
    if v.len() != 6 || v[0] != "./." {
        return Err("distinct sample FORMAT/GT".into());
    }
    let ad = vector::<4>(v[1])?;
    let dp = number(v[2])?;
    let pl = vector::<10>(v[4])?;
    let sb = vector::<4>(v[5])?;
    let allele = match (ad[1] > 0, ad[2] > 0) {
        (true, false) => 1,
        (false, true) => 2,
        _ => return Err("one unique ALT per contributor".into()),
    };
    if !(1..=200).contains(&dp)
        || ad[0] == 0
        || ad[3] != 0
        || ad.iter().sum::<u32>() != dp
        || sb[0] + sb[1] != ad[0]
        || sb[2] + sb[3] != ad[allele]
    {
        return Err("distinct AD/DP/SB consistency".into());
    }
    let source: [u32; 6] = gatk_rust::number_g::project(Some(&pl), 4, &[0, allele, 3])?
        .ok_or("present PL lost")?
        .try_into()
        .map_err(|_| "source PL cardinality")?;
    let map = [
        0,
        if allele == 1 { 1 } else { 2 },
        if allele == 2 { 1 } else { 2 },
        2,
    ];
    if gatk_rust::number_g::project(Some(&source), 3, &map)?.ok_or("present PL lost")? != pl {
        return Err("distinct PL remapping inconsistent".into());
    }
    let args = [
        v[2].to_string(),
        v[3].to_string(),
        ".".into(),
        source
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        format!("{},{},0", ad[0], ad[allele]),
    ];
    if !projection::project_fields_capped(&args)?.starts_with("0/1\t") {
        return Err("distinct source heterozygote required".into());
    }
    Ok((dp, allele))
}

/// Complete Rust overlap validation, including a checked star projection from the anchor.
/// The normalized view is only for the existing block/deletion validator, never inference.
#[allow(dead_code)]
pub fn validate_rust_deletion_overlap(reference: &str, text: &str) -> Result<Validated> {
    validate_rust_overlap_count(reference, text, 2)
}
#[allow(dead_code)]
pub fn validate_rust_deletion_overlap_three(reference: &str, text: &str) -> Result<Validated> {
    validate_rust_overlap_count(reference, text, 3)
}
fn validate_rust_overlap_count(reference: &str, text: &str, count: usize) -> Result<Validated> {
    if text.len() > 1 << 20 {
        return Err("overlap input budget".into());
    }
    let lines: Vec<_> = text.lines().collect();
    let events: Vec<_> = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    if events.len() != 2 {
        return Err("one deletion plus one interior SNP required".into());
    }
    let (ai, al) = events[0];
    let (bi, bl) = events[1];
    let a: Vec<_> = al.split('\t').collect();
    let b: Vec<_> = bl.split('\t').collect();
    if a.len() != 9 + count
        || b.len() != 9 + count
        || bi != ai + 1
        || a[3].len() != 2
        || !a[3].bytes().all(|c| b"ACGT".contains(&c))
        || b[0] != a[0]
        || b[2] != "."
        || b[5] != "."
        || b[6] != "."
        || b[3] != &a[3][1..]
        || number(a[1])?.checked_add(1) != Some(number(b[1])?)
        || b[8]
            != if count == 3 {
                "GT:AD:DP:GQ:MIN_DP:PL:SB"
            } else {
                "GT:AD:DP:GQ:PL:SB"
            }
    {
        return Err("overlap anchor/interior geometry".into());
    }
    let alt: Vec<_> = b[4].split(',').collect();
    if alt.len() != 3
        || alt[0].len() != 1
        || !b"ACGT".contains(&alt[0].as_bytes()[0])
        || alt[0] == b[3]
        || alt[1..] != ["*", "<NON_REF>"]
    {
        return Err("interior SNP/star allele order".into());
    }
    let av: Vec<Vec<_>> = a[9..].iter().map(|v| v.split(':').collect()).collect();
    let del: Vec<_> = av
        .iter()
        .enumerate()
        .filter(|(_, v)| v.get(1) != Some(&"."))
        .collect();
    if del.len() != 1 || del[0].1.len() != 7 {
        return Err("one deletion contributor required".into());
    }
    let di = del[0].0;
    let mut depth = 0u32;
    let mut snp_depth = 0;
    let mut reference_samples = 0;
    let mut reference_index = None;
    for (i, value) in b[9..].iter().enumerate() {
        let mut v: Vec<_> = value.split(':').collect();
        if count == 3 && v.len() == 6 && v[0] == "./." && v[1] == "." {
            if i == di || av[i].len() != 6 || av[i][1] != "." || v[2] != v[4] {
                return Err("overlap reference role/MIN_DP".into());
            }
            let dp = number(v[2])?;
            let gq = number(v[3])?;
            let pl = vector::<10>(v[5])?;
            let original = [pl[0], pl[1], pl[2]];
            let expected = gatk_rust::number_g::project(Some(&original), 2, &[0, 1, 1, 1])?
                .ok_or("reference PL")?;
            if dp == 0
                || dp > 128
                || gq == 0
                || gq != pl[1].min(pl[2]).min(99)
                || pl[0] != 0
                || pl.as_slice() != expected
            {
                return Err("covered overlap reference projection".into());
            }
            if av[i][2] == "0" && av[i] != ["./.", ".", "0", "0", "0", "0,0,0,0,0,0"] {
                return Err("canonical zero overlap anchor required".into());
            }
            reference_index = Some(i);
            // The anchor is independently checked by the whole-record validator below.
            reference_samples += 1;
            depth += dp;
            continue;
        }
        if count == 3 {
            if v.len() != 7 || v[4] != "." {
                return Err("overlap variant MIN_DP".into());
            }
            v.remove(4);
        }
        if v.len() != 6 || v[0] != "./." {
            return Err("interior sample FORMAT".into());
        }
        let dp = number(v[2])?;
        let gq = number(v[3])?;
        if dp == 0 || dp > 128 {
            return Err("interior depth budget".into());
        }
        depth += dp;
        let ad = vector::<4>(v[1])?;
        let pl = vector::<10>(v[4])?;
        let sb = vector::<4>(v[5])?;
        if i == di {
            let (expected_ad, expected_pl) = overlap_remap::remap_with_star(
                b'*',
                [alt[0].as_bytes()[0], b'*'],
                vector::<3>(av[i][1])?,
                vector::<6>(av[i][5])?,
            )?;
            if ad != expected_ad
                || pl != expected_pl
                || v[2] != av[i][2]
                || v[3] != av[i][3]
                || v[5] != av[i][6]
            {
                return Err("star evidence not bound to deletion anchor".into());
            }
        } else {
            let original_ad = [ad[0], ad[1], ad[3]];
            let original_pl = [pl[0], pl[1], pl[2], pl[6], pl[7], pl[9]];
            let (expected_ad, expected_pl) = overlap_remap::remap_with_star(
                alt[0].as_bytes()[0],
                [alt[0].as_bytes()[0], b'*'],
                original_ad,
                original_pl,
            )?;
            if ad != expected_ad
                || pl != expected_pl
                || ad[0] == 0
                || ad[1] == 0
                || ad[3] != 0
                || ad.iter().try_fold(0u32, |x, y| x.checked_add(*y)) != Some(dp)
                || sb[0].checked_add(sb[1]) != Some(ad[0])
                || sb[2].checked_add(sb[3]) != Some(ad[1])
                || original_pl[1] != 0
                || original_pl
                    .iter()
                    .enumerate()
                    .any(|(j, p)| j != 1 && *p == 0)
                || gq
                    != original_pl
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| *j != 1)
                        .map(|(_, p)| *p)
                        .min()
                        .unwrap()
                        .min(99)
            {
                return Err("interior SNP evidence/remapping".into());
            }
            snp_depth = dp;
        }
    }
    if av
        .iter()
        .enumerate()
        .any(|(i, v)| v.get(2) == Some(&"0") && reference_index != Some(i))
    {
        return Err("only the reference track may be zero at the anchor".into());
    }
    if reference_samples != count - 2 {
        return Err("overlap reference sample count".into());
    }
    let info = fields(b[7])?;
    let keys = [
        "BaseQRankSum",
        "DP",
        "ExcessHet",
        "MQRankSum",
        "RAW_MQandDP",
        "ReadPosRankSum",
    ];
    if info.len() != keys.len()
        || keys.iter().any(|k| !info.contains_key(k))
        || number(info["DP"])? != depth
    {
        return Err("interior INFO/depth".into());
    }
    let mq = vector::<2>(info["RAW_MQandDP"])?;
    if mq[1] != snp_depth || mq[0] < 1600 * snp_depth || mq[0] > 3600 * snp_depth {
        return Err("interior raw MQ".into());
    }
    for key in ["BaseQRankSum", "MQRankSum", "ReadPosRankSum", "ExcessHet"] {
        let v: f64 = info[key].parse()?;
        if !v.is_finite() || v.abs() > 12.0 || (key == "ExcessHet" && v != 0.0) {
            return Err("interior annotation bounds".into());
        }
    }
    let anchor_info = fields(a[7])?;
    let mut star = a.clone();
    star[1] = b[1];
    star[3] = b[3];
    star[4] = "*,<NON_REF>";
    let dp = format!("DP={}", anchor_info.get("DP").ok_or("anchor DP")?);
    star[7] = &dp;
    let replacement = star.join("\t");
    let view = lines
        .iter()
        .enumerate()
        .map(|(i, l)| if i == bi { replacement.as_str() } else { l })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    validate_plain(
        reference,
        &view,
        Producer::RustDeletionOverlap,
        count,
        Shape::Deletion,
    )
}
