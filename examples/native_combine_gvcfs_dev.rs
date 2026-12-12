//! Strict synthetic native-producer slice; not a general CombineGVCFs command.
#[allow(dead_code)]
#[path = "../native-gvcf-oracle/block.rs"]
pub(crate) mod block;
#[allow(dead_code)]
#[path = "combine_gvcfs_dev.rs"]
mod bounded;
#[path = "../native-gvcf-oracle/cohort_arrival.rs"]
mod cohort_order;
pub use bounded::read_small;
#[path = "../native-gvcf-oracle/rust_schema.rs"]
mod rust_schema;
#[path = "../native-gvcf-oracle/schema.rs"]
pub(crate) mod schema;
use gatk_rust::output_pair::write_new_file;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
#[path = "../native-gvcf-oracle/allele_remap.rs"]
pub(crate) mod allele_remap;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Snp,
    PairedSnp,
    OverlappingSnp,
    SharedSnp,
    SeparatedSnp,
    RemoteReferenceSnp,
    Insertion,
    Deletion,
    DeletionSnp,
}
struct Phase {
    pgt: String,
    pid: String,
    ps: u32,
}
struct Snp {
    phase: Option<Phase>,
    pos: u32,
    alt: String,
    reference: String,
    dp: u32,
    gq: u32,
    ad: String,
    pl: String,
    sb: String,
    info: BTreeMap<String, String>,
}
enum Record {
    Ref(block::Block),
    Snp(Snp),
}
impl Record {
    fn start(&self) -> u32 {
        match self {
            Self::Ref(b) => b.start,
            Self::Snp(s) => s.pos,
        }
    }
    fn end(&self) -> u32 {
        match self {
            Self::Ref(b) => b.end,
            Self::Snp(s) => s.pos + s.reference.len() as u32 - 1,
        }
    }
}
fn num(s: &str) -> Result<u32> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err("decimal integer required".into());
    }
    let v: u32 = s.parse()?;
    if v > 1_000_000 {
        return Err("numeric budget exceeded".into());
    }
    Ok(v)
}
fn vector(s: &str, n: usize) -> Result<Vec<u32>> {
    let v = s.split(',').map(num).collect::<Result<Vec<_>>>()?;
    if v.len() != n {
        return Err("field cardinality".into());
    }
    Ok(v)
}
fn decode(
    h: &schema::Header<'_>,
    contig: &str,
    length: usize,
    base: &mut dyn FnMut(u64) -> Result<u8>,
    shape: Shape,
    rust: bool,
    native_reference_tail: bool,
) -> Result<Vec<Record>> {
    let insertion = shape == Shape::Insertion;
    let deletion = shape == Shape::Deletion;
    let overlap = shape == Shape::DeletionSnp;
    let mut records: Vec<Record> = Vec::new();
    for line in &h.records {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 10 || f[0] != contig || f[2] != "." || f[6] != "." {
            return Err("unsupported record layout/filter".into());
        }
        let pos = num(f[1])?;
        if pos == 0
            || pos as usize > length
            || f[3].len()
                != if (deletion || (overlap && f[3].len() == 2)) && f[4] != "<NON_REF>" {
                    2
                } else {
                    1
                }
            || (pos as usize - 1)
                .checked_add(f[3].len())
                .is_none_or(|end| end > length)
        {
            return Err("reference mismatch".into());
        }
        for (i, expected) in f[3].bytes().enumerate() {
            if base(u64::from(pos) + i as u64)? != expected {
                return Err("reference mismatch".into());
            }
        }
        if let Some(previous) = records.last()
            && pos != previous.end() + 1
        {
            return Err("producer coverage must be contiguous".into());
        }
        let record = if f[4] == "<NON_REF>" {
            if f[5] != "." {
                return Err("reference-block QUAL unsupported".into());
            }
            let b = if rust {
                block::Block::decode_rust(f[1], f[7], f[8], f[9])?
            } else if native_reference_tail && h.records.last() == Some(line) {
                block::Block::decode_native_terminal(f[1], f[7], f[8], f[9])?
            } else {
                block::Block::decode(f[1], f[7], f[8], f[9], false)?
            };
            if rust && b.min_dp > 0 && b.gq == 0 && h.records.last() != Some(line) {
                return Err("flat positive-depth block must be terminal".into());
            }
            if rust
                && (b.dp > 200
                    || b.gq != b.pl[1].min(b.pl[2]).min(99)
                    || (b.min_dp > 0 && b.gq == 0 && rust_schema::is_snp(h)))
            {
                return Err("Rust reference block depth/GQ or producer boundary".into());
            }
            if b.end as usize > length {
                return Err("block outside reference".into());
            }
            Record::Ref(b)
        } else {
            let alt = f[4]
                .strip_suffix(",<NON_REF>")
                .ok_or("only one concrete SNP plus NON_REF")?;
            let supported = if deletion || (overlap && f[3].len() == 2) {
                alt.len() == 1 && f[3].starts_with(alt) && f[3].as_bytes()[0] != f[3].as_bytes()[1]
            } else if insertion {
                alt.len() == 2
                    && alt.starts_with(f[3])
                    && b"ACGT".contains(&alt.as_bytes()[1])
                    && alt.as_bytes()[1] != f[3].as_bytes()[0]
            } else {
                alt.len() == 1 && b"ACGT".contains(&alt.as_bytes()[0]) && alt != f[3]
            };
            if !supported {
                return Err("non-SNP allele unsupported".into());
            }
            if rust
                && overlap
                && f[3].len() == 2
                && (u64::from(pos) + 2 > length as u64
                    || base(u64::from(pos) + 2)? == f[3].as_bytes()[1])
            {
                return Err("repeat or edge deletion context unsupported".into());
            }
            let qual: f64 = f[5].parse()?;
            if !qual.is_finite() || qual < 0.0 {
                return Err("invalid SNP QUAL".into());
            }
            let shared = shape == Shape::SharedSnp;
            let v: Vec<_> = f[9].split(':').collect();
            let (phase, ad, dp, gq, pl, sb) = if shared && f[8] != "GT:AD:DP:GQ:PL:SB" {
                if !rust_schema::is_shared(h) || f[8] != "GT:AD:DP:GQ:PGT:PID:PL:PS:SB" {
                    return Err("shared SNP phase FORMAT required".into());
                }
                let [gt, ad, dp, gq, pgt, pid, pl, ps, sb] = v.as_slice() else {
                    return Err("verified phased GT/PGT required".into());
                };
                if gt != pgt || !matches!(*gt, "0|1" | "1|0") {
                    return Err("consistent heterozygous GT/PGT required".into());
                }
                (
                    Some(Phase {
                        pgt: (*pgt).into(),
                        pid: (*pid).into(),
                        ps: num(ps)?,
                    }),
                    *ad,
                    *dp,
                    *gq,
                    *pl,
                    *sb,
                )
            } else {
                if f[8] != "GT:AD:DP:GQ:PL:SB" {
                    return Err("native SNP FORMAT must include exactly GT/AD/DP/GQ/PL/SB".into());
                }
                let ["0/1", ad, dp, gq, pl, sb] = v.as_slice() else {
                    return Err("only unphased diploid heterozygous SNP".into());
                };
                (None, *ad, *dp, *gq, *pl, *sb)
            };
            let (dp, gq) = (num(dp)?, num(gq)?);
            let ads = vector(ad, 3)?;
            let pls = vector(pl, 6)?;
            let sbs = vector(sb, 4)?;
            let gq_from_pl = pls
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != 1)
                .map(|(_, v)| *v)
                .min()
                .unwrap()
                .min(99);
            if dp == 0
                || gq != gq_from_pl
                || gq == 0
                || pls[1] != 0
                || pls.iter().enumerate().any(|(i, v)| i != 1 && *v == 0)
                || ads[0] == 0
                || ads[1] == 0
                || ads[2] != 0
                || ads[0] + ads[1] != dp
                || sbs[0] + sbs[1] != ads[0]
                || sbs[2] + sbs[3] != ads[1]
            {
                return Err(
                    "unverified SNP likelihood/depth/GQ or inconsistent four-count SB".into(),
                );
            }
            let mut info: BTreeMap<String, String> = BTreeMap::new();
            for term in f[7].split(';') {
                let (k, v) = term.split_once('=').ok_or("INFO value required")?;
                if info.insert(k.to_string(), v.to_string()).is_some() {
                    return Err("duplicate INFO".into());
                }
            }
            let required = ["DP", "ExcessHet", "MLEAC", "MLEAF", "RAW_MQandDP"];
            let optional = ["BaseQRankSum", "MQRankSum", "ReadPosRankSum"];
            if required.iter().any(|k| !info.contains_key(*k))
                || info
                    .keys()
                    .any(|k| !required.contains(&k.as_str()) && !optional.contains(&k.as_str()))
            {
                return Err("unsupported native annotation set".into());
            }
            if num(&info["DP"])? != dp || vector(&info["MLEAC"], 2)? != [1, 0] {
                return Err("inconsistent SNP INFO depth/count".into());
            }
            let af = info["MLEAF"]
                .split(',')
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            if af != [0.5, 0.0] {
                return Err("unverified allele frequency".into());
            }
            let mq = vector(&info["RAW_MQandDP"], 2)?;
            if mq[1] != dp {
                return Err("raw MQ depth mismatch".into());
            }
            for key in optional {
                if info.get(key).is_some_and(|v| v == ".") {
                    info.remove(key);
                }
            }
            for k in ["BaseQRankSum", "ExcessHet", "MQRankSum", "ReadPosRankSum"] {
                if let Some(value) = info.get(k) {
                    gatk_rust::bounded_annotations::vcf_double(value.parse()?)?;
                }
            }
            if rust {
                let small = ads[0].max(ads[1]) < 10;
                // The SNP Caller now supports the exact small-group branch. Its
                // most extreme mid-p is bounded by fully separated rank groups.
                // This checks the serialized values, not the unrecorded read ranks.
                if small {
                    if !matches!(shape, Shape::Snp | Shape::OverlappingSnp) {
                        return Err("small-group indel annotation contract unsupported".into());
                    }
                    let bound = gatk_rust::isolated_snp_annotations::rank_sum(
                        &vec![0; ads[1] as usize],
                        &vec![1; ads[0] as usize],
                    )?
                    .abs();
                    for key in optional {
                        let value: f64 = info
                            .get(key)
                            .ok_or("small-group rank annotation missing")?
                            .parse()?;
                        if !value.is_finite() || value.abs() > bound + 0.0005 {
                            return Err(
                                "small-group rank annotation outside count-derived bound".into()
                            );
                        }
                    }
                }
                if dp > 128
                    || optional.iter().any(|k| !info.contains_key(*k))
                    // Finite values were checked above. With <=128 reads and the bounded
                    // normal/exact rank-sum branches, |Z| remains below12.
                    || info["BaseQRankSum"].parse::<f64>()?.abs() > 12.0
                    || info["ExcessHet"].parse::<f64>()? != 0.0
                    || mq[0] < 1600 * dp
                    || mq[0] > 3600 * dp
                {
                    return Err("Rust SNP producer annotation/depth bounds".into());
                }
                let evidence = gatk_rust::allele_frequency::Evidence::Present {
                    depth: dp,
                    pl: pls.clone().try_into().map_err(|_| "PL cardinality")?,
                };
                let posterior = gatk_rust::allele_frequency::calculate_single(&evidence)?;
                let qual = if overlap && f[3].len() == 2 {
                    gatk_rust::mixed_af::calculate(
                        &[gatk_rust::mixed_af::Input {
                            ploidy: 2,
                            pl: Some(&pls),
                        }],
                        &[10.0, 0.00125, 0.00125],
                        None,
                    )?
                    .qual
                } else {
                    posterior.qual
                };
                if f[5] != format!("{qual:.2}") {
                    return Err("Rust SNP QUAL inconsistent with PL".into());
                }
            }
            // Original merger removes stale counts/frequencies, clears QUAL and GT,
            // preserves SB/raw MQ and single-contributor rank-sum evidence.
            info.remove("MLEAC");
            info.remove("MLEAF");
            Record::Snp(Snp {
                phase,
                pos,
                alt: alt.into(),
                reference: f[3].into(),
                dp,
                gq,
                ad: ad.into(),
                pl: pl.into(),
                sb: sb.into(),
                info,
            })
        };
        records.push(record);
    }
    Ok(records)
}
pub fn merge(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, false, false, Shape::Snp)
}
pub fn merge_distinct(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, true, false, Shape::Snp)
}
pub fn merge_many(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, true, true, Shape::Snp)
}
pub fn merge_insertion(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, false, false, Shape::Insertion)
}
pub fn merge_deletion(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, false, false, Shape::Deletion)
}
pub fn merge_overlap(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_mode(reference, a, b, false, false, Shape::DeletionSnp)
}
/// Explicit checked Rust deletion and independent interior-SNP producers.
pub fn merge_rust_deletion_overlap(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_inputs_profile(reference, &[a, b], false, false, Shape::DeletionSnp, true)
}
/// Exactly one covered reference track in addition to the checked overlap pair.
pub fn merge_rust_deletion_overlap_three(reference: &str, sources: [&str; 3]) -> Result<String> {
    merge_inputs_profile(reference, &sources, false, false, Shape::DeletionSnp, true)
}
fn merge_mode(
    reference: &str,
    a: &str,
    b: &str,
    distinct: bool,
    many: bool,
    shape: Shape,
) -> Result<String> {
    merge_inputs(reference, &[a, b], distinct, many, shape)
}
/// Two separated SNP sites with independently validated single-event producers.
/// Multiple same-ALT producers are restricted to six/twelve-source plain cohorts.
pub fn merge_remote_reference_cohort(reference: &str, sources: &[&str]) -> Result<String> {
    merge_inputs_profile(
        reference,
        sources,
        false,
        false,
        Shape::RemoteReferenceSnp,
        true,
    )
}
/// Three samples, one shared biallelic SNP, at least one entirely reference-only track.
pub fn merge_three(reference: &str, sources: [&str; 3]) -> Result<String> {
    merge_inputs(reference, &sources, false, false, Shape::Snp)
}
/// Separate four/five-sample single-SNP profile; existing two/three wrappers stay fixed.
pub fn merge_cohort(reference: &str, sources: &[&str]) -> Result<String> {
    if !(4..=5).contains(&sources.len()) {
        return Err("cohort requires four or five samples".into());
    }
    merge_inputs(reference, sources, false, false, Shape::Snp)
}
/// Separate three-to-five-sample, exactly three separated SNP profile.
pub fn merge_cohort_many(reference: &str, sources: &[&str]) -> Result<String> {
    if !(3..=5).contains(&sources.len()) {
        return Err("multi-site cohort requires three to five samples".into());
    }
    merge_inputs(reference, sources, false, true, Shape::Snp)
}
/// Three-to-five sources, one SNP, exactly two distinct-ALT heterozygous contributors.
pub fn merge_cohort_distinct(reference: &str, sources: &[&str]) -> Result<String> {
    if !(3..=5).contains(&sources.len()) {
        return Err("distinct cohort requires three to five samples".into());
    }
    merge_inputs(reference, sources, true, false, Shape::Snp)
}
/// Explicit mixed one-to-five-site cohort profile; at most two source ALTs per site.
pub fn merge_cohort_mixed(reference: &str, sources: &[&str]) -> Result<String> {
    if !(3..=5).contains(&sources.len()) {
        return Err("mixed cohort requires three to five samples".into());
    }
    merge_inputs(reference, sources, true, true, Shape::Snp)
}
fn merge_inputs(
    reference: &str,
    sources: &[&str],
    distinct: bool,
    many: bool,
    shape: Shape,
) -> Result<String> {
    merge_inputs_profile(reference, sources, distinct, many, shape, false)
}
#[allow(dead_code)]
pub fn merge_rust_cohort(reference: &str, sources: &[&str]) -> Result<String> {
    if !(3..=5).contains(&sources.len()) {
        return Err("Rust cohort requires three to five samples".into());
    }
    merge_inputs_profile(reference, sources, false, false, Shape::Snp, true)
}
/// Explicit pair of truthful Rust SNP and pure-reference producers.
/// Validate a single saved Rust producer without merging or invoking a caller.
#[allow(dead_code)]
pub fn validate_rust_producer(reference: &str, text: &str) -> Result<()> {
    if reference.len() > 8192
        || text.len() > 1 << 20
        || text.lines().any(|l| l.len() > 65536 || l.contains('\r'))
    {
        return Err("producer byte/line budget".into());
    }
    let (header, sequence) = reference.split_once('\n').ok_or("FASTA header")?;
    let contig = header
        .strip_prefix('>')
        .and_then(|h| h.split_whitespace().next())
        .ok_or("FASTA name")?;
    if contig.is_empty()
        || contig.len() > 100
        || !contig
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err("reference identifier".into());
    }
    let bases: Vec<_> = sequence.lines().flat_map(str::bytes).collect();
    if bases.is_empty() || bases.len() > 2000 || !bases.iter().all(|b| b"ACGT".contains(b)) {
        return Err("bounded producer reference".into());
    }
    let h = rust_schema::validate(text, contig, bases.len())?;
    if h.records.len() > 4096 {
        return Err("producer record budget".into());
    }
    let records = decode(
        &h,
        contig,
        bases.len(),
        &mut |p| {
            bases
                .get(p as usize - 1)
                .copied()
                .ok_or_else(|| "reference position".into())
        },
        Shape::Snp,
        true,
        false,
    )?;
    let n = records
        .iter()
        .filter(|r| matches!(r, Record::Snp(_)))
        .count();
    if n != usize::from(rust_schema::is_snp(&h)) {
        return Err("Rust producer kind disagrees with records".into());
    }
    Ok(())
}
pub fn merge_separated_pair(reference: &str, a: &str, b: &str) -> Result<String> {
    let sources = [a, b];
    if sources
        .iter()
        .filter(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-separated-snps-development")
        })
        .count()
        != 1
        || sources
            .iter()
            .filter(|s| {
                s.lines()
                    .any(|l| l == "##source=gatk-rust-reference-only-development")
            })
            .count()
            != 1
    {
        return Err("one separated producer and one reference producer required".into());
    }
    let (defline, seq) = reference.split_once('\n').ok_or("FASTA header")?;
    let name = defline
        .strip_prefix('>')
        .and_then(|s| s.split_whitespace().next())
        .ok_or("FASTA name")?;
    merge_inputs_profile(
        &format!(">{name}\n{seq}"),
        &sources,
        false,
        false,
        Shape::SeparatedSnp,
        true,
    )
}
pub fn merge_shared_pair(reference: &str, a: &str, b: &str) -> Result<String> {
    let sources = [a, b];
    if sources
        .iter()
        .filter(|s| {
            s.lines()
                .any(|l| l == "##source=gatk-rust-joint-snps-diagnostic-v1")
        })
        .count()
        != 1
        || sources
            .iter()
            .filter(|s| {
                s.lines()
                    .any(|l| l == "##source=gatk-rust-reference-only-development")
            })
            .count()
            != 1
    {
        return Err("one shared producer and one reference producer required".into());
    }
    let (defline, seq) = reference.split_once('\n').ok_or("FASTA header")?;
    let name = defline
        .strip_prefix('>')
        .and_then(|s| s.split_whitespace().next())
        .ok_or("FASTA name")?;
    merge_inputs_profile(
        &format!(">{name}\n{seq}"),
        &sources,
        false,
        false,
        Shape::SharedSnp,
        true,
    )
}
pub fn merge_rust_pair(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_rust_pair_profile(reference, a, b, Shape::Snp)
}
pub fn merge_paired_snp_pair(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_rust_pair_profile(reference, a, b, Shape::PairedSnp)
}
pub fn merge_overlapping_snp_pair(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_rust_pair_profile(reference, a, b, Shape::OverlappingSnp)
}
pub fn merge_overlapping_snp_three(reference: &str, sources: [&str; 3]) -> Result<String> {
    merge_overlapping_snp_cohort(reference, &sources)
}
pub fn merge_overlapping_snp_cohort(reference: &str, sources: &[&str]) -> Result<String> {
    if !matches!(sources.len(), 3 | 5) {
        return Err("bounded overlap cohort size".into());
    }
    let has = |text: &&str, source: &str| text.lines().any(|l| l == source);
    if sources
        .iter()
        .filter(|s| {
            has(
                s,
                "##source=gatk-rust-overlapping-paired-snp-development-v1",
            )
        })
        .count()
        != 1
        || sources
            .iter()
            .filter(|s| has(s, "##source=gatk-rust-reference-only-development"))
            .count()
            != sources.len() - 1
    {
        return Err("one overlapping SNP and two reference producers required".into());
    }
    merge_inputs_profile(
        reference,
        sources,
        false,
        false,
        Shape::OverlappingSnp,
        true,
    )
}
fn merge_rust_pair_profile(reference: &str, a: &str, b: &str, shape: Shape) -> Result<String> {
    let sources = [a, b];
    let snp_source = if shape == Shape::OverlappingSnp {
        "##source=gatk-rust-overlapping-paired-snp-development-v1"
    } else if shape == Shape::PairedSnp {
        "##source=gatk-rust-nonoverlapping-paired-snp-development-v1"
    } else {
        "##source=gatk-rust-isolated-snp-development"
    };
    let reference_source = "##source=gatk-rust-reference-only-development";
    if sources
        .iter()
        .filter(|s| s.lines().any(|l| l == snp_source))
        .count()
        != 1
        || sources
            .iter()
            .filter(|s| s.lines().any(|l| l == reference_source))
            .count()
            != 1
    {
        return Err("Rust pair requires one SNP producer and one reference producer".into());
    }
    let events: Vec<_> = sources
        .iter()
        .flat_map(|s| s.lines())
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(4) != Some("<NON_REF>"))
        .collect();
    if events.len() != 1
        || events[0]
            .split('\t')
            .nth(9)
            .and_then(|s| s.split(':').next())
            != Some("0/1")
    {
        return Err("Rust pair requires exactly one heterozygous SNP".into());
    }
    // FASTA descriptions are not part of the sequence identifier. Parse them only
    // for this explicit profile; retain all bases and the existing reference checks.
    let (defline, sequence) = reference.split_once('\n').ok_or("FASTA header")?;
    let name = defline
        .strip_prefix('>')
        .ok_or("FASTA header")?
        .split_whitespace()
        .next()
        .ok_or("FASTA name")?;
    let parsed_reference = format!(">{name}\n{sequence}");
    merge_inputs_profile(&parsed_reference, &sources, false, false, shape, true)
}
fn merge_inputs_profile(
    reference: &str,
    sources: &[&str],
    distinct: bool,
    many: bool,
    shape: Shape,
    rust: bool,
) -> Result<String> {
    merge_profile(reference, sources, distinct, many, shape, rust, false)
}
/// Already validated indexed-reference bytes, original region producer only.
#[allow(dead_code)]
pub fn merge_region(reference: &str, a: &str, b: &str) -> Result<String> {
    merge_profile(reference, &[a, b], false, false, Shape::Snp, false, true)
}
#[allow(clippy::too_many_arguments)]
fn merge_profile(
    reference: &str,
    sources: &[&str],
    distinct: bool,
    many: bool,
    shape: Shape,
    rust: bool,
    region: bool,
) -> Result<String> {
    let (name, sequence) = reference.split_once('\n').ok_or("FASTA header")?;
    let contig = name.strip_prefix('>').ok_or("FASTA name")?;
    if contig.is_empty()
        || contig.len() > 100
        || !contig
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_.-".contains(&c))
    {
        return Err("reference identifier".into());
    }
    let bases: Vec<_> = sequence.lines().flat_map(str::bytes).collect();
    if bases.is_empty()
        || bases.len() > if rust { 2000 } else { 4096 }
        || !bases.iter().all(|c| b"ACGT".contains(c))
    {
        return Err("bounded ACGT reference".into());
    }
    merge_access(
        contig,
        bases.len(),
        &mut |position| {
            bases
                .get(position as usize - 1)
                .copied()
                .ok_or_else(|| "reference position".into())
        },
        sources,
        distinct,
        many,
        shape,
        rust,
        region,
    )
}
/// Internal same-process region requests; no batch CLI or enlarged contract.
#[allow(dead_code)]
pub fn merge_region_session(
    session: &mut gatk_rust::reference_session::Session,
    a: &str,
    b: &str,
) -> Result<String> {
    if session.audited_bytes() > 1 << 20 {
        return Err("indexed reference file budget: 1 MiB".into());
    }
    session.request(|view| {
        let contigs = view.contigs();
        if contigs.len() != 1 || contigs[0].1 > 4096 || !view.all_acgt() {
            return Err("region requires one ACGT contig <=4096".into());
        }
        let (name, length) = (contigs[0].0.to_owned(), contigs[0].1);
        merge_region_indexed(
            &name,
            length,
            &mut |position| Ok(view.fetch(0, position, position)?[0]),
            a,
            b,
        )
    })
}
/// Original region profile only. Caller must fully audit FASTA/FAI/dictionary/M5
/// and ACGT content before supplying this absolute-coordinate accessor.
#[allow(dead_code)]
pub fn merge_region_indexed(
    contig: &str,
    length: u64,
    base: &mut dyn FnMut(u64) -> Result<u8>,
    a: &str,
    b: &str,
) -> Result<String> {
    if length == 0 || length > 4096 {
        return Err("region reference limit 4096".into());
    }
    merge_access(
        contig,
        length as usize,
        base,
        &[a, b],
        false,
        false,
        Shape::Snp,
        false,
        true,
    )
}
#[allow(clippy::too_many_arguments)]
fn merge_access(
    contig: &str,
    length: usize,
    base: &mut dyn FnMut(u64) -> Result<u8>,
    sources: &[&str],
    distinct: bool,
    many: bool,
    shape: Shape,
    rust: bool,
    region: bool,
) -> Result<String> {
    let remote = shape == Shape::RemoteReferenceSnp;
    let shared = shape == Shape::SharedSnp;
    let separated = shape == Shape::SeparatedSnp;
    let paired = matches!(shape, Shape::PairedSnp | Shape::OverlappingSnp);
    let cohort = (3..=5).contains(&sources.len());
    if !(sources.len() == 2
        || (sources.len() == 3 && rust && shape == Shape::DeletionSnp)
        || (cohort && shape == Shape::Snp)
        || ((3..=12).contains(&sources.len()) && rust && remote)
        || (matches!(sources.len(), 3 | 5) && rust && shape == Shape::OverlappingSnp))
    {
        return Err("unsupported source count/profile".into());
    }
    let insertion = shape == Shape::Insertion;
    let deletion = shape == Shape::Deletion;
    let overlap = shape == Shape::DeletionSnp;
    if contig.is_empty()
        || contig.len() > 100
        || !contig
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_.-".contains(&c))
    {
        return Err("reference identifier".into());
    }
    let mut headers = sources
        .iter()
        .map(|s| {
            if rust {
                if overlap {
                    rust_schema::validate_deletion_overlap(s, contig, length)
                } else if remote {
                    rust_schema::validate_remote_reference(s, contig, length)
                } else if shape == Shape::OverlappingSnp {
                    rust_schema::validate_overlapping(s, contig, length)
                } else if paired {
                    rust_schema::validate_paired(s, contig, length)
                } else if separated {
                    rust_schema::validate_separated(s, contig, length)
                } else if shared {
                    rust_schema::validate_shared(s, contig, length)
                } else {
                    rust_schema::validate(s, contig, length)
                }
            } else if region {
                schema::validate_region(s, contig, length)
            } else {
                schema::validate(s, contig, length)
            }
        })
        .collect::<std::result::Result<Vec<_>, _>>()?;
    if rust
        && overlap
        && (headers
            .iter()
            .filter(|h| rust_schema::is_deletion(h))
            .count()
            != 1
            || headers.iter().filter(|h| rust_schema::is_snp(h)).count() != 1)
    {
        return Err("one Rust deletion and one isolated SNP producer required".into());
    }
    let max_producers = if remote && matches!(sources.len(), 6 | 12) {
        sources.len() - 1
    } else {
        2
    };
    if rust
        && !(1..=max_producers).contains(&headers.iter().filter(|h| rust_schema::is_snp(h)).count())
    {
        return Err(
            "Rust profile requires one or two SNP producers and remaining reference producers"
                .into(),
        );
    }
    let input_samples: Vec<_> = headers.iter().map(|h| h.sample).collect();
    let first_input_sample = headers[0].sample;
    headers.sort_by_key(|h| h.sample);
    if headers.windows(2).any(|w| w[0].sample == w[1].sample) {
        return Err("duplicate samples".into());
    }
    let tracks = headers
        .iter()
        .map(|h| {
            let native_reference_tail = !rust
                && sources.len() == 2
                && shape == Shape::Snp
                && h.records
                    .iter()
                    .all(|line| line.split('\t').nth(4) == Some("<NON_REF>"));
            let decoded = decode(h, contig, length, base, shape, rust, native_reference_tail)?;
            if rust && overlap && decoded.iter().any(|r| matches!(r, Record::Snp(s) if (s.reference.len()==2) != rust_schema::is_deletion(h))) {
                return Err("Rust overlap producer disagrees with event kind".into());
            }
            Ok(decoded)
        })
        .collect::<Result<Vec<_>>>()?;
    if !rust {
        for block in tracks.iter().flatten().filter_map(|r| match r {
            Record::Ref(b) if b.min_dp > 0 && b.gq == 0 => Some(b),
            _ => None,
        }) {
            if tracks
                .iter()
                .flatten()
                .any(|r| matches!(r, Record::Snp(s) if block.start <= s.pos && s.pos <= block.end))
            {
                return Err("native flat positive-depth block overlaps variant evidence".into());
            }
        }
    }
    if rust {
        for (h, t) in headers.iter().zip(&tracks) {
            let n = t.iter().filter(|r| matches!(r, Record::Snp(_))).count();
            if n != if rust_schema::is_shared(h) || rust_schema::is_separated(h) {
                2
            } else {
                usize::from(rust_schema::is_snp(h) || (overlap && rust_schema::is_deletion(h)))
            } {
                return Err("Rust producer kind disagrees with records".into());
            }
        }
    }
    if tracks.iter().any(Vec::is_empty) {
        return Err("empty producer track".into());
    }
    if !region
        && tracks.iter().any(|t| {
            t[0].start() != tracks[0][0].start()
                || t.last().unwrap().end() != tracks[0].last().unwrap().end()
        })
    {
        return Err("equal producer interval required".into());
    }
    if region {
        let windows = headers
            .iter()
            .map(|h| {
                let l = h
                    .raw
                    .iter()
                    .find(|l| l.starts_with("##bcftools_viewCommand="))
                    .ok_or("region command")?;
                schema::region_metadata::command(l, contig, length as u64)
            })
            .collect::<Result<Vec<_>>>()?;
        if windows.len() != 2 || windows[0] != windows[1] {
            return Err("same single region required".into());
        }
        let (start, stop) = windows[0];
        let variant_track = tracks
            .iter()
            .find(|t| t.iter().any(|r| matches!(r, Record::Snp(_))))
            .ok_or("SNP track")?;
        let reference_track = tracks
            .iter()
            .find(|t| t.iter().all(|r| matches!(r, Record::Ref(_))))
            .ok_or("reference track")?;
        if variant_track.len() != 3
            || reference_track.len() != 1
            || !matches!(variant_track[1], Record::Snp(_))
            || !(variant_track[0].start() as u64 <= start && start <= variant_track[0].end() as u64)
            || !(variant_track[2].start() as u64 <= stop && stop <= variant_track[2].end() as u64)
            || (variant_track[1].start() as u64) < start
            || (variant_track[1].end() as u64) > stop
            || reference_track[0].start() >= variant_track[0].start()
            || reference_track[0].end() <= variant_track[2].end()
            || tracks
                .iter()
                .flatten()
                .any(|r| matches!(r,Record::Ref(b) if b.min_dp==0 || b.gq==0))
        {
            return Err("unsupported region coverage/evidence shape".into());
        }
    }
    let snps: Vec<_> = tracks
        .iter()
        .flatten()
        .filter_map(|r| match r {
            Record::Snp(s) => Some(s),
            _ => None,
        })
        .collect();
    if separated
        && (snps.len() != 2
            || headers
                .iter()
                .filter(|h| rust_schema::is_separated(h))
                .count()
                != 1
            || snps.iter().any(|s| s.phase.is_some())
            || snps[0].pos.abs_diff(snps[1].pos) < 250)
    {
        return Err("exactly two separated unphased SNPs on one producer required".into());
    }
    if separated || paired {
        if snps.iter().any(|s| !tracks.iter().any(|t| {
            t.iter().all(|r| matches!(r, Record::Ref(_))) && t.iter().any(|r| {
                matches!(r, Record::Ref(b) if b.start <= s.pos && s.pos <= b.end && b.min_dp > 0 && b.gq > 0)
            })
        })) {
            return Err("separated profile requires covered reference at both SNPs".into());
        }
        if matches!(sources.len(), 3 | 5) && snps.len() != 1 {
            return Err("three-sample overlapping profile requires one SNP".into());
        }
    }
    let shared_phased = shared && snps.iter().any(|s| s.phase.is_some());
    if shared {
        if snps.len() != 2 || headers.iter().filter(|h| rust_schema::is_shared(h)).count() != 1 {
            return Err("exactly two SNPs on one shared track required".into());
        }
        let first = snps[0];
        let pid = format!("{}_{}_{}", first.pos, first.reference, first.alt);
        for s in &snps {
            if !shared_phased {
                continue;
            }
            let p = s
                .phase
                .as_ref()
                .ok_or("mixed phased/unphased shared sites")?;
            if p.ps != first.pos || p.pid != pid || (s.pos == first.pos && p.pgt != "0|1") {
                return Err("inconsistent shared phase anchor or orientation".into());
            }
        }
    }
    if overlap {
        if tracks.iter().any(|t| {
            let count = t.iter().filter(|r| matches!(r, Record::Snp(_))).count();
            count != 1 && !(rust && sources.len() == 3 && count == 0)
        }) {
            return Err("one event per sample required for overlap".into());
        }
        let dels: Vec<_> = snps.iter().filter(|s| s.reference.len() == 2).collect();
        let subs: Vec<_> = snps.iter().filter(|s| s.reference.len() == 1).collect();
        if dels.len() != 1 || subs.len() != 1 || subs[0].pos != dels[0].pos + 1 {
            return Err("one deletion covering the other sample SNP required".into());
        }
        if rust && sources.len() == 3 {
            let refs: Vec<_> = tracks
                .iter()
                .filter(|t| t.iter().all(|r| matches!(r, Record::Ref(_))))
                .collect();
            if refs.len() != 1 {
                return Err("one overlap reference track required".into());
            }
            for (site, pos) in [dels[0].pos, subs[0].pos].iter().enumerate() {
                let valid = refs[0].iter().any(|r| {
                    matches!(r, Record::Ref(b)
                    if b.start <= *pos && *pos <= b.end &&
                    ((b.min_dp > 0 && b.gq > 0) ||
                     (site == 0 && b.dp == 0 && b.min_dp == 0 && b.gq == 0 && b.pl == [0;3])))
                });
                if !valid {
                    return Err("overlap reference requires covered interior and covered or canonical zero anchor".into());
                }
            }
        }
    }
    let mut sites = BTreeMap::new();
    for snp in snps {
        if let Some(alt) = sites.insert(snp.pos, snp.alt.as_str())
            && alt != snp.alt
            && !distinct
        {
            return Err("different ALT at shared SNP unsupported".into());
        }
    }
    let positions: Vec<_> = sites.keys().copied().collect();
    if positions.is_empty()
        || positions.len() > if many { 5 } else { 2 }
        || (!overlap && !shared && positions.windows(2).any(|p| p[1] - p[0] < 250))
    {
        return Err(if many {
            "one to five separated SNP sites required (minimum distance 250)"
        } else {
            "one or two separated SNP sites required (minimum distance 250)"
        }
        .into());
    }
    if insertion && positions.len() != 1 {
        return Err("exactly one isolated insertion required".into());
    }
    if deletion && positions.len() != 1 {
        return Err("exactly one isolated deletion required".into());
    }
    if cohort
        && !overlap
        && !remote
        && !many
        && (positions.len() != 1
            || tracks
                .iter()
                .filter(|t| t.iter().any(|r| matches!(r, Record::Snp(_))))
                .count()
                > 2
            || !tracks
                .iter()
                .any(|t| t.iter().all(|r| matches!(r, Record::Ref(_)))))
    {
        return Err(
            "small cohort requires one SNP, at most two contributors and a reference-only sample"
                .into(),
        );
    }
    if cohort && many {
        if !distinct && positions.len() != 3 {
            return Err("multi-site cohort requires exactly three separated SNPs".into());
        }
        for pos in &positions {
            let contributors = tracks
                .iter()
                .filter(|t| {
                    t.iter()
                        .any(|r| matches!(r, Record::Snp(s) if s.pos == *pos))
                })
                .count();
            if !(1..=2).contains(&contributors) {
                return Err("each cohort site requires one or two contributors".into());
            }
        }
    }
    let remote_multi = remote
        && tracks
            .iter()
            .flatten()
            .filter(|r| matches!(r, Record::Snp(_)))
            .count()
            > 2;
    if remote {
        let producers = headers
            .iter()
            .filter(|h| rust_schema::is_remote_reference(h))
            .count();
        if positions.len() != 2
            || producers < 2
            || (remote_multi && !matches!(sources.len(), 6 | 12))
            || tracks
                .iter()
                .filter(|t| t.iter().all(|r| matches!(r, Record::Ref(_))))
                .count()
                != sources.len() - producers
            || producers == sources.len()
            || tracks.iter().zip(&headers).any(|(t, h)| {
                t.iter().filter(|r| matches!(r, Record::Snp(_))).count()
                    != usize::from(rust_schema::is_remote_reference(h))
            })
        {
            return Err(
                "remote cohort requires checked single-SNP producers and reference tracks".into(),
            );
        }
        let mut uncovered_tracks = BTreeSet::new();
        for pos in &positions {
            let mut contributing = 0;
            let mut covered_reference = 0;
            for (track_index, track) in tracks.iter().enumerate() {
                match track
                    .iter()
                    .find(|r| r.start() <= *pos && r.end() >= *pos)
                    .ok_or("site coverage missing")?
                {
                    Record::Snp(s) => {
                        if s.phase.is_some() {
                            return Err("remote SNP phase unsupported".into());
                        }
                        contributing += 1;
                    }
                    Record::Ref(b) => {
                        if b.min_dp == 0 {
                            if b.dp != 0 {
                                return Err("canonical zero-depth site required".into());
                            }
                            if track.iter().any(|r| matches!(r, Record::Snp(_))) {
                                return Err(
                                    "SNP producer must cover other SNP with reference evidence"
                                        .into(),
                                );
                            }
                            if !uncovered_tracks.insert(track_index) {
                                return Err(
                                    "reference track uncovered at both SNPs unsupported".into()
                                );
                            }
                        } else {
                            if b.gq == 0 {
                                return Err("positive-depth flat reference unsupported".into());
                            }
                            covered_reference += 1;
                        }
                    }
                }
            }
            if contributing == 0 || (!remote_multi && contributing != 1) || covered_reference == 0 {
                return Err(
                    "remote SNP requires supported contributors and covered reference".into(),
                );
            }
        }
        if uncovered_tracks.is_empty() {
            return Err("remote cohort requires canonical uncovered reference evidence".into());
        }
    }
    let mut distinct_orders = BTreeMap::new();
    if distinct {
        let variants: Vec<_> = tracks
            .iter()
            .flat_map(|t| t.iter())
            .filter_map(|r| {
                if let Record::Snp(s) = r {
                    Some(s)
                } else {
                    None
                }
            })
            .collect();
        if !many
            && (positions.len() != 1 || variants.len() != 2 || variants[0].alt == variants[1].alt)
        {
            return Err("distinct mode requires one shared site and two different SNP ALTs".into());
        }
        let mut arrival: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
        if cohort {
            // Preserve equal-start Java queue behavior; do not sort ties by sample or ALT.
            let input_order: Vec<_> = input_samples
                .iter()
                .map(|name| headers.iter().position(|h| &h.sample == name).unwrap())
                .collect();
            let starts: Vec<Vec<_>> = tracks
                .iter()
                .map(|t| t.iter().map(Record::start).collect())
                .collect();
            for (track, record) in cohort_order::cohort_arrival(&starts, &input_order) {
                if let Record::Snp(s) = &tracks[track][record] {
                    arrival.entry(s.pos).or_default().push(s.alt.as_bytes()[0]);
                }
            }
        } else {
            // Two-source HTSJDK priority queue: after polling, equal starts keep the other source first.
            let mut cursors = [0_usize; 2];
            let mut next = usize::from(headers[1].sample == first_input_sample);
            while cursors[0] < tracks[0].len() || cursors[1] < tracks[1].len() {
                let other = 1 - next;
                if cursors[next] >= tracks[next].len()
                    || (cursors[other] < tracks[other].len()
                        && tracks[other][cursors[other]].start()
                            < tracks[next][cursors[next]].start())
                {
                    next = other;
                }
                let chosen = next;
                let r = &tracks[chosen][cursors[chosen]];
                if let Record::Snp(s) = r {
                    arrival.entry(s.pos).or_default().push(s.alt.as_bytes()[0]);
                }
                cursors[chosen] += 1;
                let other = 1 - chosen;
                next = if cursors[other] < tracks[other].len()
                    && (cursors[chosen] >= tracks[chosen].len()
                        || tracks[other][cursors[other]].start()
                            <= tracks[chosen][cursors[chosen]].start())
                {
                    other
                } else {
                    chosen
                };
            }
        }
        // CombineGVCFs closes pending contexts in reverse arrival order.
        for (pos, alts) in arrival {
            if alts.len() == 2 && alts[0] != alts[1] {
                distinct_orders.insert(pos, [alts[1], alts[0]]);
            }
        }
    }
    let mut output = String::new();
    let metadata = if rust {
        headers.iter().find(|h| rust_schema::is_snp(h)).unwrap()
    } else {
        &headers[0]
    };
    for line in &metadata.raw {
        if line.starts_with("##")
            && !line.starts_with("##GATKCommandLine=")
            && !(rust && line.starts_with("##source="))
        {
            output.push_str(line);
            output.push('\n');
        }
    }
    for h in headers.iter().filter(|_| !rust) {
        let original = h
            .raw
            .iter()
            .find(|l| l.starts_with("##GATKCommandLine="))
            .unwrap();
        output.push_str(&original.replacen(
            "ID=HaplotypeCaller,",
            &format!("ID=HaplotypeCaller_{},", h.sample),
            1,
        ));
        output.push('\n');
    }
    output.push_str(if rust && overlap {
        "##source=gatk-rust-native-combine-deletion-overlap-dev-v1\n"
    } else if remote_multi {
        "##source=gatk-rust-native-combine-remote-multicontributor-dev-v1\n"
    } else if remote {
        "##source=gatk-rust-native-combine-remote-reference-dev-v1\n"
    } else if shape == Shape::OverlappingSnp {
        "##source=gatk-rust-native-combine-overlapping-snp-dev-v1\n"
    } else if paired {
        "##source=gatk-rust-native-combine-paired-snp-dev-v1\n"
    } else if separated {
        "##source=gatk-rust-native-combine-separated-dev\n"
    } else if shared {
        "##source=gatk-rust-native-combine-shared-dev\n"
    } else {
        "##source=gatk-rust-native-combine-dev\n"
    });
    output.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        headers
            .iter()
            .map(|h| h.sample)
            .collect::<Vec<_>>()
            .join("\t")
    ));
    let boundaries: BTreeSet<_> = tracks
        .iter()
        .flatten()
        .flat_map(|r| {
            let mut points = vec![r.start(), r.end() + 1];
            if r.end() > r.start() && matches!(r, Record::Snp(_)) {
                points.push(r.start() + 1);
            }
            points
        })
        .collect();
    let bounds: Vec<_> = boundaries.into_iter().collect();
    for w in bounds.windows(2) {
        let (pos, end) = (w[0], w[1] - 1);
        let mut distinct_order = distinct_orders.get(&pos).copied();
        let active_options: Vec<_> = tracks
            .iter()
            .map(|t| t.iter().find(|r| r.start() <= pos && r.end() >= end))
            .collect();
        if !region && active_options.iter().any(Option::is_none) {
            return Err("coverage gap".into());
        }
        let active: Vec<_> = active_options.iter().filter_map(|r| *r).collect();
        let active_variants: Vec<_> = active
            .iter()
            .filter_map(|r| {
                if let Record::Snp(s) = r {
                    Some(s)
                } else {
                    None
                }
            })
            .collect();
        let snp = active_variants
            .iter()
            .find(|s| s.pos == pos)
            .or_else(|| active_variants.first())
            .copied();
        if overlap && active_variants.len() == 2 {
            let concrete = active_variants
                .iter()
                .find(|s| s.pos == pos)
                .ok_or("missing SNP at overlap")?;
            distinct_order = Some([concrete.alt.as_bytes()[0], b'*']);
        }
        let all_snp = active.iter().all(|r| matches!(r, Record::Snp(_)));
        let mut values = Vec::new();
        for r in &active_options {
            let Some(r) = r else {
                values.push("./.".to_string());
                continue;
            };
            values.push(match r {
                Record::Ref(b) => {
                    let p = b.pl;
                    if distinct_order.is_some() {
                        format!(
                            "./.:.:{}:{}:{}:{},{},{},{},{},{},{},{},{},{}",
                            b.dp,
                            b.gq,
                            b.min_dp,
                            p[0],
                            p[1],
                            p[2],
                            p[1],
                            p[2],
                            p[2],
                            p[1],
                            p[2],
                            p[2],
                            p[2]
                        )
                    } else if shared_phased && snp.is_some() {
                        format!(
                            "./.:.:{}:{}:{}:.:.:{},{},{},{},{},{}",
                            b.dp, b.gq, b.min_dp, p[0], p[1], p[2], p[1], p[2], p[2]
                        )
                    } else if snp.is_some() {
                        format!(
                            "./.:.:{}:{}:{}:{},{},{},{},{},{}",
                            b.dp, b.gq, b.min_dp, p[0], p[1], p[2], p[1], p[2], p[2]
                        )
                    } else {
                        format!(
                            "./.:{}:{}:{}:{},{},{}",
                            b.dp, b.gq, b.min_dp, p[0], p[1], p[2]
                        )
                    }
                }
                Record::Snp(s) => {
                    let (ad, pl) = if let Some(order) = distinct_order {
                        let ad = vector(&s.ad, 3)?.try_into().map_err(|_| "AD cardinality")?;
                        let pl = vector(&s.pl, 6)?.try_into().map_err(|_| "PL cardinality")?;
                        let (ad, pl) = if overlap {
                            allele_remap::remap_with_star(
                                if s.pos < pos {
                                    b'*'
                                } else {
                                    s.alt.as_bytes()[0]
                                },
                                order,
                                ad,
                                pl,
                            )?
                        } else {
                            allele_remap::remap(s.alt.as_bytes()[0], order, ad, pl)?
                        };
                        (
                            ad.iter().map(u32::to_string).collect::<Vec<_>>().join(","),
                            pl.iter().map(u32::to_string).collect::<Vec<_>>().join(","),
                        )
                    } else {
                        (s.ad.clone(), s.pl.clone())
                    };
                    if let Some(phase) = &s.phase {
                        format!(
                            ".|.:{}:{}:{}:.:{}:{}:{}:{}:{}",
                            ad, s.dp, s.gq, phase.pgt, phase.pid, pl, phase.ps, s.sb
                        )
                    } else if all_snp {
                        format!("./.:{}:{}:{}:{}:{}", ad, s.dp, s.gq, pl, s.sb)
                    } else {
                        format!("./.:{}:{}:{}:.:{}:{}", ad, s.dp, s.gq, pl, s.sb)
                    }
                }
            });
        }
        let (alt, info, fmt) = if let Some(s) = snp {
            let contributors: Vec<_> = active
                .iter()
                .filter_map(|r| match r {
                    Record::Snp(s) if s.pos == pos => Some(s),
                    _ => None,
                })
                .collect();
            let mut info: BTreeMap<String, String> = BTreeMap::new();
            for key in ["BaseQRankSum", "ExcessHet", "MQRankSum", "ReadPosRankSum"] {
                let values: Vec<f64> = contributors
                    .iter()
                    .filter_map(|s| s.info.get(key))
                    .map(|v| v.parse())
                    .collect::<std::result::Result<_, _>>()?;
                if !values.is_empty() {
                    info.insert(
                        key.into(),
                        gatk_rust::bounded_annotations::merged_median(&values)?,
                    );
                }
            }
            let mut raw = [0_u32; 2];
            for contributor in &contributors {
                let v = vector(&contributor.info["RAW_MQandDP"], 2)?;
                for i in 0..2 {
                    raw[i] = raw[i].checked_add(v[i]).ok_or("raw MQ sum overflow")?;
                }
            }
            info.insert("RAW_MQandDP".into(), format!("{},{}", raw[0], raw[1]));
            let depth: u32 = active
                .iter()
                .map(|r| match r {
                    Record::Ref(b) => b.min_dp,
                    Record::Snp(s) => s.dp,
                })
                .sum();
            info.insert("DP".into(), depth.to_string());
            if contributors.is_empty() {
                info.retain(|k, _| k == "DP");
            }
            (
                if pos > s.pos {
                    "*,<NON_REF>".into()
                } else if let Some(order) = distinct_order {
                    format!("{},{},<NON_REF>", order[0] as char, order[1] as char)
                } else {
                    format!("{},<NON_REF>", s.alt)
                },
                info.iter()
                    .map(|(k, v)| format!("{k}={v}"))
                    .collect::<Vec<_>>()
                    .join(";"),
                if shared_phased {
                    "GT:AD:DP:GQ:MIN_DP:PGT:PID:PL:PS:SB"
                } else if all_snp {
                    "GT:AD:DP:GQ:PL:SB"
                } else {
                    "GT:AD:DP:GQ:MIN_DP:PL:SB"
                },
            )
        } else {
            (
                "<NON_REF>".into(),
                if pos == end {
                    ".".into()
                } else {
                    format!("END={end}")
                },
                "GT:DP:GQ:MIN_DP:PL",
            )
        };
        output.push_str(&format!(
            "{contig}\t{pos}\t.\t{}\t{alt}\t.\t.\t{info}\t{fmt}\t{}\n",
            if let Some(s) = snp.filter(|s| s.pos == pos) {
                s.reference.clone()
            } else {
                {
                    let value = base(u64::from(pos))?;
                    if !b"ACGT".contains(&value) {
                        return Err("non-ACGT output REF".into());
                    }
                    (value as char).to_string()
                }
            },
            values.join("\t")
        ));
    }
    Ok(output)
}
pub fn run_mode(distinct: bool) -> Result<()> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    let [r, a, b, o] = args.as_slice() else {
        return Err("usage: native_combine_gvcfs_dev REF.fa A.g.vcf B.g.vcf NEW.g.vcf".into());
    };
    let dest = Path::new(o);
    let name = dest
        .file_name()
        .and_then(|s| s.to_str())
        .ok_or("output name")?;
    if name
        .strip_suffix(".g.vcf")
        .is_none_or(|s| s.trim().is_empty())
    {
        return Err("plain new .g.vcf required".into());
    }
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = dest.as_os_str().to_os_string();
        p.push(suffix);
        match fs::symlink_metadata(Path::new(&p)) {
            Ok(_) => return Err("existing index sidecar".into()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
    }
    let text = merge_mode(
        &bounded::read_small(Path::new(r))?,
        &bounded::read_small(Path::new(a))?,
        &bounded::read_small(Path::new(b))?,
        distinct,
        false,
        Shape::Snp,
    )?;
    write_new_file(dest, text.as_bytes())?;
    Ok(())
}
fn main() {
    if let Err(e) = run_mode(false) {
        eprintln!("native_combine_gvcfs_dev: {e}");
        std::process::exit(2);
    }
}
