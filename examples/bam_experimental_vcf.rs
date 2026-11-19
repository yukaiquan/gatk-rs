//! Experimental unpaired BAM/FASTA bridge with bounded partial-read opt-in.
#[allow(dead_code)]
#[path = "../src/bam.rs"]
mod bam;
#[allow(dead_code)]
#[path = "../src/bam_index.rs"]
mod bam_index;
#[allow(dead_code)]
#[path = "../src/interval.rs"]
mod interval;
#[allow(dead_code)]
#[path = "../src/reference.rs"]
mod reference;
use gatk_rust::{
    caller_quality::{CappingPolicy, cap_qualities},
    candidate_likelihoods::{PreparedRead, assemble_and_score},
    experimental_vcf::render_single_site_vcf,
    read_clipping::{MappedReadSlice, hard_clip_aligned_region, hard_clip_internal_indel_region},
};
use std::{collections::HashMap, fmt, fs::File, path::Path};
#[derive(Debug, PartialEq)]
struct Failure {
    #[allow(dead_code)]
    code: i32,
    message: String,
}
impl Failure {
    fn cli(s: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: s.into(),
        }
    }
    fn malformed(s: impl Into<String>) -> Self {
        Self {
            code: 3,
            message: s.into(),
        }
    }
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self { code: 2, message }
    }
}
impl From<&str> for Failure {
    fn from(s: &str) -> Self {
        s.to_owned().into()
    }
}
impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}
impl std::error::Error for Failure {}
fn bounded_file(path: &Path) -> Result<File, Box<dyn std::error::Error>> {
    let f = File::open(path)?;
    let m = f.metadata()?;
    if !m.is_file() || m.len() > 64 * 1024 * 1024 {
        return Err("input must be a regular file <=64 MiB".into());
    }
    Ok(f)
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let mut indexed = false;
    let mut partial = false;
    let mut indel = false;
    while args.len() > 6 {
        match args.pop().as_deref() {
            Some("--indexed-audit") if !indexed => indexed = true,
            Some("--partial-indel") if !indel => indel = true,
            Some("--partial-aligned") if !partial => partial = true,
            _ => return Err("unknown or duplicate option".into()),
        }
    }
    partial |= indel;
    if args.len() != 6 {
        return Err(
            "BAM FASTA CONTIG START END K [--partial-aligned|--partial-indel] [--indexed-audit] required; stdout VCF only".into(),
        );
    }
    let (start, end, k): (u32, u32, usize) = (args[3].parse()?, args[4].parse()?, args[5].parse()?);
    if start == 0 || end < start || end - start + 1 > 512 || !(2..=31).contains(&k) {
        return Err("require positive region <=512 bases and k 2..31".into());
    }
    let reference_path = Path::new(&args[1]);
    drop(bounded_file(reference_path)?);
    let mut reference = reference::Reference::open(reference_path)?;
    let mut bam = bam::Bam::new(bounded_file(Path::new(&args[0]))?)?;
    if bam.references.len() != reference.entries.len()
        || bam
            .references
            .iter()
            .zip(&reference.entries)
            .any(|(b, f)| b.name != f.name || b.length as u64 != f.length)
    {
        return Err("BAM and FASTA dictionaries must match exactly".into());
    }
    let rid = bam
        .references
        .iter()
        .position(|r| r.name == args[2])
        .ok_or("unknown contig")?;
    let length = bam.references[rid].length as u32;
    if end > length {
        return Err("region exceeds contig".into());
    }
    let bases = reference.fetch(rid, start as u64, end as u64)?;
    let mut groups = HashMap::new();
    let mut sample = None;
    for line in bam.text.lines().filter(|l| l.starts_with("@RG\t")) {
        let fields: Vec<_> = line.split('\t').collect();
        let ids: Vec<_> = fields
            .iter()
            .filter_map(|s| s.strip_prefix("ID:"))
            .collect();
        let sms: Vec<_> = fields
            .iter()
            .filter_map(|s| s.strip_prefix("SM:"))
            .collect();
        if ids.len() != 1
            || sms.len() != 1
            || ids[0].is_empty()
            || sms[0].is_empty()
            || groups
                .insert(ids[0].as_bytes().to_vec(), sms[0].to_owned())
                .is_some()
        {
            return Err("each read group needs unique ID and one sample".into());
        }
        if sample.as_ref().is_some_and(|s| s != sms[0]) {
            return Err("multiple samples unsupported".into());
        }
        sample = Some(sms[0].to_owned());
    }
    let sample = sample.ok_or("single-sample read groups required")?;
    let mut indexed_records = Vec::new();
    if indexed {
        let regions = interval::IntervalSet::new(vec![interval::Interval::parse(&format!(
            "{}:{start}-{end}",
            args[2]
        ))?])
        .resolve(
            &bam.references
                .iter()
                .map(|r| (r.name.clone(), r.length))
                .collect(),
        )?;
        let index = bam_index::BamIndex::adjacent(Path::new(&args[0]), bam.references.len())?;
        let header_end = bam.reader.virtual_position();
        let mut bytes = 0usize;
        index.visit(&mut bam, &regions, |r| {
            bytes = bytes.saturating_add(
                r.bases.len()
                    + r.qualities.len()
                    + r.cigar.len() * 8
                    + r.read_group.as_ref().map_or(0, Vec::len),
            );
            if indexed_records.len() >= 1024 || bytes > 8 * 1024 * 1024 {
                return Err("indexed overlap audit budget (1024 records/8 MiB)".into());
            }
            indexed_records.push(r.clone());
            Ok(())
        })?;
        bam.reader.seek_virtual(header_end)?;
    }
    let mut audit_position = 0usize;
    let mut reads = Vec::new();
    let mut segments = Vec::new();
    let mut count = 0usize;
    while let Some(mut r) = bam.next_record()? {
        if indexed
            && r.reference == rid as i32
            && r.position >= 0
            && (r.position as u32) < end
            && r.alignment_end() >= start as i32
        {
            if indexed_records.get(audit_position) != Some(&r) {
                return Err("BAI/CSI query disagrees with full-scan overlapping records".into());
            }
            r = indexed_records[audit_position].clone();
            audit_position += 1;
        }
        count += 1;
        if count > 100000 {
            return Err("BAM scan record budget".into());
        }
        // Decode every record through EOF; selected records are qualified below.
        if r.flags & (4 | 256 | 512 | 1024 | 2048) != 0
            || r.reference != rid as i32
            || r.position < 0
            || r.alignment_end() < start as i32
            || r.position as u32 >= end
        {
            continue;
        }
        if r.mapping_quality < 20 || r.mapping_quality == 255 {
            continue;
        }
        if r.flags & !16 != 0 {
            return Err("selected reads must be unpaired primary alignments".into());
        }
        if !r.well_formed(&bam.references)
            || r.read_group
                .as_ref()
                .is_none_or(|g| !groups.contains_key(g))
        {
            return Err("selected read is malformed or has unknown read group".into());
        }
        let exact = r.position as u32 + 1 == start && r.alignment_end() as u32 == end;
        if !partial && !exact {
            return Err("selected read must span the exact requested reference interval".into());
        }
        if r.cigar
            .iter()
            .any(|(_, op)| !matches!(op, 0 | 1 | 2 | 7 | 8))
            || r.cigar.iter().filter(|(_, op)| matches!(op, 1 | 2)).count() > 1
        {
            return Err(
                "selected CIGAR supports aligned bases and at most one indel; no clipping/skips"
                    .into(),
            );
        }
        if r.has_indel_quality_tags {
            return Err("BI/BD tagged qualities unsupported in BAM bridge".into());
        }
        if r.bases.iter().any(|b| !b"ACGT".contains(b))
            || r.qualities.iter().any(|&q| !(18..=93).contains(&q))
        {
            return Err("selected bases must be ACGT with complete qualities 18..93".into());
        }
        if partial && !exact {
            if !indel && (r.cigar.len() != 1 || r.cigar[0].1 != 0) {
                return Err("partial overlap requires single-M CIGAR".into());
            }
            let gap = vec![45; r.bases.len()];
            let clip = if indel {
                hard_clip_internal_indel_region
            } else {
                hard_clip_aligned_region
            };
            let cigar: String = r
                .cigar
                .iter()
                .map(|(n, op)| format!("{n}{}", char::from(b"MIDNSHP=X"[*op as usize])))
                .collect();
            let clipped = clip(
                MappedReadSlice {
                    start: r.position as u32 + 1,
                    cigar: &cigar,
                    bases: &r.bases,
                    base_qualities: &r.qualities,
                    insertion_qualities: &gap,
                    deletion_qualities: &gap,
                },
                start,
                end,
            )?;
            if clipped.bases.len() <= k {
                return Err("retained partial read must be longer than k".into());
            }
            let left = clipped.start - (r.position as u32 + 1);
            let right = (r.alignment_end() as u32).saturating_sub(end);
            r.cigar[0].0 -= left;
            r.cigar.last_mut().expect("validated nonempty CIGAR").0 -= right;
            if left > 0 {
                r.cigar.insert(0, (left, 5));
            }
            if right > 0 {
                r.cigar.push((right, 5));
            }
            r.position = clipped.start as i32 - 1;
            // Keep the in-memory record consistent; no BAM is emitted.
            r.bases = clipped.bases;
            r.qualities = clipped.base_qualities;
        }
        if reads.len() >= 128 {
            return Err("selected read budget 128".into());
        }
        let gap = vec![45; r.bases.len()];
        let q = cap_qualities(
            &r.qualities,
            &gap,
            &gap,
            r.mapping_quality,
            CappingPolicy::default(),
        )?;
        segments.push(r.bases.clone());
        reads.push(PreparedRead {
            bases: r.bases,
            base_qualities: q.bases,
            insertion_open: q.insertion_open,
            deletion_open: q.deletion_open,
            gap_continuation: q.gap_continuation,
        });
    }
    if indexed && audit_position != indexed_records.len() {
        return Err("BAI/CSI query has extra overlapping records".into());
    }
    let scored = assemble_and_score(k, &bases, &segments, 0, &reads)?;
    let vcf = render_single_site_vcf(
        &scored.assembly,
        &scored.log10_likelihoods,
        &args[2],
        start,
        length,
        &sample,
    )?;
    let vcf=vcf.replacen("#CHROM", "##gatk_rust_bam_policy=Full_scan_exact_span_unpaired_MAPQ20_BQ18_no_PCR_no_BI_BD_gap45_GCP10_raw_likelihoods\n#CHROM",1);
    let vcf = if indexed {
        vcf.replacen("#CHROM","##gatk_rust_index_policy=Native_BAI_CSI_query_with_mandatory_full_scan_record_audit_no_speedup_claim\n#CHROM",1)
    } else {
        vcf
    };
    let vcf = if partial {
        vcf.replacen(
            "##gatk_rust_bam_policy=Full_scan_exact_span_unpaired",
            "##gatk_rust_bam_policy=Full_scan_single_M_partial_hard_clipped_unpaired",
            1,
        )
    } else {
        vcf
    };
    let vcf = if indel {
        vcf.replacen("##gatk_rust_bam_policy=Full_scan_single_M_partial_hard_clipped_unpaired", "##gatk_rust_bam_policy=Full_scan_retained_internal_indel_partial_hard_clipped_unpaired", 1)
    } else {
        vcf
    };
    print!("{vcf}");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
