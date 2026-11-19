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
    fragment_quality::{AlignedMate, Qualities, adjust_overlap},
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
fn prepare_record(r: bam::Record) -> Result<PreparedRead, Box<dyn std::error::Error>> {
    let gap = vec![45; r.bases.len()];
    let q = cap_qualities(
        &r.qualities,
        &gap,
        &gap,
        r.mapping_quality,
        CappingPolicy::default(),
    )?;
    Ok(PreparedRead {
        bases: r.bases,
        base_qualities: q.bases,
        insertion_open: q.insertion_open,
        deletion_open: q.deletion_open,
        gap_continuation: q.gap_continuation,
    })
}
fn reciprocal(a: &bam::Record, b: &bam::Record) -> bool {
    (a.flags & 192) != (b.flags & 192)
        && a.flags & 8 == 0
        && b.flags & 8 == 0
        && a.mate_reference == b.reference
        && b.mate_reference == a.reference
        && a.mate_position == b.position
        && b.mate_position == a.position
        && (a.flags & 32 != 0) == (b.flags & 16 != 0)
        && (b.flags & 32 != 0) == (a.flags & 16 != 0)
}
fn adapter_free(a: &bam::Record, b: &bam::Record) -> bool {
    if a.fragment_length == 0 && b.fragment_length == 0 {
        return true;
    }
    let (f, r) = if a.flags & 16 == 0 { (a, b) } else { (b, a) };
    let span = f.alignment_end().max(r.alignment_end()) - f.position;
    f.flags & 16 == 0
        && r.flags & 16 != 0
        && f.position <= r.position
        && f.fragment_length == span
        && r.fragment_length == -span
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let mut indexed = false;
    let mut partial = false;
    let mut indel = false;
    let mut paired = false;
    let mut evidence = false;
    let mut paired_partial = false;
    while args.len() > 6 {
        match args.pop().as_deref() {
            Some("--indexed-audit") if !indexed => indexed = true,
            Some("--paired-partial") if !paired_partial => paired_partial = true,
            Some("--paired-evidence") if !evidence => evidence = true,
            Some("--paired-overlap") if !paired => paired = true,
            Some("--partial-indel") if !indel => indel = true,
            Some("--partial-aligned") if !partial => partial = true,
            _ => return Err("unknown or duplicate option".into()),
        }
    }
    if paired_partial && (paired || partial || indel) {
        return Err("paired-partial is a standalone mode".into());
    }
    paired |= paired_partial;
    partial |= indel;
    if evidence && !paired {
        return Err("paired-evidence requires paired-overlap".into());
    }
    if paired && partial {
        return Err("paired-overlap cannot combine with partial modes".into());
    }
    if args.len() != 6 {
        return Err(
            "BAM FASTA CONTIG START END K [--partial-aligned|--partial-indel] [--paired-overlap|--paired-partial] [--paired-evidence] [--indexed-audit] required; stdout only".into(),
        );
    }
    partial |= paired_partial;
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
    if paired && bam.references.len() != 1 {
        return Err("paired-overlap requires one-contig BAM".into());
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
    let mut pair_map: HashMap<(Vec<u8>, Vec<u8>), Vec<bam::Record>> = HashMap::new();
    let mut pending: Vec<bam::Record> = Vec::new();
    let mut pair_bytes = 0usize;
    let mut pair_last = -1;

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
        if paired && r.flags & (4 | 256 | 512 | 1024 | 2048) == 0 {
            if r.reference != 0
                || r.position < 0
                || r.position < pair_last
                || r.alignment_end() > length as i32
                || !r.well_formed(&bam.references)
                || r.flags & 1 == 0
                || !matches!(r.flags & 192, 64 | 128)
                || r.cigar.len() != 1
                || r.cigar[0].1 != 0
            {
                return Err(
                    "paired-overlap requires sorted well-formed single-M primary paired reads"
                        .into(),
                );
            }
            pair_last = r.position;
            let rg = r
                .read_group
                .clone()
                .filter(|g| groups.contains_key(g))
                .ok_or("unknown pair read group")?;
            if r.read_name == b"*"
                || (r.flags & 8 == 0
                    && (r.mate_reference != 0
                        || r.mate_position < 0
                        || r.mate_position >= length as i32))
            {
                return Err("invalid mate identity".into());
            }
            let key = (rg, r.read_name.clone());
            pair_bytes += r.bases.len()
                + r.qualities.len()
                + r.read_name.len()
                + r.cigar.len() * 8
                + key.0.len();
            if pair_bytes > 8 * 1024 * 1024
                || (pair_map.len() >= 4096 && !pair_map.contains_key(&key))
            {
                return Err("paired identity budget".into());
            }
            let v = pair_map.entry(key).or_default();
            v.push(r.clone());
            if v.len() > 2 {
                return Err("ambiguous primary pair name".into());
            }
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
        if !paired && r.flags & !16 != 0 {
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
            if clipped.bases.len() <= k || (paired_partial && clipped.bases.len() < 10) {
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
            r.refresh_clipped_layout();
        }
        if paired_partial && r.bases.len() < 10 {
            return Err("paired-partial retained read length must be at least 10".into());
        }
        if reads.len() + pending.len() >= 128 {
            return Err("selected read budget 128".into());
        }
        if paired {
            pending.push(r);
        } else {
            segments.push(r.bases.clone());
            reads.push(prepare_record(r)?);
        }
    }
    if indexed && audit_position != indexed_records.len() {
        return Err("BAI/CSI query has extra overlapping records".into());
    }
    if paired {
        for v in pair_map.values() {
            if paired_partial && v.len() == 2 && !adapter_free(&v[0], &v[1]) {
                return Err("paired-partial requires adapter-free consistent fragment span or both TLEN zero".into());
            }
            if v.len() == 2 && !reciprocal(&v[0], &v[1]) {
                return Err("inconsistent reciprocal mate identity".into());
            }
        }
        if paired_partial {
            pending.sort_by(|a, b| {
                (
                    a.position,
                    a.flags & 16 != 0,
                    &a.read_name,
                    a.flags,
                    a.mapping_quality,
                    a.mate_reference,
                    a.mate_position,
                    a.fragment_length,
                )
                    .cmp(&(
                        b.position,
                        b.flags & 16 != 0,
                        &b.read_name,
                        b.flags,
                        b.mapping_quality,
                        b.mate_reference,
                        b.mate_position,
                        b.fragment_length,
                    ))
            });
        }
        let mut selected: HashMap<(Vec<u8>, Vec<u8>), Vec<usize>> = HashMap::new();
        for (i, r) in pending.iter().enumerate() {
            selected
                .entry((
                    r.read_group.clone().ok_or("missing RG")?,
                    r.read_name.clone(),
                ))
                .or_default()
                .push(i);
        }
        for indices in selected.values() {
            if indices.len() != 2 {
                return Err("both selected mates required; orphan or filtered/outside mate".into());
            }
            let (i, j) = (indices[0], indices[1]);
            let (a, b) = (&pending[i], &pending[j]);
            if paired_partial
                && (a.position as i64 + a.bases.len() as i64 <= b.position as i64
                    || b.position as i64 + b.bases.len() as i64 <= a.position as i64)
            {
                return Err("paired-partial mates must overlap after clipping".into());
            }
            if !paired_partial && !reciprocal(a, b) {
                return Err("inconsistent selected pair".into());
            }
            let aq = Qualities {
                bases: a.qualities.clone(),
                insertions: vec![45; a.bases.len()],
                deletions: vec![45; a.bases.len()],
            };
            let bq = Qualities {
                bases: b.qualities.clone(),
                insertions: vec![45; b.bases.len()],
                deletions: vec![45; b.bases.len()],
            };
            let cigar = format!("{}M", a.bases.len());
            let other_cigar = format!("{}M", b.bases.len());
            let (aq, bq) = adjust_overlap(
                AlignedMate {
                    name: std::str::from_utf8(&a.read_name)?,
                    contig: &args[2],
                    start: a.position as u32 + 1,
                    cigar: &cigar,
                    bases: &a.bases,
                    qualities: &aq,
                },
                AlignedMate {
                    name: std::str::from_utf8(&b.read_name)?,
                    contig: &args[2],
                    start: b.position as u32 + 1,
                    cigar: &other_cigar,
                    bases: &b.bases,
                    qualities: &bq,
                },
                true,
                None,
                None,
            )?;
            pending[i].qualities = aq.bases;
            pending[j].qualities = bq.bases;
        }
        for r in pending {
            segments.push(r.bases.clone());
            reads.push(prepare_record(r)?);
        }
    }
    if evidence {
        let mut out = format!(
            "{sample}\t{length}\n{}\t{start}\t{k}\t{}\t{}\t0\n",
            args[2],
            std::str::from_utf8(&bases)?,
            segments
                .iter()
                .map(|s| std::str::from_utf8(s))
                .collect::<Result<Vec<_>, _>>()?
                .join(",")
        );
        for r in &reads {
            out.push_str(std::str::from_utf8(&r.bases)?);
            for q in [
                &r.base_qualities,
                &r.insertion_open,
                &r.deletion_open,
                &r.gap_continuation,
            ] {
                out.push('\t');
                out.push_str(&q.iter().map(u8::to_string).collect::<Vec<_>>().join(","));
            }
            out.push('\n');
        }
        print!("{out}");
        return Ok(());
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
    let vcf = if paired {
        vcf.replacen(
            "##gatk_rust_bam_policy=Full_scan_exact_span_unpaired_MAPQ20_BQ18_no_PCR_no_BI_BD_gap45_GCP10_raw_likelihoods",
            "##gatk_rust_bam_policy=Full_scan_exact_span_paired_overlap_Q20_conflict0_pre_BQ18_MAPQ20_gap45_GCP10_no_PCR_indel_adjustment_raw_likelihoods",
            1,
        )
    } else {
        vcf
    };
    let vcf = if paired_partial {
        vcf.replacen("##gatk_rust_bam_policy=Full_scan_single_M_partial_hard_clipped_unpaired_MAPQ20_BQ18_no_PCR_no_BI_BD_gap45_GCP10_raw_likelihoods","##gatk_rust_bam_policy=Full_scan_paired_partial_clip_sort_overlap_Q20_conflict0_adapter_free_pre_BQ18_MAPQ20_gap45_GCP10_raw_likelihoods",1)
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
