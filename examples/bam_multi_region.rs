//! Strict SNP-only whole-small-contig activity/assembly/genotype experiment.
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
use std::{
    collections::{BTreeMap, HashMap},
    fmt,
    fs::File,
    path::Path,
};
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
use gatk_rust::{
    activity::{BandPass, smooth_none_states},
    activity_posterior::snp_activity,
    activity_regions::{RegionConfig, finalize_profile},
    caller_quality::{CappingPolicy, cap_qualities},
    candidate_likelihoods::{PreparedRead, assemble_and_score},
    experimental_vcf::{render_multi_snp_vcf, render_single_site_vcf},
    read_clipping::{MappedReadSlice, hard_clip_aligned_region},
    region_calls::{merge_multi_snp_regions, merge_snp_regions},
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let mut pcr_name = "NONE".to_owned();
    if let Some(i) = args.iter().position(|s| s == "--pcr-model") {
        if i + 1 >= args.len() {
            return Err("--pcr-model requires a value".into());
        }
        args.remove(i);
        pcr_name = args.remove(i);
    }
    let pcr = gatk_rust::pcr_error::Model::parse(&pcr_name)?;
    let fixed = args
        .iter()
        .position(|s| s == "--caller-fixed-likelihoods")
        .map(|i| args.remove(i))
        .is_some();
    let multi = args
        .iter()
        .position(|s| s == "--multi-snps")
        .map(|i| args.remove(i))
        .is_some();
    let plan = args.last().is_some_and(|s| s == "--plan");
    if plan {
        args.pop();
    }
    if args.len() != 3 {
        return Err(
            "BAM FASTA K [--multi-snps] [--caller-fixed-likelihoods] [--pcr-model MODEL] [--plan]"
                .into(),
        );
    }
    let k: usize = args[2].parse()?;
    if !(2..=31).contains(&k) {
        return Err("k 2..31".into());
    }
    let mut bam = bam::Bam::new(bounded_file(Path::new(&args[0]))?)?;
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
    let name = bam.references[0].name.clone();
    let bases = fasta.fetch(0, 1, len as u64)?;
    if bases.iter().any(|b| !b"ACGT".contains(b)) {
        return Err("ACGT reference required".into());
    }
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
    let mut records = Vec::new();
    let mut pile = vec![Vec::new(); len as usize];
    let mut qual = vec![Vec::new(); len as usize];
    let mut observed = BTreeMap::new();
    let mut scanned = 0;
    while let Some(r) = bam.next_record()? {
        scanned += 1;
        if scanned > 100000 {
            return Err("scan budget".into());
        }
        if r.flags & (4 | 256 | 512 | 1024 | 2048) != 0 {
            continue;
        }
        if r.flags & !16 != 0
            || r.reference != 0
            || r.position < 0
            || r.alignment_end() > len as i32
            || !r.well_formed(&bam.references)
            || r.cigar.len() != 1
            || r.cigar[0].1 != 0
            || r.has_indel_quality_tags
            || r.mapping_quality < 20
            || r.mapping_quality == 255
            || r.bases.len() > 512
            || r.bases.len() <= k
            || r.bases.iter().any(|b| !b"ACGT".contains(b))
            || r.qualities.iter().any(|q| !(18..=93).contains(q))
            || r.read_group
                .as_ref()
                .is_none_or(|g| !groups.contains_key(g))
        {
            return Err("unsupported primary evidence: require unpaired high-quality declared single-M reads".into());
        }
        if records.len() >= 256 {
            return Err("retained read budget 256".into());
        }
        for (i, &b) in r.bases.iter().enumerate() {
            let pos = r.position as usize + i;
            pile[pos].push(b);
            qual[pos].push(r.qualities[i]);
            if b != bases[pos] {
                let value = (bases[pos], b);
                if observed
                    .insert(pos as u32 + 1, value)
                    .is_some_and(|old| old != value)
                {
                    return Err("multi-allelic observed site unsupported".into());
                }
            }
        }
        records.push(r);
    }
    let probs: Vec<_> = (0..len as usize)
        .map(|i| snp_activity(bases[i], &pile[i], &qual[i], 2, 18).map(|p| p.probability))
        .collect::<Result<_, _>>()?;
    let config = BandPass::default();
    let profile = smooth_none_states(1, len, &probs, config)?;
    let regions = finalize_profile(
        &profile,
        len,
        RegionConfig {
            active_threshold: config.active_threshold,
            min_size: 50,
            max_size: 300,
            padding: 100,
        },
    )?;
    if plan {
        println!(
            "{}\n{}\n{}",
            probs
                .iter()
                .map(|p| format!("{p:.17e}"))
                .collect::<Vec<_>>()
                .join(","),
            profile
                .probabilities
                .iter()
                .map(|p| format!("{p:.17e}"))
                .collect::<Vec<_>>()
                .join(","),
            regions
                .iter()
                .map(|r| format!(
                    "{},{},{},{},{}",
                    r.start,
                    r.end,
                    r.padded_start,
                    r.padded_end,
                    u8::from(r.active)
                ))
                .collect::<Vec<_>>()
                .join(";")
        );
        return Ok(());
    }
    let mut outputs = Vec::new();
    for (index, region) in regions.iter().enumerate().filter(|(_, r)| r.active) {
        if outputs.len() >= 16 || region.padded_end - region.padded_start + 1 > 512 {
            return Err("active region budget".into());
        }
        let reference = &bases[region.padded_start as usize - 1..region.padded_end as usize];
        let mut reads = Vec::new();
        let mut segments = Vec::new();
        for r in records.iter().filter(|r| {
            r.position < region.padded_end as i32 && r.alignment_end() >= region.padded_start as i32
        }) {
            if reads.len() >= 128 {
                return Err("regional read budget".into());
            }
            let gap = vec![45; r.bases.len()];
            let cigar = format!("{}M", r.bases.len());
            let c = hard_clip_aligned_region(
                MappedReadSlice {
                    start: r.position as u32 + 1,
                    cigar: &cigar,
                    bases: &r.bases,
                    base_qualities: &r.qualities,
                    insertion_qualities: &gap,
                    deletion_qualities: &gap,
                },
                region.padded_start,
                region.padded_end,
            )?;
            if c.bases.len() <= k {
                return Err("short region-attached evidence unsupported".into());
            }
            let (ins, del) = gatk_rust::pcr_error::adjust(
                &c.bases,
                &c.insertion_qualities,
                &c.deletion_qualities,
                pcr,
            )?;
            let q = cap_qualities(
                &c.base_qualities,
                &ins,
                &del,
                r.mapping_quality,
                CappingPolicy::default(),
            )?;
            segments.push(c.bases.clone());
            reads.push(PreparedRead {
                bases: c.bases,
                base_qualities: q.bases,
                insertion_open: q.insertion_open,
                deletion_open: q.deletion_open,
                gap_continuation: q.gap_continuation,
            });
        }
        let scored = assemble_and_score(k, reference, &segments, 0, &reads)?;
        let processed = if fixed {
            Some(gatk_rust::likelihood_postprocess::process_caller_fixed(
                &scored,
                &reads.iter().map(|r| r.bases.len()).collect::<Vec<_>>(),
            )?)
        } else {
            None
        };
        let values = processed
            .as_ref()
            .map_or(&scored.log10_likelihoods, |p| &p.filtered);
        if multi {
            let gs = gatk_rust::multi_site::genotype_snps(
                &scored.assembly,
                values,
                &name,
                region.padded_start,
            )?;
            let first = gs.first().ok_or("no sites")?.event.start;
            let last = gs.last().ok_or("no sites")?.event.end;
            if records
                .iter()
                .filter(|r| {
                    r.position < region.padded_end as i32
                        && r.alignment_end() >= region.padded_start as i32
                })
                .any(|r| r.position >= first as i32 || r.alignment_end() < last as i32)
            {
                return Err("multi-SNP evidence must cover every regional site".into());
            }
        }
        let render = if multi {
            render_multi_snp_vcf
        } else {
            render_single_site_vcf
        };
        outputs.push((
            index,
            render(
                &scored.assembly,
                values,
                &name,
                region.padded_start,
                len,
                &sample,
            )?,
        ));
    }
    let merge = if multi {
        merge_multi_snp_regions
    } else {
        merge_snp_regions
    };
    let mut vcf = merge(&regions, &outputs, &observed)?;
    if pcr != gatk_rust::pcr_error::Model::None {
        vcf = vcf.replacen(
            "#CHROM",
            &format!(
                "##gatk_rust_pcr_model={pcr_name}_read_oriented_before_quality_capping\n#CHROM"
            ),
            1,
        );
    }
    if fixed {
        vcf = vcf.replacen("#CHROM","##gatk_rust_likelihood_policy=Fixed_Q45_symmetric_error_rate_0.02_reject_any_evidence_discard\n#CHROM",1);
    }
    if multi {
        vcf = vcf.replacen("#CHROM", "##gatk_rust_multisite_policy=Explicit_SNP_only_full_regional_haplotype_likelihoods_all_reads_cover_all_sites_no_phasing\n#CHROM", 1);
    }
    let policy = if multi {
        "Whole_small_contig_SNP_only_multiple_candidates_per_active_core_all_admitted_mismatches_accounted"
    } else {
        "Whole_small_contig_SNP_only_one_candidate_per_active_core_all_admitted_mismatches_accounted"
    };
    print!(
        "{}",
        vcf.replacen(
            "#CHROM",
            &format!("##gatk_rust_region_policy={policy}\n#CHROM"),
            1
        )
    );
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
