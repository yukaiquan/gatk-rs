//! Test-only independent BAM candidate adapter. NOT an enabled calling command.
#[allow(dead_code)]
#[path = "../src/bam.rs"]
mod bam;
#[allow(dead_code)]
#[path = "../src/bam_index.rs"]
mod bam_index;
#[path = "support/event_window.rs"]
mod event_window;
#[allow(dead_code)]
#[path = "../src/interval.rs"]
mod interval;
#[allow(dead_code)]
#[path = "../src/reference.rs"]
mod reference;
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
use gatk_rust::{
    caller_quality::{CappingPolicy, cap_qualities},
    candidate_likelihoods::{PreparedRead, assemble_and_score},
    diploid_genotyping::annotate_biallelic,
    likelihood_postprocess::{FixedPostprocess, process_candidates},
    multi_site::genotype_mixed_sites,
    pcr_error::{Model, adjust},
};
fn run(
    args: &[String],
    padding: u32,
    event_trim: bool,
) -> Result<(String, String), Box<dyn std::error::Error>> {
    if args.len() != 3 && args.len() != 5 {
        return Err(
            "--audit-only BAM FASTA [--pcr-model NONE|CONSERVATIVE] required; no site/region hints"
                .into(),
        );
    }
    if args[0] != "--audit-only" {
        return Err("explicit --audit-only required".into());
    }
    let model_name = if args.len() == 5 {
        if args[3] != "--pcr-model" {
            return Err("unknown option".into());
        }
        args[4].as_str()
    } else {
        "CONSERVATIVE"
    };
    if !matches!(model_name, "NONE" | "CONSERVATIVE") {
        return Err("PCR NONE or CONSERVATIVE only".into());
    }
    let model = Model::parse(model_name)?;
    let mut input = bam::Bam::new(bounded_file(Path::new(&args[1]))?)?;
    drop(bounded_file(Path::new(&args[2]))?);
    let mut fasta = reference::Reference::open(Path::new(&args[2]))?;
    if input.references.len() != 1
        || fasta.entries.len() != 1
        || input.references[0].name != fasta.entries[0].name
        || input.references[0].length as u64 != fasta.entries[0].length
    {
        return Err("one matching contig required".into());
    }
    let length = input.references[0].length;
    if !(1..=2000).contains(&length) {
        return Err("small contig 1..2000 required".into());
    }
    let contig = input.references[0].name.clone();
    if contig.is_empty()
        || !contig
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err("invalid contig name".into());
    }
    let mut groups = HashMap::new();
    let mut sample = None;
    for line in input.text.lines().filter(|l| l.starts_with("@RG\t")) {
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
            return Err("unique read groups and one sample required".into());
        }
        sample = Some(sms[0].to_owned());
    }
    let sample = sample.ok_or("sample required")?;
    if sample == "."
        || sample.len() > 255
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        return Err("invalid sample".into());
    }
    let mut records = Vec::new();
    let mut span = None;
    let mut names = std::collections::HashSet::new();
    let mut scanned = 0;
    while let Some(r) = input.next_record()? {
        scanned += 1;
        if scanned > 100000 {
            return Err("scan budget".into());
        }
        if r.flags & (4 | 256 | 512 | 1024 | 2048) != 0 {
            continue;
        }
        let valid_cigar = matches!(r.cigar.as_slice(),[(n,0)] if *n as usize==r.bases.len())
            || matches!(r.cigar.as_slice(),[(a,0),(g,1|2),(b,0)] if *a>0 && *b>0 && *g>0 && *g<=32);
        if r.flags & !16 != 0
            || r.reference != 0
            || r.position < 0
            || r.alignment_end() > length
            || !r.well_formed(&input.references)
            || !valid_cigar
            || r.has_indel_quality_tags
            || r.mapping_quality != 60
            || r.bases.len() <= 15
            || r.bases.len() > 512
            || r.bases.iter().any(|b| !b"ACGT".contains(b))
            || r.qualities.iter().any(|q| *q != 40)
            || r.read_group
                .as_ref()
                .is_none_or(|g| !groups.contains_key(g))
        {
            return Err("unsupported primary evidence: unpaired MAPQ60/Q40 ACGT single-M or single internal short-gap reads required".into());
        }
        if !names.insert(r.read_name.clone()) {
            return Err("duplicate primary read name".into());
        }
        let current = (r.position, r.alignment_end());
        if span.is_some_and(|old| old != current) {
            return Err("all primary reads must share one full reference span; partial/multiple regions unsupported".into());
        }
        span = Some(current);
        if records.len() >= 128 {
            return Err("read budget 128".into());
        }
        records.push(r);
    }
    if records.len() < 4 {
        return Err("at least four admitted reads required".into());
    }
    let (zero_start, end) = span.ok_or("no evidence")?;
    let start = zero_start as u32 + 1;
    if end - zero_start > 512 {
        return Err("inferred interval exceeds 512".into());
    }
    if padding != 0 && padding != 100 {
        return Err("audit padding must be 0 or 100".into());
    }
    let original_start = start;
    let original_end = end;
    let start = start.saturating_sub(padding).max(1);
    let end = (end + padding as i32).min(length);
    if end as u32 - start + 1 > 512 {
        return Err("padded interval exceeds 512".into());
    }
    let reference = fasta.fetch(0, start as u64, end as u64)?;
    let mut reads = Vec::new();
    let mut segments = Vec::new();
    for r in records {
        let gap = vec![45; r.bases.len()];
        let (ins, del) = adjust(&r.bases, &gap, &gap, model)?;
        let q = cap_qualities(
            &r.qualities,
            &ins,
            &del,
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
    let scored = assemble_and_score(15, &reference, &segments, 0, &reads)?;
    if segments.iter().any(|s| {
        !scored.assembly.candidates.iter().any(|h| {
            h.bases == {
                let mut full = reference[..(original_start - start) as usize].to_vec();
                full.extend_from_slice(s);
                full.extend_from_slice(&reference[(original_end as u32 - start + 1) as usize..]);
                full
            }
        })
    }) {
        return Err("candidate graph failed to retain complete read sequence evidence".into());
    }
    // Assemble independently first. Events, never oracle sites, determine the scoring window.
    let (scored, reference, start, end) = if event_trim {
        if padding != 100 {
            return Err("event trim requires broad assembly padding".into());
        }
        let mut events = Vec::new();
        for h in &scored.assembly.candidates {
            events.extend(gatk_rust::candidate_events::mixed_haplotype_events(
                &contig, start, &reference, &h.bases,
            )?);
        }
        let genome = fasta.fetch(0, 1, length as u64)?;
        let (left, right) = event_window::window(
            &events,
            &genome,
            (original_start, original_end as u32),
            (start, end as u32),
        )?;
        // Read clipping is deliberately not approximated in this adapter.
        if left > original_start || right < original_end as u32 {
            return Err("event window would require unvalidated read clipping".into());
        }
        let prefix = (left - start) as usize;
        let suffix = (end as u32 - right) as usize;
        let trimmed_ref = reference[prefix..reference.len() - suffix].to_vec();
        let mut expected = Vec::new();
        for h in &scored.assembly.candidates {
            if h.bases.len() <= prefix + suffix
                || h.bases[..prefix] != reference[..prefix]
                || h.bases[h.bases.len() - suffix..] != reference[reference.len() - suffix..]
            {
                return Err("trim would cross candidate differences".into());
            }
            expected.push(h.bases[prefix..h.bases.len() - suffix].to_vec());
        }
        expected.sort();
        if expected.windows(2).any(|w| w[0] == w[1]) {
            return Err("trim would merge candidate identities".into());
        }
        let trimmed = assemble_and_score(15, &trimmed_ref, &segments, 0, &reads)?;
        let mut actual: Vec<_> = trimmed
            .assembly
            .candidates
            .iter()
            .map(|h| h.bases.clone())
            .collect();
        actual.sort();
        if actual != expected {
            return Err("trimmed assembly changed candidate set".into());
        }
        // Require coordinates and alleles to survive trimming exactly.
        let mut old = Vec::new();
        let mut new = Vec::new();
        for h in &scored.assembly.candidates {
            old.extend(gatk_rust::candidate_events::mixed_haplotype_events(
                &contig, start, &reference, &h.bases,
            )?);
        }
        for h in &trimmed.assembly.candidates {
            new.extend(gatk_rust::candidate_events::mixed_haplotype_events(
                &contig,
                left,
                &trimmed_ref,
                &h.bases,
            )?);
        }
        let key = |e: &gatk_rust::candidate_events::CandidateEvent| {
            (e.start, e.end, e.reference.clone(), e.alternate.clone())
        };
        old.sort_by_key(key);
        new.sort_by_key(key);
        if old != new {
            return Err("trimmed event map changed".into());
        }
        (trimmed, trimmed_ref, left, right as i32)
    } else {
        (scored, reference, start, end)
    };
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
        return Err("evidence rejection unsupported".into());
    }
    let calls = genotype_mixed_sites(&scored.assembly, &post.filtered, &contig, start)?;
    let indels = calls
        .iter()
        .filter(|g| g.event.reference.len() != g.event.alternate.len())
        .count();
    if indels != 1 || calls.len() < 2 {
        return Err("require exactly one short indel and at least one nonoverlapping SNP".into());
    }
    let mut trace = format!(
        "REF\t{}\t{}\t{}\n",
        contig,
        start,
        String::from_utf8_lossy(&reference)
    );
    let floats = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.17e}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let qualities = |v: &[u8]| v.iter().map(u8::to_string).collect::<Vec<_>>().join(",");
    for r in &reads {
        trace.push_str(&format!(
            "READ\t{}\t{}\t{}\t{}\t{}\n",
            String::from_utf8_lossy(&r.bases),
            qualities(&r.base_qualities),
            qualities(&r.insertion_open),
            qualities(&r.deletion_open),
            qualities(&r.gap_continuation)
        ));
    }
    for (i, h) in scored.assembly.candidates.iter().enumerate() {
        trace.push_str(&format!(
            "HAP\t{}\t{}\t{}\n",
            String::from_utf8_lossy(&h.bases),
            floats(&scored.log10_likelihoods[i]),
            floats(&post.filtered[i])
        ));
    }
    let mut body = String::new();
    for g in calls {
        let e = &g.event;
        let a = annotate_biallelic(&g.likelihoods)?;
        let depth = a.allele_depths.ok_or("no-call evidence unsupported")?;
        if g.likelihoods.genotype != Some([0, 1]) || a.gq < 30 || depth.iter().any(|n| *n < 2) {
            return Err("require heterozygous GQ>=30 and at least two informative reads per allele at every site".into());
        }
        let gl = g.likelihoods.log10_genotypes;
        let best = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let unrounded = gl.map(|v| -10.0 * (v - best));
        trace.push_str(&format!(
            "SITE\t{}\t{}\t{}\t{}\t{};{}\t{}\t{}\n",
            e.start,
            String::from_utf8_lossy(&e.reference),
            String::from_utf8_lossy(&e.alternate),
            g.haplotype_alleles
                .iter()
                .map(u8::to_string)
                .collect::<Vec<_>>()
                .join(","),
            floats(&g.likelihoods.allele_likelihoods[0]),
            floats(&g.likelihoods.allele_likelihoods[1]),
            floats(&gl),
            floats(&unrounded)
        ));
        let pl = g
            .likelihoods
            .pl
            .iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(",");
        body.push_str(&format!(
            "{}\t{}\t.\t{}\t{}\t.\t.\t.\tGT:PL:GQ:AD\t0/1:{}:{}:{},{}\n",
            e.contig,
            e.start,
            String::from_utf8_lossy(&e.reference),
            String::from_utf8_lossy(&e.alternate),
            pl,
            a.gq.min(99),
            depth[0],
            depth[1]
        ));
    }
    Ok((
        format!(
            "##fileformat=VCFv4.2\n##source=gatk-rust-experimental-same-span-mixed-candidates\n##gatk_rust_scope=Bounded_candidate_flow_not_complete_HaplotypeCaller\n##gatk_rust_unavailable=QUAL_FILTER_INFO_DP_phasing_reference_confidence\n##gatk_rust_pcr_model={}\n##gatk_rust_inferred_interval={}:{}-{}\n##contig=<ID={},length={}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Unphased diploid genotype\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality capped at 99\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Informative allele depths\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n{}",
            model_name, contig, start, end, contig, length, sample, body
        ),
        trace,
    ))
}
#[test]
#[ignore = "requires synthetic input/output paths; run scripts/independent_mixed_audit.py"]
fn audit() {
    let bam = std::env::var("GATK_RS_AUDIT_BAM").expect("audit BAM");
    let fasta = std::env::var("GATK_RS_AUDIT_FASTA").expect("audit FASTA");
    let model = std::env::var("GATK_RS_AUDIT_MODEL").expect("audit model");
    let output = std::env::var("GATK_RS_AUDIT_OUTPUT").expect("audit output");
    let padding = std::env::var("GATK_RS_AUDIT_PADDING")
        .unwrap_or_else(|_| "100".into())
        .parse()
        .expect("audit padding");
    let (value, trace) = run(
        &[
            "--audit-only".to_owned(),
            bam,
            fasta,
            "--pcr-model".to_owned(),
            model,
        ],
        padding,
        std::env::var("GATK_RS_AUDIT_EVENT_TRIM").is_ok_and(|v| v == "1"),
    )
    .unwrap();
    if let Ok(path) = std::env::var("GATK_RS_AUDIT_TRACE") {
        std::fs::write(path, trace).expect("write complete diagnostic trace");
    }
    std::fs::write(output, value).expect("write complete audit artifact");
}

#[test]
#[ignore = "input-driven original trimmer differential"]
fn window_probe() {
    let input = std::fs::read_to_string(std::env::var("GATK_RS_WINDOW_INPUT").unwrap()).unwrap();
    let mut output = String::new();
    for line in input.lines() {
        let f: Vec<_> = line.split('\t').collect();
        let events: Vec<_> = f[5]
            .split(';')
            .map(|s| {
                let e: Vec<_> = s.split(',').collect();
                let start: u32 = e[0].parse().unwrap();
                gatk_rust::candidate_events::CandidateEvent {
                    contig: "chr1".into(),
                    start,
                    end: start + e[1].len() as u32 - 1,
                    reference: e[1].as_bytes().to_vec(),
                    alternate: e[2].as_bytes().to_vec(),
                }
            })
            .collect();
        let w = event_window::window(
            &events,
            f[0].as_bytes(),
            (f[1].parse().unwrap(), f[2].parse().unwrap()),
            (f[3].parse().unwrap(), f[4].parse().unwrap()),
        )
        .unwrap();
        output.push_str(&format!("{}\t{}\n", w.0, w.1));
    }
    std::fs::write(std::env::var("GATK_RS_WINDOW_OUTPUT").unwrap(), output).unwrap();
}
