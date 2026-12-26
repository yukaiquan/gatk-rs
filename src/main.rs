mod bam;
mod bam_index;
mod bgzf_output;
mod combine_gvcfs;
mod core_gvcf_input;
mod core_gvcf_output;
mod core_reference;
mod count_reads;
mod directory_publish;
mod fasta_maker;
mod filter_order;
mod gather_vcfs;
mod general_cli;
mod genotype;
mod genotype_filter;
mod genotype_gvcfs;
mod haplotype_caller;
mod help;
mod id_selection;
mod interval;
mod pileup;
mod quality;
mod read_filters;
mod reference;
mod region_batch;
mod sam_sample;
mod sample_map;
mod select_stream;
mod select_subset;
mod select_variants;
mod tabix;
mod table;
mod tribble;
mod trim_stream;
mod validate_variants;
mod variant_filtration;
mod variant_properties;
#[allow(dead_code)] // Association API is currently consumed by the library audit, not CLI.
mod vcf_csi;
mod vcf_index;
mod vcf_index_stream;
mod vcf_input;
mod vcf_output;
mod vcf_workflow;

use std::{
    env,
    fs::File,
    io::{self, BufRead, Write},
    path::PathBuf,
};

#[cfg(test)]
use std::io::BufReader;

#[derive(Debug, PartialEq)]
struct Failure {
    code: i32,
    message: String,
}
impl Failure {
    fn cli(message: impl Into<String>) -> Self {
        Self {
            code: 1,
            message: message.into(),
        }
    }
    fn malformed(message: impl Into<String>) -> Self {
        Self {
            code: 3,
            message: message.into(),
        }
    }
}
impl From<String> for Failure {
    fn from(message: String) -> Self {
        Self { code: 2, message }
    }
}
impl From<&str> for Failure {
    fn from(message: &str) -> Self {
        message.to_owned().into()
    }
}

// Validate concrete alleles without interpreting genotype or annotation semantics.
fn validate_alleles(reference: &str, alternatives: &str) -> Result<(), String> {
    let mut seen = std::collections::HashSet::new();
    seen.insert(reference.to_ascii_uppercase());
    for allele in alternatives.split(',') {
        if allele == "." {
            continue;
        }
        let sequence = !allele.is_empty() && allele.bytes().all(|b| b"ACGTNacgtn".contains(&b));
        let symbolic = allele.len() > 2 && allele.starts_with('<') && allele.ends_with('>');
        let breakend = allele.contains('[') || allele.contains(']');
        let single_breakend =
            allele.len() > 1 && (allele.starts_with('.') || allele.ends_with('.'));
        if !(sequence || symbolic || breakend || single_breakend || allele == "*") {
            return Err("invalid ALT allele".into());
        }
        if !seen.insert(allele.to_ascii_uppercase()) {
            return Err("duplicate allele (including REF)".into());
        }
    }
    Ok(())
}

#[cfg(test)]
fn count_vcf<R: BufRead>(reader: R) -> Result<u64, Failure> {
    count_vcf_interval(reader, None, None)
}

fn count_vcf_interval<R: BufRead>(
    reader: R,
    interval: Option<&interval::IntervalSet>,
    index_counts: Option<&std::collections::HashMap<String, u64>>,
) -> Result<u64, Failure> {
    visit_vcf(reader, interval, index_counts, |_| Ok(()))
}

enum VcfEvent<'a> {
    Metadata(&'a str),
    Header(&'a [&'a str]),
    Record(&'a [&'a str]),
}

// Shared validated record stream. Consumers must defer publishing output until success.
fn visit_vcf<R: BufRead>(
    reader: R,
    interval: Option<&interval::IntervalSet>,
    index_counts: Option<&std::collections::HashMap<String, u64>>,
    mut visit: impl FnMut(VcfEvent<'_>) -> Result<(), Failure>,
) -> Result<u64, Failure> {
    let mut actual_counts: std::collections::HashMap<String, u64> =
        std::collections::HashMap::new();
    let mut dictionary = std::collections::HashMap::new();
    let mut effective_region = None;
    let mut fileformat = false;
    let mut header = false;
    let mut samples = 0;
    let mut eager_genotypes = false;
    let mut count = 0u64;
    for (line_no, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| Failure::malformed(format!("line {}: {e}", line_no + 1)))?;
        let error = |s: &str| Failure::from(format!("line {}: {s}", line_no + 1));
        if line_no == 0 {
            if !matches!(
                line.as_str(),
                "##fileformat=VCFv4.0" | "##fileformat=VCFv4.1" | "##fileformat=VCFv4.2"
            ) {
                return Err(error(
                    "supported input requires VCFv4.0, 4.1 or 4.2 declaration",
                ));
            }
            fileformat = true;
            continue;
        }
        if line.starts_with("##") && !header {
            visit(VcfEvent::Metadata(&line))?;
            if interval.is_some() && line.starts_with("##contig=") {
                interval::add_contig(&line, &mut dictionary)?;
            }
            continue;
        }
        if line.starts_with("#CHROM\t") && !header {
            let cols: Vec<_> = line.split('\t').collect();
            if cols.len() < 8
                || cols[..8]
                    != [
                        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                    ]
            {
                return Err(error("invalid VCF column header"));
            }
            if cols.len() > 8 && (cols.len() < 10 || cols[8] != "FORMAT") {
                return Err(error("invalid sample column header"));
            }
            if let Some(region) = interval {
                effective_region = Some(region.resolve(&dictionary)?);
            }
            // HTSJDK eagerly decodes when the VCF header sample order needs sorting.
            // Java String ordering compares UTF-16 code units, not UTF-8 bytes.
            eager_genotypes = cols.get(9..).is_some_and(|names| {
                names
                    .windows(2)
                    .any(|pair| pair[0].encode_utf16().cmp(pair[1].encode_utf16()).is_gt())
            });
            visit(VcfEvent::Header(&cols))?;
            samples = cols.len();
            header = true;
            continue;
        }
        if line.is_empty() {
            continue;
        }
        if !header || line.starts_with('#') {
            return Err(error("missing or misplaced VCF header"));
        }
        let error = |s: &str| Failure::malformed(format!("line {}: {s}", line_no + 1));
        let cols: Vec<_> = line.split('\t').collect();
        if cols.len() != samples {
            return Err(error("record column count differs from header"));
        }
        if cols.iter().any(|v| v.is_empty()) {
            return Err(error("empty VCF field"));
        }
        if cols[1]
            .parse::<u32>()
            .ok()
            .filter(|n| *n > 0 && *n <= i32::MAX as u32)
            .is_none()
        {
            return Err(Failure::malformed(format!(
                "line {}: invalid positive VCF position",
                line_no + 1
            )));
        }
        if !cols[3].bytes().all(|b| b"ACGTNacgtn".contains(&b)) {
            return Err(error("invalid REF allele"));
        }
        validate_alleles(cols[3], cols[4]).map_err(|message| error(&message))?;
        if cols[5] != "." {
            let quality = cols[5].parse::<f64>().map_err(|_| error("invalid QUAL"))?;
            // HTSJDK treats -1 as missing; NaN and positive infinity pass its check.
            if quality < 0.0 && quality != -1.0 {
                return Err(error("invalid negative QUAL"));
            }
        }
        let position = cols[1].parse::<i32>().expect("position already validated");
        let mut record_end = position
            .checked_add(
                i32::try_from(cols[3].len() - 1).map_err(|_| error("REF length overflow"))?,
            )
            .ok_or_else(|| error("record end overflow"))?;
        let mut seen_end = false;
        for attribute in cols[7].split(';') {
            if let Some(value) = attribute.strip_prefix("END=") {
                let end = value
                    .parse::<i32>()
                    .map_err(|_| error("invalid INFO/END"))?;
                if interval.is_some() && seen_end {
                    return Err(error("duplicate END is unsupported for interval scans"));
                }
                seen_end = true;
                record_end = end;
                if end < position {
                    return Err(error("INFO/END precedes POS"));
                }
            }
        }
        if eager_genotypes {
            for column in 9..cols.len() {
                genotype::genotype_values(&cols, column, None)?;
            }
        }
        if index_counts.is_some() {
            *actual_counts.entry(cols[0].to_owned()).or_default() += 1;
        }
        if let Some(region) = effective_region.as_ref() {
            let length = dictionary
                .get(cols[0])
                .ok_or_else(|| error("record contig absent from dictionary"))?;
            if record_end > *length {
                return Err(error("record extends beyond contig length"));
            }
            if !region.overlaps(cols[0], position, record_end) {
                continue;
            }
        }
        visit(VcfEvent::Record(&cols))?;
        count = count
            .checked_add(1)
            .ok_or_else(|| error("record count overflow"))?;
    }
    if !fileformat || !header {
        return Err("missing VCF header".into());
    }
    if let Some(expected) = index_counts
        && (actual_counts
            .iter()
            .any(|(name, count)| expected.get(name) != Some(count))
            || expected
                .iter()
                .any(|(name, count)| actual_counts.get(name).copied().unwrap_or(0) != *count))
    {
        return Err("index/data contig record-count mismatch; rebuild index".into());
    }
    Ok(count)
}

fn run(args: Vec<String>) -> Result<(), Failure> {
    if args.is_empty() || args == ["--help"] || args == ["-h"] {
        println!("{}", help::MAIN);
        return Ok(());
    }
    if args == ["--version"] {
        println!(
            "gatkrs {}; compatibility target GATK 4.7.0.0",
            env!("CARGO_PKG_VERSION")
        );
        return Ok(());
    }
    if let Some(text) = help::tool(&args[0])
        && args[1..].iter().any(|a| a == "--help" || a == "-h")
    {
        println!("{text}");
        return Ok(());
    }
    if general_cli::needs_mode(&args) {
        return Err(Failure::cli(format!(
            "{0} needs --rust-mode general; see gatkrs {0} --help",
            args[0]
        )));
    }
    if args[0] == "Pileup" {
        return pileup::run(&args[1..]);
    }
    if args[0] == "FastaReferenceMaker" {
        return fasta_maker::run(&args[1..]);
    }
    if args[0] == "CountReads" {
        return count_reads::run(&args[1..]);
    }
    if args[0] == "GetSampleName" {
        return sam_sample::run(&args[1..]);
    }
    if args[0] == "MakeVcfSampleNameMap" {
        return sample_map::run(&args[1..]);
    }
    if args[0] == "HaplotypeCaller" {
        if general_cli::wants_general(&args[1..]) {
            return general_cli::haplotype_caller(&args[1..]);
        }
        return haplotype_caller::run(&args[1..]);
    }
    if args[0] == "GenotypeGVCFs" {
        if general_cli::wants_general(&args[1..]) {
            return general_cli::genotype_gvcfs(&args[1..]);
        }
        return genotype_gvcfs::run(&args[1..]);
    }
    if args[0] == "CombineGVCFs" {
        if general_cli::wants_general(&args[1..]) {
            return general_cli::combine_gvcfs(&args[1..]);
        }
        return combine_gvcfs::run(&args[1..]);
    }
    if args[0] == "RustRegionBatch" {
        return region_batch::run(&args[1..]);
    }
    if args[0] == "RustVcfWorkflow" {
        return vcf_workflow::run(&args[1..]);
    }
    if args[0] == "IndexFeatureFile" {
        return vcf_index::run(&args[1..]);
    }
    if args[0] == "GatherVcfs" {
        return gather_vcfs::run(&args[1..]);
    }
    if args[0] == "VariantFiltration" {
        return variant_filtration::run(&args[1..]);
    }
    if args[0] == "ValidateVariants" {
        return validate_variants::run(&args[1..]);
    }
    if args[0] == "SelectVariants" {
        return select_variants::run(&args[1..]);
    }
    if args[0] == "VariantsToTable" {
        return table::run(&args[1..]);
    }
    if args[0] != "CountVariants" {
        return Err(Failure::cli(format!(
            "unsupported tool: {}; gatkrs --help lists the tools",
            args[0]
        )));
    }
    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut allow_unindexed = false;
    let mut regions = Vec::new();
    let mut interval_groups = Vec::new();
    let mut intersection = None;
    let mut exclusions = Vec::new();
    let mut exclusion_padding = None;
    let mut padding = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--rust-allow-unindexed-compressed" {
            if allow_unindexed {
                return Err(Failure::cli("duplicate extension flag"));
            }
            allow_unindexed = true;
            i += 1;
            continue;
        }
        if matches!(args[i].as_str(), "-isr" | "--interval-set-rule") {
            if intersection.is_some() {
                return Err(Failure::cli("duplicate interval set rule"));
            }
            i += 1;
            intersection = Some(match args.get(i).map(String::as_str) {
                Some("UNION") => false,
                Some("INTERSECTION") => true,
                _ => {
                    return Err(Failure::cli(
                        "interval set rule must be UNION or INTERSECTION",
                    ));
                }
            });
            i += 1;
            continue;
        }
        if matches!(
            args[i].as_str(),
            "-ip" | "--interval-padding" | "-ixp" | "--interval-exclusion-padding"
        ) {
            let destination = if matches!(args[i].as_str(), "-ixp" | "--interval-exclusion-padding")
            {
                &mut exclusion_padding
            } else {
                &mut padding
            };
            if destination.is_some() {
                return Err(Failure::cli("duplicate interval padding argument"));
            }
            i += 1;
            *destination = Some(
                args.get(i)
                    .ok_or_else(|| Failure::cli("missing interval padding"))?
                    .parse::<i32>()
                    .map_err(|_| {
                        Failure::cli("interval padding must be a signed 32-bit integer")
                    })?,
            );
            i += 1;
            continue;
        }
        if matches!(
            args[i].as_str(),
            "-L" | "--intervals" | "-XL" | "--exclude-intervals"
        ) {
            let destination = if matches!(args[i].as_str(), "-XL" | "--exclude-intervals") {
                &mut exclusions
            } else {
                &mut regions
            };
            i += 1;
            let is_inclusion = matches!(args[i - 1].as_str(), "-L" | "--intervals");
            let parsed = interval::from_argument(
                args.get(i)
                    .ok_or_else(|| Failure::cli("missing interval value"))?,
            )?;
            if is_inclusion {
                interval_groups.push(parsed.clone());
            }
            destination.extend(parsed);
            i += 1;
            continue;
        }
        let dest = match args[i].as_str() {
            "-V" | "--variant" => &mut input,
            "-O" | "--output" => &mut output,
            other => return Err(Failure::cli(format!("unsupported argument: {other}"))),
        };
        if dest.is_some() {
            return Err(Failure::cli(format!("duplicate argument: {}", args[i])));
        }
        i += 1;
        let value = args
            .get(i)
            .filter(|s| !s.starts_with('-'))
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        *dest = Some(PathBuf::from(value));
        i += 1;
    }
    let region = if regions.is_empty() && exclusions.is_empty() {
        None
    } else {
        Some(
            interval::IntervalSet::new(regions)
                .with_intersection(interval_groups, intersection.unwrap_or(false))
                .with_padding(padding.unwrap_or(0))
                .with_exclusions(exclusions, exclusion_padding.unwrap_or(0)),
        )
    };
    let input = input.ok_or_else(|| Failure::cli("missing required argument: --variant / -V"))?;
    let prepared = vcf_input::prepare(&input, region.is_some(), allow_unindexed)?;
    let count = count_vcf_interval(
        prepared.reader,
        region.as_ref(),
        prepared.plain_counts.as_ref(),
    )?;
    if let Some(path) = output {
        // Count and validate the entire input before touching the output file.
        let mut f = File::create(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        write!(f, "{count}").map_err(|e| e.to_string())?;
    }
    println!("Tool returned:\n{count}");
    Ok(())
}
fn main() {
    if let Err(e) = run(env::args().skip(1).collect()) {
        let _ = writeln!(io::stderr(), "ERROR: {}", e.message);
        std::process::exit(e.code);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const H: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    #[test]
    fn eager_genotypes_are_checked_before_interval_selection() {
        let header = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tz\ta\n";
        let text = format!("{header}1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t9/1\n");
        let region =
            interval::IntervalSet::new(vec![interval::Interval::parse("1:50-60").unwrap()]);
        let error = count_vcf_interval(text.as_bytes(), Some(&region), None).unwrap_err();
        assert_eq!(error.code, 3);
        // Sorted headers retain lazy genotype decoding even under full traversal.
        let sorted = text.replace("FORMAT\tz\ta", "FORMAT\ta\tz");
        assert_eq!(
            count_vcf_interval(sorted.as_bytes(), Some(&region), None),
            Ok(0)
        );
    }
    #[test]
    fn empty_records() {
        assert_eq!(count_vcf(H.as_bytes()), Ok(0));
    }
    #[test]
    fn filtered_and_multiallelic() {
        let s = format!("{H}1\t1\t.\tA\tC,G\t.\tLowQual\t.\n1\t2\t.\tC\t.\t.\tPASS\t.\n");
        assert_eq!(count_vcf(s.as_bytes()), Ok(2));
    }
    #[test]
    fn missing_header() {
        assert!(count_vcf("".as_bytes()).is_err());
    }
    #[test]
    fn bad_position() {
        assert!(count_vcf(format!("{H}1\txyz\t.\tA\tC\t.\tPASS\t.\n").as_bytes()).is_err());
    }
    #[test]
    fn truncated_row() {
        assert!(count_vcf(format!("{H}1\t1\t.\tA\tC\n").as_bytes()).is_err());
    }
    #[test]
    fn crlf() {
        assert_eq!(count_vcf(H.replace('\n', "\r\n").as_bytes()), Ok(0));
    }
    #[test]
    fn allele_validation() {
        for alt in ["X", "A", "a", "C,C", "c,C", ",C", "<"] {
            assert!(validate_alleles("A", alt).is_err(), "{alt}");
        }
        for alt in ["C", "C,G", "*", ".", "<DEL>", "A]2:10]"] {
            assert!(validate_alleles("A", alt).is_ok(), "{alt}");
        }
    }
    #[test]
    fn quality_and_end_boundaries() {
        for (qual, info, valid) in [
            ("-1", ".", true),
            ("NaN", ".", true),
            ("Infinity", ".", true),
            ("-2", ".", false),
            ("-0.1", ".", false),
            ("-Infinity", ".", false),
            ("abc", ".", false),
            (".", "END=0", false),
            (".", "END=1", true),
            (".", "END=abc", false),
            (".", "END=2147483648", false),
        ] {
            let vcf = format!("{H}1\t1\t.\tA\tC\t{qual}\tPASS\t{info}\n");
            let result = count_vcf(vcf.as_bytes());
            assert_eq!(result.is_ok(), valid, "{qual} {info}");
            if !valid {
                assert_eq!(result.unwrap_err().code, 3);
            }
        }
    }
    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(data).unwrap();
        encoder.finish().unwrap()
    }
    fn count_gzip(data: &[u8]) -> Result<u64, Failure> {
        count_vcf(BufReader::new(flate2::bufread::MultiGzDecoder::new(data)))
    }
    #[test]
    fn compressed_members_cross_record_boundary() {
        let text = format!("{H}1\t1\t.\tA\tC\t.\tPASS\t.\n");
        let split = text.len() - 4;
        let mut bytes = gzip(&text.as_bytes()[..split]);
        bytes.extend(gzip(&text.as_bytes()[split..]));
        bytes.extend(gzip(b""));
        assert_eq!(count_gzip(&bytes), Ok(1));
    }
    #[test]
    fn corrupt_trailer_and_truncation_cannot_return_count() {
        let bytes = gzip(H.as_bytes());
        for trim in 1..=8 {
            assert_eq!(
                count_gzip(&bytes[..bytes.len() - trim]).unwrap_err().code,
                3
            );
        }
        let mut bad = bytes.clone();
        let trailer = bad.len() - 8;
        bad[trailer] ^= 1;
        assert_eq!(count_gzip(&bad).unwrap_err().code, 3);
        let mut junk = bytes;
        junk.extend(b"junk");
        assert_eq!(count_gzip(&junk).unwrap_err().code, 3);
    }
}
