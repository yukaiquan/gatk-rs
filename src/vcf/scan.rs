//! The checked record stream behind every VCF tool.
//!
//! [`visit_vcf`] reads a VCF line by line, checks each line and hands it to the tool.
use super::genotype;
use crate::{Failure, interval};
use std::{
    collections::{HashMap, HashSet},
    io::BufRead,
};

pub(crate) enum VcfEvent<'a> {
    /// A `##` line after the first one.
    Metadata(&'a str),
    /// The columns of the `#CHROM` line.
    Header(&'a [&'a str]),
    /// The columns of a record.
    Record(&'a [&'a str]),
}

/// Count the records, inside `interval` if there is one.
pub(crate) fn count_vcf_interval<R: BufRead>(
    reader: R,
    interval: Option<&interval::IntervalSet>,
    index_counts: Option<&HashMap<String, u64>>,
) -> Result<u64, Failure> {
    visit_vcf(reader, interval, index_counts, |_| Ok(()))
}

/// Read and check a VCF, pass every line on to `visit` and return the number of records passed on.
/// An error can come after any number of records, so the caller must not publish its output before
/// this returns.
pub(crate) fn visit_vcf<R: BufRead>(
    reader: R,
    interval: Option<&interval::IntervalSet>,
    index_counts: Option<&HashMap<String, u64>>,
    mut visit: impl FnMut(VcfEvent<'_>) -> Result<(), Failure>,
) -> Result<u64, Failure> {
    let mut contig_records: HashMap<String, u64> = HashMap::new();
    let mut dictionary = HashMap::new();
    let mut region = None;
    let mut columns = None;
    let mut eager_genotypes = false;
    let mut count = 0u64;
    for (line_no, line) in reader.lines().enumerate() {
        let malformed = |s: &str| Failure::malformed(format!("line {}: {s}", line_no + 1));
        let unsupported = |s: &str| Failure::from(format!("line {}: {s}", line_no + 1));
        let line = line.map_err(|e| malformed(&e.to_string()))?;
        if line_no == 0 {
            if !matches!(
                line.as_str(),
                "##fileformat=VCFv4.0" | "##fileformat=VCFv4.1" | "##fileformat=VCFv4.2"
            ) {
                return Err(unsupported(
                    "supported input requires VCFv4.0, 4.1 or 4.2 declaration",
                ));
            }
            continue;
        }
        if line.starts_with("##") && columns.is_none() {
            visit(VcfEvent::Metadata(&line))?;
            if interval.is_some() && line.starts_with("##contig=") {
                interval::add_contig(&line, &mut dictionary)?;
            }
            continue;
        }
        if line.starts_with("#CHROM\t") && columns.is_none() {
            let cols: Vec<_> = line.split('\t').collect();
            check_header(&cols).map_err(unsupported)?;
            region = interval.map(|i| i.resolve(&dictionary)).transpose()?;
            eager_genotypes = needs_sorting(&cols);
            visit(VcfEvent::Header(&cols))?;
            columns = Some(cols.len());
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let Some(columns) = columns.filter(|_| !line.starts_with('#')) else {
            return Err(unsupported("missing or misplaced VCF header"));
        };
        let cols: Vec<_> = line.split('\t').collect();
        let (position, end) =
            check_record(&cols, columns, interval.is_some()).map_err(|s| malformed(&s))?;
        if eager_genotypes {
            for column in 9..cols.len() {
                genotype::genotype_values(&cols, column, None)?;
            }
        }
        if index_counts.is_some() {
            *contig_records.entry(cols[0].to_owned()).or_default() += 1;
        }
        if let Some(region) = &region {
            let length = dictionary
                .get(cols[0])
                .ok_or_else(|| malformed("record contig absent from dictionary"))?;
            if end > *length {
                return Err(malformed("record extends beyond contig length"));
            }
            if !region.overlaps(cols[0], position, end) {
                continue;
            }
        }
        visit(VcfEvent::Record(&cols))?;
        count = count
            .checked_add(1)
            .ok_or_else(|| malformed("record count overflow"))?;
    }
    if columns.is_none() {
        return Err("missing VCF header".into());
    }
    if index_counts.is_some_and(|expected| !same_counts(expected, &contig_records)) {
        return Err("index/data contig record-count mismatch; rebuild index".into());
    }
    Ok(count)
}

fn check_header(cols: &[&str]) -> Result<(), &'static str> {
    const FIXED: [&str; 8] = [
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
    ];
    if cols.len() < 8 || cols[..8] != FIXED {
        return Err("invalid VCF column header");
    }
    if cols.len() > 8 && (cols.len() < 10 || cols[8] != "FORMAT") {
        return Err("invalid sample column header");
    }
    Ok(())
}

/// HTSJDK decodes every genotype at once when the samples of the header are not in order.
/// Java orders strings by UTF-16 code units, not by UTF-8 bytes.
fn needs_sorting(cols: &[&str]) -> bool {
    cols.get(9..).is_some_and(|names| {
        names
            .windows(2)
            .any(|pair| pair[0].encode_utf16().cmp(pair[1].encode_utf16()).is_gt())
    })
}

/// Check the fixed columns of a record and return its first and last position.
fn check_record(cols: &[&str], columns: usize, single_end: bool) -> Result<(i32, i32), String> {
    if cols.len() != columns {
        return Err("record column count differs from header".into());
    }
    if cols.iter().any(|v| v.is_empty()) {
        return Err("empty VCF field".into());
    }
    let position = cols[1]
        .parse::<u32>()
        .ok()
        .and_then(|n| i32::try_from(n).ok())
        .filter(|n| *n > 0)
        .ok_or("invalid positive VCF position")?;
    if !cols[3].bytes().all(|b| b"ACGTNacgtn".contains(&b)) {
        return Err("invalid REF allele".into());
    }
    validate_alleles(cols[3], cols[4])?;
    if cols[5] != "." {
        let quality = cols[5].parse::<f64>().map_err(|_| "invalid QUAL")?;
        // HTSJDK treats -1 as missing; NaN and positive infinity pass its check.
        if quality < 0.0 && quality != -1.0 {
            return Err("invalid negative QUAL".into());
        }
    }
    let mut end = i32::try_from(cols[3].len() - 1)
        .map_err(|_| "REF length overflow")?
        .checked_add(position)
        .ok_or("record end overflow")?;
    let mut seen_end = false;
    for value in cols[7].split(';').filter_map(|s| s.strip_prefix("END=")) {
        end = value.parse().map_err(|_| "invalid INFO/END")?;
        if single_end && seen_end {
            return Err("duplicate END is unsupported for interval scans".into());
        }
        seen_end = true;
        if end < position {
            return Err("INFO/END precedes POS".into());
        }
    }
    Ok((position, end))
}

/// The last position of a checked record that starts at `start`.
pub(crate) fn record_end(cols: &[&str], start: i32) -> Result<i32, Failure> {
    let mut ends = cols[7].split(';').filter_map(|s| s.strip_prefix("END="));
    match ends.next_back() {
        Some(end) => end
            .parse()
            .map_err(|_| Failure::malformed("invalid INFO/END")),
        None => Ok(start + cols[3].len() as i32 - 1),
    }
}

/// Whether an index and its file agree on the number of records per contig.
fn same_counts(index: &HashMap<String, u64>, file: &HashMap<String, u64>) -> bool {
    file.iter().all(|(name, n)| index.get(name) == Some(n))
        && index
            .iter()
            .all(|(name, n)| file.get(name).copied().unwrap_or(0) == *n)
}

/// Validate concrete alleles without interpreting genotype or annotation semantics.
fn validate_alleles(reference: &str, alternatives: &str) -> Result<(), String> {
    let mut seen = HashSet::new();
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
mod tests {
    use super::*;
    use std::io::{BufReader, Write as _};
    fn count_vcf<R: BufRead>(reader: R) -> Result<u64, Failure> {
        count_vcf_interval(reader, None, None)
    }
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
