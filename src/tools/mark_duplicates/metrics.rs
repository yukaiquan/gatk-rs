//! The metrics file: Picard's `DuplicationMetrics`, one row per library, and
//! the histograms below it, in HTSJDK's `MetricsFile` layout.
use super::ends::Marks;
use super::java::{double_string, metric_double};
use super::record::{
    FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, FLAG_UNMAPPED,
};
use gatk_rust::calling::jmath;
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// The counts of one library.
#[derive(Default, Clone)]
pub(super) struct Library {
    unpaired_reads: i64,
    pair_reads: i64,
    secondary_or_supplementary: i64,
    unmapped: i64,
    unpaired_duplicates: i64,
    pair_duplicate_reads: i64,
}

impl Library {
    /// `addReadToLibraryMetrics`.
    pub(super) fn add_read(&mut self, flags: u16) {
        if flags & FLAG_UNMAPPED != 0 {
            self.unmapped += 1;
        } else if flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) != 0 {
            self.secondary_or_supplementary += 1;
        } else if flags & FLAG_PAIRED == 0 || flags & FLAG_MATE_UNMAPPED != 0 {
            self.unpaired_reads += 1;
        } else {
            self.pair_reads += 1;
        }
    }

    /// `addDuplicateReadToMetrics`.
    pub(super) fn add_duplicate(&mut self, flags: u16) {
        if flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY | FLAG_UNMAPPED) == 0 {
            if flags & FLAG_PAIRED == 0 || flags & FLAG_MATE_UNMAPPED != 0 {
                self.unpaired_duplicates += 1;
            } else {
                self.pair_duplicate_reads += 1;
            }
        }
    }
}

/// `f` of `DuplicationMetrics.estimateLibrarySize`.
fn f(x: f64, c: f64, n: f64) -> f64 {
    c / x - 1.0 + jmath::exp(-n / x)
}

/// `estimateLibrarySize`: the Lander-Waterman solution, by bisection.
fn library_size(pairs: i64, unique: i64) -> Result<Option<i64>, String> {
    if !(pairs > 0 && pairs - unique > 0) {
        return Ok(None);
    }
    let (c, n) = (unique as f64, pairs as f64);
    let mut low = 1.0f64;
    let mut high = 100.0f64;
    if unique >= pairs || f(low * c, c, n) < 0.0 {
        return Err(format!(
            "Invalid values for pairs and unique pairs: {pairs}, {unique}"
        ));
    }
    while f(high * c, c, n) > 0.0 {
        high *= 10.0;
    }
    for _ in 0..40 {
        let r = (low + high) / 2.0;
        let u = f(r * c, c, n);
        if u == 0.0 {
            break;
        } else if u > 0.0 {
            low = r;
        } else if u < 0.0 {
            high = r;
        }
    }
    Ok(Some((c * (low + high) / 2.0) as i64))
}

/// One finished row.
struct Row {
    library: String,
    unpaired_reads: i64,
    pairs: i64,
    secondary_or_supplementary: i64,
    unmapped: i64,
    unpaired_duplicates: i64,
    pair_duplicates: i64,
    optical: i64,
    percent: f64,
    size: Option<i64>,
}

fn finish(library: &str, counts: &Library, optical: Option<f64>) -> Result<Row, String> {
    let pairs = counts.pair_reads / 2;
    let pair_duplicates = counts.pair_duplicate_reads / 2;
    let optical = optical.map_or(0, |o| o as i64);
    let size = library_size(pairs - optical, pairs - pair_duplicates)?;
    let examined = counts.unpaired_reads + pairs * 2;
    let percent = if counts.unpaired_reads + pairs != 0 {
        (counts.unpaired_duplicates + pair_duplicates * 2) as f64 / examined as f64
    } else {
        0.0
    };
    Ok(Row {
        library: library.to_owned(),
        unpaired_reads: counts.unpaired_reads,
        pairs,
        secondary_or_supplementary: counts.secondary_or_supplementary,
        unmapped: counts.unmapped,
        unpaired_duplicates: counts.unpaired_duplicates,
        pair_duplicates,
        optical,
        percent,
        size,
    })
}

/// `calculateRoiHistogram`: unique pairs expected at 1 to 100 times the
/// sequencing.
fn roi(row: &Row) -> Option<BTreeMap<i64, f64>> {
    let size = row.size?;
    let unique = row.pairs - row.pair_duplicates;
    let mut histogram = BTreeMap::new();
    for x in 1..=100 {
        let x = x as f64;
        let value =
            size as f64 * (1.0 - jmath::exp(-(x * row.pairs as f64) / size as f64)) / unique as f64;
        histogram.insert(x as i64, value);
    }
    Some(histogram)
}

/// The text of the metrics file. `libraries` is by library name (in Java's
/// `TreeMap` order); `ids` gives the library id of the names that have one.
pub(super) fn write(
    header_lines: &[String],
    libraries: &BTreeMap<String, Library>,
    ids: &BTreeMap<String, i16>,
    marks: &Marks,
) -> Result<String, String> {
    let mut rows = Vec::new();
    for (name, counts) in libraries {
        let optical = ids
            .get(name)
            .and_then(|id| marks.optical_by_library.get(id))
            .copied();
        rows.push(finish(name, counts, optical)?);
    }
    let mut out = String::new();
    for line in header_lines {
        out.push_str("## htsjdk.samtools.metrics.StringHeader\n# ");
        out.push_str(line);
        out.push('\n');
    }
    out.push('\n');
    if !rows.is_empty() {
        out.push_str("## METRICS CLASS\tpicard.sam.DuplicationMetrics\n");
        out.push_str(
            "LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t\
             UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t\
             READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE\n",
        );
        for r in &rows {
            if r.library.contains(['\t', '\n']) {
                return Err(format!(
                    "library name {:?} holds a tab or a new line",
                    r.library
                ));
            }
            let size = r.size.map_or(String::new(), |s| s.to_string());
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.library,
                r.unpaired_reads,
                r.pairs,
                r.secondary_or_supplementary,
                r.unmapped,
                r.unpaired_duplicates,
                r.pair_duplicates,
                r.optical,
                metric_double(r.percent),
                size
            );
        }
    }
    out.push('\n');
    let mut histograms: Vec<(&str, BTreeMap<i64, f64>)> = Vec::new();
    if rows.len() == 1
        && let Some(h) = roi(&rows[0])
    {
        histograms.push(("CoverageMult", h));
    }
    for (label, h) in [
        ("all_sets", &marks.all_sets),
        ("optical_sets", &marks.optical_sets),
        ("non_optical_sets", &marks.non_optical_sets),
    ] {
        histograms.push((label, h.clone()));
    }
    // Picard adds them in this order: all, optical, non-optical.
    let order = |label: &str| match label {
        "CoverageMult" => 0,
        "all_sets" => 1,
        "optical_sets" => 2,
        _ => 3,
    };
    histograms.sort_by_key(|(label, _)| order(label));
    histograms.retain(|(_, h)| !h.is_empty());
    if !histograms.is_empty() {
        let bin = if histograms[0].0 == "CoverageMult" {
            "BIN"
        } else {
            "set_size"
        };
        out.push_str("## HISTOGRAM\tjava.lang.Double\n");
        out.push_str(bin);
        for (label, _) in &histograms {
            out.push('\t');
            out.push_str(label);
        }
        out.push('\n');
        let mut keys: Vec<i64> = histograms
            .iter()
            .flat_map(|(_, h)| h.keys().copied())
            .collect();
        keys.sort_unstable();
        keys.dedup();
        for key in keys {
            out.push_str(&double_string(key as f64));
            for (_, h) in &histograms {
                out.push('\t');
                out.push_str(&metric_double(h.get(&key).copied().unwrap_or(0.0)));
            }
            out.push('\n');
        }
    }
    out.push('\n');
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn library_size_matches_picard() {
        // From GATK 4.7.0.0 on 2820 pairs with 828 duplicates.
        assert_eq!(library_size(2820, 2820 - 828).unwrap(), Some(3807));
        assert_eq!(library_size(10, 10).unwrap(), None);
    }
}
