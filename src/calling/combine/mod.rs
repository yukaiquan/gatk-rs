//! General CombineGVCFs: merge per-sample (or already combined) GVCFs into one
//! multi-sample GVCF, following GATK 4.7's ReferenceConfidenceVariantContextMerger.
//!
//! - Records are emitted at every position where any input record starts or
//!   the position after any input record ends, so reference blocks are split
//!   at the union of all inputs' boundaries.
//! - Every position covered by a variant record (including positions inside
//!   a deletion that started earlier) gets its own merged record; a spanning
//!   variant's ALT alleles become `*`.
//! - Alleles are merged against the longest REF; PL and AD are remapped, with
//!   alleles absent from a sample mapped to its `<NON_REF>`.
//! - INFO DP sums the variant records' DP and the reference blocks' MIN_DP;
//!   RAW_MQandDP is summed; other numeric annotations take the median.
//! - Genotypes are written as no-calls; QUAL is missing.

mod format;
mod info;
mod merger;
mod pieces;
mod queue;
mod sample;
mod site;
mod walk;

use super::gvcf::{GvcfReader, merge_intervals};
use super::info::InfoTypes;
use super::io::{Error, Interval, Reference};
use super::vcfout::VcfWriter;
pub(super) use info::sample_depth;
use merger::{Column, Merger};
use pieces::Cutter;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// A contig and a 0-based position on it.
type Place = (usize, i64);

pub struct CombineConfig {
    pub reference: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub intervals: Option<Vec<Interval>>,
    /// Worker threads; the output does not depend on it.
    pub threads: usize,
    /// Write an index beside a compressed output.
    pub index: bool,
}

pub fn run(cfg: &CombineConfig, command: Option<&str>) -> Result<(), Error> {
    let mut reference = Reference::open(&cfg.reference)?;
    let open = |p: &PathBuf| GvcfReader::open(p, 1);
    let mut readers: Vec<GvcfReader> = cfg.inputs.iter().map(open).collect::<Result<_, _>>()?;
    let intervals = GvcfReader::agree(&mut readers, &mut reference, cfg.intervals.as_deref())?;
    let intervals = intervals.as_deref().map(merge_intervals);
    if let Some(iv) = &intervals {
        for r in &mut readers {
            r.restrict(iv)?;
        }
    }
    let mut columns: Vec<Column> = Vec::new();
    for (input, r) in readers.iter().enumerate() {
        let samples = r.samples.iter().enumerate();
        columns.extend(samples.map(|(col, name)| Column::new(input, col, name.clone())));
    }
    columns.sort_by(|a, b| a.name.cmp(&b.name));
    for w in columns.windows(2) {
        if w[0].name == w[1].name {
            return Err(format!(
                "sample {} appears in more than one input. If its GVCF is split by contig, \
                 combine the files of one contig at a time",
                w[0].name
            )
            .into());
        }
    }
    let contigs = &reference.contigs;
    let header = super::header::combine_gvcfs(
        &readers,
        contigs,
        columns.iter().map(|c| c.name.as_str()),
        command,
    )?;
    let inputs: Vec<usize> = readers.iter().map(|r| r.samples.len()).collect();
    let mut out = VcfWriter::create(&cfg.output, &header, contigs, cfg.index)?;
    let level = out.compressed().then_some(COMPRESSION);
    let types = Arc::new(InfoTypes::read(readers.iter().flat_map(|r| &r.meta)));
    let mut mergers: Vec<Merger> = Vec::new();
    for _ in 0..cfg.threads.max(1) {
        let reference = reference.reopen()?;
        mergers.push(Merger::new(
            reference,
            contigs,
            level,
            &inputs,
            &columns,
            types.clone(),
        ));
    }
    let records = (SEGMENT_COLUMNS / columns.len().max(1))
        .clamp(256, 8192)
        .max(4 * inputs.len());
    let mut cutter = Cutter::new(readers, intervals, records)?;
    pieces::run_pieces(&mut cutter, &mut mergers, &mut out)?;
    if cutter.crossed() {
        eprintln!(
            "warning: -L cuts through records on one contig and goes on to the next. As in GATK, \
             samples keep the cut records there until their next record starts, and GenotypeGVCFs \
             may not accept the file. Combine one contig at a time to avoid this."
        );
    }
    out.finish()
}

/// Compression level of the output. At this level a cohort GVCF is still
/// smaller than GATK's, and compressing no longer takes most of the time.
const COMPRESSION: u32 = 3;

/// About how many sample columns one piece of the merge holds. With many
/// inputs it holds more, since each piece repeats a record of every input.
const SEGMENT_COLUMNS: usize = 160_000;

pub fn input_list(path: &Path) -> Result<Vec<PathBuf>, Error> {
    let s = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(s.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(PathBuf::from)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_depth_of_zero_is_written_as_in_gatk() {
        // Lines GATK 4.7.0.0 gives for the same files: the INFO DP of 0 stays
        // out, unless a record that starts there has it in its own INFO.
        let dir = std::env::temp_dir().join(format!("gatkrs-{}-depth0", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            path
        };
        let reference = file("r.fa", format!(">1\n{}\n", "A".repeat(60)));
        file("r.fa.fai", "1\t60\t3\t60\t61\n".into());
        file("r.dict", "@HD\tVN:1.6\n@SQ\tSN:1\tLN:60\n".into());
        let gvcf = |sample: &str, records: &str| {
            let head = "##fileformat=VCFv4.2\n\
                ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
            file(
                &format!("{sample}.g.vcf"),
                format!("{head}{sample}\n{records}"),
            )
        };
        let block = "1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=60\tGT:DP:GQ:MIN_DP:PL\t0/0:0:0:0:0,0,0\n";
        let tail = "GT:GQ:PL\t./.:0:0,0,0,0,0,0\n";
        let sites = format!(
            "1\t10\t.\tA\tC,<NON_REF>\t0\t.\t.\t{tail}1\t20\t.\tA\tC,<NON_REF>\t0\t.\tDP=0\t{tail}"
        );
        let cfg = CombineConfig {
            reference,
            inputs: vec![gvcf("s1", block), gvcf("s2", &sites)],
            output: dir.join("out.g.vcf"),
            intervals: None,
            threads: 1,
            index: true,
        };
        run(&cfg, Some("test")).unwrap();
        let out = std::fs::read_to_string(&cfg.output).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        let info: Vec<_> = out
            .lines()
            .filter(|l| !l.starts_with('#') && l.contains("C,<NON_REF>"))
            .map(|l| l.split('\t').nth(7).unwrap())
            .collect();
        assert_eq!(info, [".", "DP=0"]);
    }
}
