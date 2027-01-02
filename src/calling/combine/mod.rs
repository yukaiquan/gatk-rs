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
pub(super) mod info;
mod merger;
mod pieces;
mod queue;
pub(super) mod record;
mod sample;
pub(super) mod site;
mod sweep;
mod walk;

use super::files::check_output;
use super::gvcf::{GvcfReader, Rec, merge_intervals};
use super::info::InfoTypes;
use super::io::{Contig, Error, Interval, Reference};
use super::progress::Progress;
use super::vcfout::{Shape, VcfWriter};
use merger::{Column, Merger};
use pieces::Cutter;
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

/// A contig and a 0-based position on it.
type Place = (usize, i64);

#[derive(Default)]
pub struct CombineConfig {
    pub reference: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub intervals: Option<Vec<Interval>>,
    /// Worker threads; the output does not depend on it.
    pub threads: usize,
    /// Write an index beside a compressed output.
    pub index: bool,
    /// What is left out of the output.
    pub shape: Shape,
    /// End blocks before every multiple of this, 0 for none (GATK
    /// `--break-bands-at-multiples-of`).
    pub break_at: i64,
    /// Tell on standard error how far the run is, this often.
    pub progress: Option<Duration>,
}

/// Several GVCFs opened to be merged.
pub(super) struct Inputs {
    pub reference: Reference,
    /// Sorted by name.
    columns: Vec<Column>,
    /// For each input, the number of its samples' group; see [`group`].
    groups: Vec<usize>,
    readers: Vec<GvcfReader>,
    /// Sorted and merged.
    pub intervals: Option<Vec<Interval>>,
    types: Arc<InfoTypes>,
}

impl Inputs {
    pub fn open(
        reference: &Path,
        inputs: &[PathBuf],
        intervals: Option<&[Interval]>,
    ) -> Result<Self, Error> {
        let mut reference = Reference::open(reference)?;
        let open = |p: &PathBuf| GvcfReader::open(p, 1);
        let mut readers: Vec<GvcfReader> = inputs.iter().map(open).collect::<Result<_, _>>()?;
        let intervals = GvcfReader::agree(&mut readers, &mut reference, intervals)?;
        let intervals = intervals.as_deref().map(merge_intervals);
        if let Some(iv) = &intervals {
            for r in &mut readers {
                r.restrict(iv)?;
            }
            GvcfReader::warn_unindexed(&readers);
        }
        let (groups, lists) = group(&readers)?;
        let mut columns: Vec<Column> = Vec::new();
        for (group, samples) in lists.iter().enumerate() {
            let samples = samples.iter().enumerate();
            columns.extend(samples.map(|(col, name)| Column::new(group, col, name.clone())));
        }
        columns.sort_by(|a, b| a.name.cmp(&b.name));
        let types = Arc::new(InfoTypes::read(readers.iter().flat_map(|r| &r.meta)));
        Ok(Self {
            reference,
            columns,
            groups,
            readers,
            intervals,
            types,
        })
    }

    pub fn contigs(&self) -> &[Contig] {
        &self.reference.contigs
    }

    /// The samples, in order.
    pub fn samples(&self) -> impl Iterator<Item = &str> {
        self.columns.iter().map(|c| c.name.as_str())
    }

    /// The header of the merged GVCF.
    pub fn header(&self, command: Option<&str>) -> Result<String, Error> {
        super::header::combine_gvcfs(&self.readers, self.contigs(), self.samples(), command)
    }

    /// One merger for each thread.
    fn mergers(
        &self,
        threads: usize,
        level: Option<u32>,
        shape: &Shape,
        bp: bool,
    ) -> Result<Vec<Merger>, Error> {
        let one = |_| {
            Ok(Merger::new(
                self.reference.reopen()?,
                self.contigs(),
                (level, shape.clone()),
                bp,
                self.groups.iter().max().map_or(0, |n| n + 1),
                &self.columns,
                self.types.clone(),
            ))
        };
        (0..threads.max(1)).map(one).collect()
    }

    fn cutter(self, break_at: i64) -> Result<Cutter, Error> {
        let records = (SEGMENT_COLUMNS / self.columns.len().max(1))
            .clamp(256, 8192)
            .max(16 * self.readers.len());
        Cutter::new(self.readers, self.groups, self.intervals, break_at, records)
    }

    /// Merge the inputs and do `work` on every merged record that has an ALT to
    /// genotype, one thread per worker. `write` gets what comes of them in order.
    /// The fast way does not take every input: `false` means that it is to be
    /// done again, from the start, without `fast`.
    pub fn sites<W: Send, R: Send>(
        self,
        fast: bool,
        workers: Vec<W>,
        work: impl Fn(&mut W, &Rec) -> Result<Option<R>, Error> + Sync,
        write: impl FnMut(R) -> Result<(), Error>,
    ) -> Result<bool, Error> {
        let mergers = self.mergers(workers.len(), None, &Shape::default(), false)?;
        let mut workers: Vec<(Merger, W)> = mergers.into_iter().zip(workers).collect();
        if fast {
            let intervals = self.intervals.as_deref();
            return match sweep::sweep(
                self.readers,
                self.groups,
                intervals,
                &mut workers,
                work,
                write,
            ) {
                Err(e) if e.is::<sweep::Unusual>() => Ok(false),
                done => done.map(|()| true),
            };
        }
        self.records(false, &mut workers, work, write)?;
        Ok(true)
    }

    /// As [`Self::sites`], with every merged record.
    pub fn lines<W: Send, R: Send>(
        self,
        workers: Vec<W>,
        work: impl Fn(&mut W, &Rec) -> Result<Option<R>, Error> + Sync,
        write: impl FnMut(R) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let mergers = self.mergers(workers.len(), None, &Shape::default(), false)?;
        let mut workers: Vec<(Merger, W)> = mergers.into_iter().zip(workers).collect();
        self.records(true, &mut workers, work, write)
    }

    fn records<W: Send, R: Send>(
        self,
        all: bool,
        workers: &mut [(Merger, W)],
        work: impl Fn(&mut W, &Rec) -> Result<Option<R>, Error> + Sync,
        mut write: impl FnMut(R) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let on_piece = |(merger, w): &mut (Merger, W), piece| {
            let mut made = Vec::new();
            let spent = merger.sites(piece, all, |rec| {
                made.extend(work(w, rec)?);
                Ok(())
            })?;
            Ok(pieces::Done { made, spent })
        };
        let mut cutter = self.cutter(0)?;
        pieces::run_pieces(&mut cutter, workers, on_piece, |made| {
            made.into_iter().try_for_each(&mut write)
        })?;
        warn_crossed(&cutter);
        Ok(())
    }
}

/// The samples that the inputs are of: inputs with the same ones, such as those of one
/// sample for each contig, are one group, and a record of one of them follows on those of
/// the others. Returns the group of each input, and the samples of each group.
fn group(readers: &[GvcfReader]) -> Result<(Vec<usize>, Vec<Vec<String>>), Error> {
    let mut lists: Vec<Vec<String>> = Vec::new();
    let mut found: HashMap<&[String], usize> = HashMap::new();
    let mut names: HashMap<&str, usize> = HashMap::new();
    let mut groups = Vec::with_capacity(readers.len());
    for r in readers {
        let group = *found.entry(&r.samples).or_insert(lists.len());
        groups.push(group);
        if group < lists.len() {
            continue;
        }
        for name in &r.samples {
            if names.insert(name, group).is_some() {
                return Err(format!(
                    "sample {name} appears in inputs that differ in their other samples, or in \
                     their order"
                )
                .into());
            }
        }
        lists.push(r.samples.clone());
    }
    Ok((groups, lists))
}

fn warn_crossed(cutter: &Cutter) {
    if cutter.crossed() {
        eprintln!(
            "warning: -L cuts through records on one contig and goes on to the next. As in GATK, \
             samples keep the cut records there until their next record starts, and GenotypeGVCFs \
             may not accept the file. Combine one contig at a time to avoid this."
        );
    }
}

pub fn run(cfg: &CombineConfig, command: Option<&str>) -> Result<(), Error> {
    check_output(&cfg.output, read(&cfg.reference, &cfg.inputs))?;
    let inputs = Inputs::open(&cfg.reference, &cfg.inputs, cfg.intervals.as_deref())?;
    let header = inputs.header(command)?;
    let progress = cfg.progress.map(|every| {
        let spans = inputs.intervals.as_deref().unwrap_or_default();
        Arc::new(Progress::start(every, inputs.contigs(), spans))
    });
    let mut out = VcfWriter::create(
        &cfg.output,
        &header,
        inputs.contigs(),
        cfg.index,
        &cfg.shape,
    )?;
    out = out.tracked(progress);
    let level = out.compressed().then_some(COMPRESSION);
    let mut mergers = inputs.mergers(cfg.threads, level, &cfg.shape, cfg.break_at == 1)?;
    let mut cutter = inputs.cutter(cfg.break_at)?;
    pieces::run_pieces(&mut cutter, &mut mergers, Merger::merge, |x| out.append(&x))?;
    warn_crossed(&cutter);
    out.finish()
}

/// All the files that a run reads.
pub(super) fn read<'a>(
    reference: &'a Path,
    inputs: &'a [PathBuf],
) -> impl Iterator<Item = &'a Path> {
    std::iter::once(reference).chain(inputs.iter().map(PathBuf::as_path))
}

/// Compression level of the output. At this level a cohort GVCF is still
/// smaller than GATK's, and compressing no longer takes most of the time.
const COMPRESSION: u32 = 2;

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

/// Whether a file reads as a list of paths and not as a GVCF: plain text whose first
/// line, blank lines and comments aside, is neither a header line nor split by tabs.
/// Pipes are left alone, since looking would take away their first bytes.
pub fn names_files(path: &Path) -> bool {
    if !std::fs::metadata(path).is_ok_and(|m| m.is_file()) {
        return false;
    }
    let mut head = Vec::new();
    let read = std::fs::File::open(path).and_then(|f| f.take(1 << 16).read_to_end(&mut head));
    if read.is_err() {
        return false;
    }
    let mut lines = head.split(|&b| b == b'\n').map(<[u8]>::trim_ascii);
    let first = lines.find(|l| {
        let comment = l.starts_with(b"#") && !l.starts_with(b"##") && !l.starts_with(b"#CHROM");
        !l.is_empty() && !comment
    });
    first.is_some_and(|l| l[0] != b'#' && !l.iter().any(u8::is_ascii_control))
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
            ..Default::default()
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
