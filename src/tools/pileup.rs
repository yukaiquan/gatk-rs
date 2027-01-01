//! Pileup: the bases and qualities of one sample over each reference position.
use crate::{
    Failure,
    bam::{self, Bam, Record, filters::ReadFilters},
    interval::{self, IntervalSet},
    options::once,
    reference::Reference,
};
use gatk_rust::calling::files;
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{BufReader, Write},
    path::Path,
};

const LIMIT: u64 = 2_000_000;
const MAX_OUTPUT: usize = 64 * 1024 * 1024;

struct Options {
    filters: ReadFilters,
    input: String,
    output: String,
    reference: Option<String>,
    intervals: Vec<interval::Interval>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, Failure> {
        let (filters, args) = ReadFilters::parse(args)?;
        let (mut input, mut output, mut reference) = (None, None, None);
        let mut intervals = Vec::new();
        let mut has_intervals = false;
        let mut i = 0;
        while i < args.len() {
            let key = args[i].as_str();
            let value = args.get(i + 1);
            i += 2;
            let slot = match key {
                "-L" | "--intervals" => {
                    has_intervals = true;
                    let value = value.ok_or_else(|| Failure::cli("missing interval value"))?;
                    intervals.extend(interval::from_argument(value)?);
                    continue;
                }
                "-I" | "--input" => &mut input,
                "-O" | "--output" => &mut output,
                "-R" | "--reference" => &mut reference,
                other => return Err(Failure::cli(format!("unsupported Pileup option: {other}"))),
            };
            let value = value
                .filter(|v| !v.is_empty() && !v.starts_with('-'))
                .ok_or_else(|| Failure::cli("missing argument value"))?;
            once(slot, value.to_string(), "duplicate Pileup argument")?;
        }
        let input = input.ok_or_else(|| Failure::cli("Pileup requires input"))?;
        let output = output.ok_or_else(|| Failure::cli("Pileup requires output"))?;
        if has_intervals && intervals.is_empty() {
            return Err(Failure::malformed("Pileup interval collection is empty"));
        }
        let paths = [Some(&input), Some(&output), reference.as_ref()];
        if paths.into_iter().flatten().any(|s| s.contains("://")) {
            return Err("only local paths are supported".into());
        }
        Ok(Self {
            filters,
            input,
            output,
            reference,
            intervals,
        })
    }
}

pub fn run(args: &[String]) -> Result<(), Failure> {
    let options = Options::parse(args)?;
    files::check_whole(Path::new(&options.input))?;
    let file = File::open(&options.input).map_err(|e| format!("{}: {e}", options.input))?;
    let mut bam = Bam::new(BufReader::new(file))?;
    bam::header::samples(std::io::Cursor::new(bam.text.as_bytes()))?;
    let read_groups = read_groups(&bam.text)?;
    let reference = options
        .reference
        .as_ref()
        .map(|path| open_reference(Path::new(path), &bam.references))
        .transpose()?;
    let references = bam.references.clone();
    let regions = if options.intervals.is_empty() {
        None
    } else {
        let dictionary = references
            .iter()
            .map(|r| (r.name.clone(), r.length))
            .collect();
        Some(IntervalSet::new(options.intervals).resolve(&dictionary)?)
    };
    let mut loci = Loci {
        filters: options.filters,
        read_groups,
        references: &references,
        regions: regions.as_ref(),
        loci: BTreeMap::new(),
        visited: 0,
        previous: None,
    };
    if let Some(regions) = &regions {
        let index = bam::index::BamIndex::adjacent(Path::new(&options.input), references.len())?;
        index.visit(&mut bam, regions, |read| loci.add(read))?;
    } else {
        while let Some(read) = bam.next_record()? {
            loci.add(&read)?;
        }
    }
    let text = loci.render(reference)?;
    Ok(files::write(Path::new(&options.output), &text)?)
}

/// The read groups of the header, which must all belong to one sample.
fn read_groups(header: &str) -> Result<HashSet<Vec<u8>>, Failure> {
    let mut groups = HashSet::new();
    let mut samples = HashSet::new();
    for line in header.lines().filter(|l| l.starts_with("@RG\t")) {
        let tag = |key: &str| line.split('\t').find_map(|s| s.strip_prefix(key));
        let id = tag("ID:").ok_or("RG lacks ID")?;
        let sample = tag("SM:")
            .filter(|s| !s.is_empty())
            .ok_or("Pileup requires named samples")?;
        if !id.is_ascii() || !groups.insert(id.as_bytes().to_vec()) {
            return Err("Pileup requires unique ASCII read-group IDs".into());
        }
        samples.insert(sample);
    }
    if samples.len() != 1 {
        return Err("Pileup currently requires exactly one named sample".into());
    }
    Ok(groups)
}

fn open_reference(path: &Path, contigs: &[bam::Reference]) -> Result<Reference, Failure> {
    let reference = Reference::open(path)?;
    if reference.entries.len() != contigs.len()
        || reference
            .entries
            .iter()
            .zip(contigs)
            .any(|(a, b)| a.name != b.name || a.length != b.length as u64)
    {
        return Err("BAM and reference dictionaries must agree exactly".into());
    }
    Ok(reference)
}

/// The bases and qualities collected so far.
struct Loci<'a> {
    filters: ReadFilters,
    read_groups: HashSet<Vec<u8>>,
    references: &'a [bam::Reference],
    regions: Option<&'a IntervalSet>,
    /// By contig number and position. A position with deletions only has an empty list.
    loci: BTreeMap<(usize, u64), Vec<(u8, u8)>>,
    /// Reference bases looked at.
    visited: u64,
    /// Where the last read started.
    previous: Option<(usize, u64)>,
}

impl Loci<'_> {
    fn add(&mut self, read: &Record) -> Result<(), Failure> {
        if !self.filters.allows(read)
            || !read.well_formed(self.references)
            || read.flags & (4 | 256 | 512 | 1024) != 0
            || read.reference < 0
            || read.position < 0
        {
            return Ok(());
        }
        let group = read.read_group.as_ref();
        if !group.is_some_and(|rg| self.read_groups.contains(rg)) {
            return Err("Pileup read group is absent from header".into());
        }
        let (contig, mut pos) = (read.reference as usize, read.position as u64 + 1);
        if self.previous.is_some_and(|p| p > (contig, pos)) {
            return Err("Pileup requires coordinate-sorted passing reads".into());
        }
        self.previous = Some((contig, pos));
        let mut query = 0usize;
        for &(length, op) in &read.cigar {
            match op {
                0 | 2 | 7 | 8 => {
                    let deletion = op == 2;
                    if deletion && (query == 0 || query == read.bases.len()) {
                        return Err("pileup read starts or ends with deletion".into());
                    }
                    self.check_span(contig, pos, u64::from(length))?;
                    for _ in 0..length {
                        self.add_base(read, contig, pos, (!deletion).then_some(query))?;
                        query += usize::from(!deletion);
                        pos += 1;
                    }
                }
                1 | 4 => {
                    query = query
                        .checked_add(length as usize)
                        .ok_or("CIGAR query overflow")?;
                }
                5 | 6 => {}
                _ => return Err("unsupported pileup CIGAR operation".into()),
            }
        }
        Ok(())
    }

    fn check_span(&mut self, contig: usize, pos: u64, length: u64) -> Result<(), Failure> {
        self.visited = self
            .visited
            .checked_add(length)
            .ok_or("pileup length overflow")?;
        if self.visited > LIMIT {
            return Err("Pileup exceeds two million reference-position contributions".into());
        }
        if pos + length - 1 > self.references[contig].length as u64 {
            return Err("Pileup alignment exceeds contig length".into());
        }
        Ok(())
    }

    /// Add base number `query` of the read, or its deletion, at `pos`.
    fn add_base(
        &mut self,
        read: &Record,
        contig: usize,
        pos: u64,
        query: Option<usize>,
    ) -> Result<(), Failure> {
        let name = &self.references[contig].name;
        if read.inside_adapter(pos as i64)
            || self
                .regions
                .is_some_and(|r| !r.overlaps(name, pos as i32, pos as i32))
        {
            return Ok(());
        }
        let entries = self.loci.entry((contig, pos)).or_default();
        if let Some(query) = query {
            entries.push((
                *read.bases.get(query).ok_or("CIGAR exceeds sequence")?,
                *read.qualities.get(query).ok_or("CIGAR exceeds qualities")?,
            ));
        }
        Ok(())
    }

    /// One line per position: contig, position, reference base, bases and qualities.
    fn render(self, mut reference: Option<Reference>) -> Result<Vec<u8>, Failure> {
        let mut text = Vec::new();
        // The stretch of the reference around the current position.
        let mut cache: Option<(usize, u64, Vec<u8>)> = None;
        for ((contig, pos), values) in self.loci {
            let base = if let Some(reference) = &mut reference {
                if cache.as_ref().is_none_or(|(c, start, b)| {
                    *c != contig || pos < *start || pos >= *start + b.len() as u64
                }) {
                    let end = (pos + 65535).min(reference.entries[contig].length);
                    cache = Some((contig, pos, reference.fetch(contig, pos, end)?));
                }
                let (_, start, bases) = cache.as_ref().expect("reference cache");
                bases[(pos - start) as usize]
            } else {
                b'N'
            };
            let name = &self.references[contig].name;
            write!(text, "{name} {pos} {} ", base as char).map_err(|e| e.to_string())?;
            text.extend(values.iter().map(|v| v.0));
            text.push(b' ');
            text.extend(values.iter().map(|v| v.1 + 33));
            text.extend_from_slice(b" \n");
            if text.len() > MAX_OUTPUT {
                return Err("Pileup output exceeds 64 MiB".into());
            }
        }
        Ok(text)
    }
}
