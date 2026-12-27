//! Bounded single-sample sequential or indexed BAM/reference pileup.
use crate::{Failure, bam::Bam, reference::Reference};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{BufReader, Write},
    path::Path,
};
const LIMIT: u64 = 2_000_000;
pub fn run(args: &[String]) -> Result<(), Failure> {
    let (filters, args) = crate::bam::filters::ReadFilters::parse(args)?;
    let (mut input, mut output, mut reference_path) = (None, None, None);
    let mut intervals = Vec::new();
    let mut intervals_requested = false;
    let mut i = 0;
    while i < args.len() {
        if matches!(args[i].as_str(), "-L" | "--intervals") {
            intervals_requested = true;
            i += 1;
            let value = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing interval value"))?;
            intervals.extend(crate::interval::from_argument(value)?);
            i += 1;
            continue;
        }
        let slot = match args[i].as_str() {
            "-I" | "--input" => &mut input,
            "-O" | "--output" => &mut output,
            "-R" | "--reference" => &mut reference_path,
            other => return Err(Failure::cli(format!("unsupported Pileup option: {other}"))),
        };
        i += 1;
        let value = args
            .get(i)
            .filter(|v| !v.is_empty() && !v.starts_with('-'))
            .ok_or_else(|| Failure::cli("missing argument value"))?;
        if slot.replace(value).is_some() {
            return Err(Failure::cli("duplicate Pileup argument"));
        }
        i += 1;
    }
    let input = input.ok_or_else(|| Failure::cli("Pileup requires input"))?;
    let output = output.ok_or_else(|| Failure::cli("Pileup requires output"))?;
    if intervals_requested && intervals.is_empty() {
        return Err(Failure::malformed("Pileup interval collection is empty"));
    }
    if [Some(input), Some(output), reference_path]
        .into_iter()
        .flatten()
        .any(|s| s.contains("://"))
    {
        return Err("only local paths are supported".into());
    }
    let mut bam = Bam::new(BufReader::new(
        File::open(input).map_err(|e| e.to_string())?,
    ))?;
    crate::bam::header::samples(std::io::Cursor::new(bam.text.as_bytes()))?;
    let mut groups = HashSet::new();
    let mut samples = HashSet::new();
    for line in bam.text.lines().filter(|l| l.starts_with("@RG\t")) {
        let fields: Vec<_> = line.split('\t').collect();
        let id = fields
            .iter()
            .find_map(|s| s.strip_prefix("ID:"))
            .ok_or("RG lacks ID")?;
        let sample = fields
            .iter()
            .find_map(|s| s.strip_prefix("SM:"))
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
    let mut reference = reference_path
        .map(|p| Reference::open(Path::new(p)))
        .transpose()?;
    if let Some(reference) = &reference
        && (reference.entries.len() != bam.references.len()
            || reference
                .entries
                .iter()
                .zip(&bam.references)
                .any(|(a, b)| a.name != b.name || a.length != b.length as u64))
    {
        return Err("BAM and reference dictionaries must agree exactly".into());
    }
    let references = bam
        .references
        .iter()
        .map(|r| crate::bam::Reference {
            name: r.name.clone(),
            length: r.length,
        })
        .collect::<Vec<_>>();
    let regions = if intervals.is_empty() {
        None
    } else {
        let dictionary = references
            .iter()
            .map(|r| (r.name.clone(), r.length))
            .collect();
        Some(crate::interval::IntervalSet::new(intervals).resolve(&dictionary)?)
    };
    let mut loci: BTreeMap<(usize, u64), Vec<(u8, u8)>> = BTreeMap::new();
    let mut visited = 0u64;
    let mut previous = None;
    let mut accumulate = |read: &crate::bam::Record| -> Result<(), Failure> {
        if !filters.allows(read)
            || !read.well_formed(&references)
            || read.flags & (4 | 256 | 512 | 1024) != 0
            || read.reference < 0
            || read.position < 0
        {
            return Ok(());
        }
        if !read
            .read_group
            .as_ref()
            .is_some_and(|rg| groups.contains(rg))
        {
            return Err("Pileup read group is absent from header".into());
        }
        let key = (read.reference as usize, read.position as u64 + 1);
        if previous.is_some_and(|p| p > key) {
            return Err("Pileup requires coordinate-sorted passing reads".into());
        }
        previous = Some(key);
        let mut pos = key.1;
        let mut query = 0usize;
        for &(length, op) in &read.cigar {
            let length = u64::from(length);
            match op {
                0 | 2 | 7 | 8 => {
                    if op == 2 && (query == 0 || query == read.bases.len()) {
                        return Err("pileup read starts or ends with deletion".into());
                    }
                    visited = visited
                        .checked_add(length)
                        .ok_or("pileup length overflow")?;
                    if visited > LIMIT {
                        return Err(
                            "Pileup exceeds two million reference-position contributions".into(),
                        );
                    }
                    if pos + length - 1 > references[key.0].length as u64 {
                        return Err("Pileup alignment exceeds contig length".into());
                    }
                    for _ in 0..length {
                        if !read.inside_adapter(pos as i64)
                            && regions.as_ref().is_none_or(|r| {
                                r.overlaps(&references[key.0].name, pos as i32, pos as i32)
                            })
                        {
                            let entries = loci.entry((key.0, pos)).or_default();
                            if op != 2 {
                                entries.push((
                                    *read.bases.get(query).ok_or("CIGAR exceeds sequence")?,
                                    *read.qualities.get(query).ok_or("CIGAR exceeds qualities")?,
                                ));
                            }
                        }
                        if op != 2 {
                            query += 1;
                        }
                        pos += 1;
                    }
                }
                1 | 4 => {
                    query = query
                        .checked_add(length as usize)
                        .ok_or("CIGAR query overflow")?
                }
                5 | 6 => {}
                _ => return Err("unsupported pileup CIGAR operation".into()),
            }
        }
        Ok(())
    };
    if let Some(regions) = &regions {
        let index = crate::bam::index::BamIndex::adjacent(Path::new(input), references.len())?;
        index.visit(&mut bam, regions, &mut accumulate)?;
    } else {
        while let Some(read) = bam.next_record()? {
            accumulate(&read)?;
        }
    }
    let mut rendered = Vec::new();
    let mut cache: Option<(usize, u64, Vec<u8>)> = None;
    for ((contig, pos), values) in loci {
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
        write!(
            &mut rendered,
            "{} {pos} {} ",
            bam.references[contig].name, base as char
        )
        .map_err(|e| e.to_string())?;
        rendered.extend(values.iter().map(|v| v.0));
        rendered.push(b' ');
        rendered.extend(values.iter().map(|v| v.1 + 33));
        rendered.extend_from_slice(b" \n");
        if rendered.len() > 64 * 1024 * 1024 {
            return Err("Pileup output exceeds 64 MiB".into());
        }
    }
    File::create(output)
        .and_then(|mut f| f.write_all(&rendered))
        .map_err(|e| format!("cannot write pileup: {e}"))?;
    Ok(())
}
