//! Bounded site selection. Subset/interval metadata ordering follows pinned HTSJDK.
use crate::{Failure, VcfEvent, variant_properties::Properties, visit_vcf};
use std::{
    collections::HashSet,
    io::{BufReader, Cursor, Read},
    path::PathBuf,
};
const LIMIT: usize = 64 * 1024 * 1024;
const TYPES: &[&str] = &["SNP", "INDEL", "MNP", "MIXED", "SYMBOLIC", "NO_VARIATION"];

#[cfg(test)]
thread_local! { static SCANS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) }; }
pub fn run(args: &[String]) -> Result<(), Failure> {
    if args.iter().any(|s| s == "--rust-split-types") {
        return split_types(args);
    }
    run_inner(args, None)
}
fn run_inner(
    args: &[String],
    mut indel: Option<&mut crate::select_stream::Stage>,
) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let mut reference_path = None;
    let (mut include, mut exclude) = (HashSet::new(), HashSet::new());
    let (mut index, mut provenance, mut filtered, mut restriction) = (None, None, None, None);
    let (mut sites_only, mut nonvariants) = (None, None);
    let mut ignore_non_ref = None;
    let mut selected_samples = HashSet::new();
    let mut regions = Vec::new();
    let mut exclusions = Vec::new();
    let (mut keep_ac, mut keep_dp) = (None, None);
    let mut remove_unused = None;
    let mut filtered_nocall = None;
    let mut stream_output = None;
    let (mut min_indel, mut max_indel) = (None, None);
    let (mut keep_ids, mut remove_ids) = (
        crate::id_selection::IdSet::default(),
        crate::id_selection::IdSet::default(),
    );
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        i += 1;
        if !matches!(
            key,
            "-R" | "--reference"
                | "-V"
                | "--variant"
                | "-O"
                | "--output"
                | "-select-type"
                | "--select-type-to-include"
                | "-xl-select-type"
                | "--select-type-to-exclude"
                | "-OVI"
                | "--create-output-variant-index"
                | "--add-output-vcf-command-line"
                | "--exclude-filtered"
                | "--sites-only-vcf-output"
                | "--exclude-non-variants"
                | "--ignore-non-ref-in-types"
                | "-sn"
                | "--sample-name"
                | "-L"
                | "--intervals"
                | "-XL"
                | "--exclude-intervals"
                | "--keep-original-ac"
                | "--keep-original-dp"
                | "--remove-unused-alternates"
                | "--rust-stream-output"
                | "--set-filtered-gt-to-nocall"
                | "--restrict-alleles-to"
                | "--min-indel-size"
                | "--max-indel-size"
                | "-ids"
                | "--keep-ids"
                | "-xl-ids"
                | "--exclude-ids"
        ) {
            return Err(Failure::cli(format!(
                "unsupported SelectVariants option: {key}"
            )));
        }
        let value = if matches!(
            key,
            "--exclude-filtered"
                | "--sites-only-vcf-output"
                | "--exclude-non-variants"
                | "--ignore-non-ref-in-types"
                | "--keep-original-ac"
                | "--keep-original-dp"
                | "--remove-unused-alternates"
                | "--rust-stream-output"
                | "--set-filtered-gt-to-nocall"
        ) && args.get(i).is_none_or(|v| v.starts_with('-'))
        {
            "true"
        } else {
            let value = args
                .get(i)
                .ok_or_else(|| Failure::cli("missing selection argument"))?;
            i += 1;
            value.as_str()
        };
        match key {
            "-R" | "--reference" => {
                if reference_path.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate reference"));
                }
            }
            "-L" | "--intervals" => regions.extend(crate::interval::from_argument(value)?),
            "-XL" | "--exclude-intervals" => {
                exclusions.extend(crate::interval::from_argument(value)?)
            }
            "-sn" | "--sample-name" => {
                selected_samples.insert(value.to_owned());
            }
            "-ids" | "--keep-ids" => keep_ids.add_argument(value)?,
            "-xl-ids" | "--exclude-ids" => remove_ids.add_argument(value)?,
            "-V" | "--variant" | "-O" | "--output" => {
                let slot = if matches!(key, "-V" | "--variant") {
                    &mut input
                } else {
                    &mut output
                };
                if slot.replace(PathBuf::from(value)).is_some() {
                    return Err(Failure::cli("duplicate path"));
                }
            }
            "-select-type"
            | "--select-type-to-include"
            | "-xl-select-type"
            | "--select-type-to-exclude" => {
                if !TYPES.contains(&value) {
                    return Err(Failure::cli("unknown variant type"));
                }
                let set = if matches!(key, "-select-type" | "--select-type-to-include") {
                    &mut include
                } else {
                    &mut exclude
                };
                set.insert(value.to_owned());
            }
            "--min-indel-size" | "--max-indel-size" => {
                let n = value
                    .parse::<i32>()
                    .map_err(|_| Failure::cli("indel size must be a signed 32-bit integer"))?;
                let slot = if key == "--min-indel-size" {
                    &mut min_indel
                } else {
                    &mut max_indel
                };
                if slot.replace(n).is_some() {
                    return Err(Failure::cli("duplicate indel-size option"));
                }
            }
            "--restrict-alleles-to" => {
                if !["ALL", "BIALLELIC", "MULTIALLELIC"].contains(&value)
                    || restriction.replace(value.to_owned()).is_some()
                {
                    return Err(Failure::cli("invalid or duplicate allele restriction"));
                }
            }
            _ => {
                let flag = match value.to_ascii_lowercase().as_str() {
                    "true" => true,
                    "false" => false,
                    _ => return Err(Failure::cli("expected boolean")),
                };
                let slot = match key {
                    "--rust-stream-output" => &mut stream_output,
                    "--exclude-filtered" => &mut filtered,
                    "--sites-only-vcf-output" => &mut sites_only,
                    "--exclude-non-variants" => &mut nonvariants,
                    "--ignore-non-ref-in-types" => &mut ignore_non_ref,
                    "--keep-original-ac" => &mut keep_ac,
                    "--keep-original-dp" => &mut keep_dp,
                    "--remove-unused-alternates" => &mut remove_unused,
                    "--set-filtered-gt-to-nocall" => &mut filtered_nocall,
                    "--add-output-vcf-command-line" => &mut provenance,
                    _ => &mut index,
                };
                if slot.replace(flag).is_some() {
                    return Err(Failure::cli("duplicate boolean option"));
                }
            }
        }
    }
    if nonvariants == Some(true) && sites_only != Some(true) {
        return Err(Failure::cli(
            "--exclude-non-variants currently requires --sites-only-vcf-output true; genotype re-encoding is unsupported",
        ));
    }
    if selected_samples.is_empty()
        && (keep_ac.is_some()
            || keep_dp.is_some()
            || remove_unused.is_some()
            || filtered_nocall.is_some())
    {
        return Err(Failure::cli(
            "subset annotation/conversion flags require -sn in this slice",
        ));
    }
    if !selected_samples.is_empty() && (sites_only.unwrap_or(false) || nonvariants.unwrap_or(false))
    {
        return Err(Failure::cli(
            "sample subset cannot yet combine with sites-only or nonvariant exclusion",
        ));
    }
    if reference_path.is_some()
        && (!selected_samples.is_empty() || !regions.is_empty() || !exclusions.is_empty())
    {
        return Err(Failure::cli(
            "-R currently supports whole-file site selection only; no subset or interval combinations",
        ));
    }
    let reference = reference_path
        .as_deref()
        .map(crate::reference::Reference::open)
        .transpose()?;
    let reference_path = reference_path
        .map(std::fs::canonicalize)
        .transpose()
        .map_err(|e| Failure::from(e.to_string()))?;
    if reference_path.as_ref().is_some_and(|p| {
        !p.to_str().is_some_and(|s| {
            s.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"/._-".contains(&b))
        })
    }) {
        return Err(Failure::cli(
            "reference metadata currently requires a plain ASCII local path without URI escaping",
        ));
    }
    let mut subset = (!selected_samples.is_empty()).then(|| {
        crate::select_subset::Subset::new(
            selected_samples,
            keep_ac.unwrap_or(false),
            keep_dp.unwrap_or(false),
            remove_unused.unwrap_or(false),
            filtered_nocall.unwrap_or(false),
            stream_output.unwrap_or(false),
        )
    });
    // The pinned engine installs no type predicate when the final set is empty.
    if include.is_empty() {
        include.extend(TYPES.iter().map(|s| (*s).to_owned()));
    }
    include.retain(|kind| !exclude.contains(kind));
    let input = input.ok_or_else(|| Failure::cli("missing -V"))?;
    let output = output.ok_or_else(|| Failure::cli("missing -O"))?;
    if index != Some(false) || provenance != Some(false) {
        return Err(Failure::cli(
            "this slice requires -OVI false --add-output-vcf-command-line false",
        ));
    }
    crate::vcf_output::validate(&input, &output)?;
    if subset.is_some()
        && !input
            .file_name()
            .and_then(|s| s.to_str())
            .is_some_and(|s| s.ends_with(".vcf") || s.ends_with(".vcf.gz"))
    {
        return Err(Failure::cli(
            "sample subset input must end in .vcf or .vcf.gz",
        ));
    }
    let region = (!regions.is_empty() || !exclusions.is_empty())
        .then(|| crate::interval::IntervalSet::new(regions).with_exclusions(exclusions, 0));
    let mut stream = if stream_output.unwrap_or(false) {
        Some(crate::select_stream::Stage::new(&output)?)
    } else {
        None
    };
    let mut trim_window = (stream.is_some() && remove_unused.unwrap_or(false) && subset.is_some())
        .then(crate::trim_stream::Window::default);
    let mut dictionary = std::collections::HashMap::new();
    let mut effective_region = None;
    let mut prepared = if stream.is_some() {
        crate::vcf_input::prepare_stream_scan(&input, region.is_some())?
    } else {
        crate::vcf_input::prepare(&input, region.is_some(), false)?
    };
    if stream.is_some() {
        prepared.reader = Box::new(crate::select_stream::Lines::new(prepared.reader));
    }
    #[cfg(test)]
    SCANS.with(|c| c.set(c.get() + 1));
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut result = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    let mut any_shift = false;
    let mut input_contigs = Vec::<String>::new();
    let mut input_last: Option<(String, u64)> = None;
    let mut input_disordered = false;
    visit_vcf(reader, None, prepared.plain_counts.as_ref(), |event| {
        let flush = !matches!(event, VcfEvent::Metadata(_));
        let header = matches!(event, VcfEvent::Header(_));
        match event {
            VcfEvent::Metadata(line) => {
                if let Some(window) = trim_window.as_mut() {
                    window.metadata(line)?;
                }
                if (region.is_some() || reference.is_some()) && line.starts_with("##contig=") {
                    crate::interval::add_contig(line, &mut dictionary)?;
                }
                if reference.is_some()
                    && (line.starts_with("##contig=") || line.starts_with("##reference="))
                {
                    return Ok(());
                }
                if (region.is_some() || reference.is_some())
                    && subset.is_none()
                    && crate::select_subset::count_header_fields()
                        .iter()
                        .any(|(key, _, _, _)| line.starts_with(&format!("##INFO=<ID={key},")))
                {
                    return Ok(());
                }
                if let Some(subset) = subset.as_mut()
                    && !subset.metadata(line)?
                {
                    return Ok(());
                }
                result.push_str(line);
                result.push('\n');
            }
            VcfEvent::Header(cols) => {
                if let Some(reference) = &reference {
                    if dictionary.is_empty()
                        || dictionary.iter().any(|(name, length)| {
                            !reference
                                .entries
                                .iter()
                                .any(|e| &e.name == name && e.length == *length as u64)
                        })
                    {
                        return Err(Failure::from(
                            "VCF/reference dictionaries disagree or missing VCF dictionary",
                        ));
                    }
                    let path = reference_path.as_ref().expect("opened reference");
                    let assembly = path
                        .file_name()
                        .and_then(|x| x.to_str())
                        .ok_or_else(|| Failure::from("reference filename"))?;
                    for e in &reference.entries {
                        result.push_str(&format!(
                            "##contig=<ID={},length={},assembly={assembly}>\n",
                            e.name, e.length
                        ));
                    }
                    result.push_str(&format!("##reference=file://{}\n", path.display()));
                }
                if let Some(region) = &region {
                    effective_region = Some(region.resolve(&dictionary)?);
                }
                if let Some(subset) = subset.as_mut() {
                    result.push_str(&subset.header(cols)?);
                } else {
                    if region.is_some() || reference.is_some() {
                        for (key, number, ty, description) in
                            crate::select_subset::count_header_fields()
                        {
                            result.push_str(&format!("##INFO=<ID={key},Number={number},Type={ty},Description=\"{description}\">\n"));
                        }
                    }
                    crate::vcf_output::samples(cols)?;
                    result.push_str(
                        &cols[..if sites_only.unwrap_or(false) {
                            8
                        } else {
                            cols.len()
                        }]
                            .join("\t"),
                    );
                }
                result.push('\n');
                if subset.is_some() || region.is_some() || reference.is_some() {
                    order_metadata(&mut result);
                }
            }
            VcfEvent::Record(cols) => {
                if let (Some(window), Some(stage)) = (trim_window.as_mut(), stream.as_mut()) {
                    window.source(cols, stage)?;
                }
                if remove_unused.unwrap_or(false) && subset.is_some() {
                    let pos = cols[1]
                        .parse::<u64>()
                        .map_err(|_| Failure::from("invalid input POS"))?;
                    if let Some((chrom, previous)) = &input_last {
                        if chrom == cols[0] {
                            input_disordered |= pos < *previous;
                        } else {
                            input_disordered |= input_contigs.iter().any(|c| c == cols[0]);
                            if input_contigs.len() == 10_000 {
                                return Err("trim input exceeds 10000 contig blocks".into());
                            }
                            input_contigs.push(cols[0].to_owned());
                        }
                    } else {
                        input_contigs.push(cols[0].to_owned());
                    }
                    input_last = Some((cols[0].to_owned(), pos));
                }
                let subset_row = subset.as_ref().map(|s| s.record(cols)).transpose()?;
                let in_region = match &effective_region {
                    Some(region) => interval_match(cols, region, &dictionary)?,
                    None => true,
                };
                let properties = Properties::from_alleles(cols[3], cols[4])?;
                if properties.kind == "INDEL"
                    && let Some(stage) = indel.as_mut()
                {
                    let row = cols.join("\t");
                    if row.len() + 1 > 8 * 1024 * 1024 {
                        return Err("stream header/record buffer exceeds 8 MiB".into());
                    }
                    stage.write(row.as_bytes())?;
                    stage.write(b"\n")?;
                }
                let alleles = if cols[4] == "." {
                    1
                } else {
                    1 + cols[4].split(',').count()
                };
                // Validate all alleles above; only the type predicate ignores NON_REF.
                // Cardinality, indel bounds, annotations and output still use the original site.
                let selection_kind = if ignore_non_ref.unwrap_or(false) {
                    type_without_non_ref(cols[3], cols[4])?
                } else {
                    properties.kind
                };
                let chosen = in_region
                    && (include.is_empty() || include.contains(selection_kind))
                    && indel_sizes_match(
                        properties.kind,
                        cols[3],
                        cols[4],
                        min_indel.unwrap_or(0),
                        max_indel.unwrap_or(i32::MAX),
                    )
                    && (keep_ids.is_empty() || keep_ids.matches(cols[2]))
                    && !remove_ids.matches(cols[2])
                    && (!filtered.unwrap_or(false) || matches!(cols[6], "PASS" | "."))
                    && match restriction.as_deref().unwrap_or("ALL") {
                        "BIALLELIC" => alleles == 2,
                        "MULTIALLELIC" => alleles != 2,
                        _ => true,
                    };
                if chosen && (!nonvariants.unwrap_or(false) || polymorphic(cols)?) {
                    if let Some(row) = subset_row {
                        if remove_unused.unwrap_or(false) {
                            let output_text =
                                row.split('\t').nth(1).ok_or("missing projected POS")?;
                            let source_pos = cols[1]
                                .parse::<u64>()
                                .map_err(|_| Failure::from("invalid input POS"))?;
                            let target_pos = output_text
                                .parse::<u64>()
                                .map_err(|_| Failure::from("invalid projected POS"))?;
                            if target_pos
                                .checked_sub(source_pos)
                                .is_none_or(|shift| shift > 20)
                            {
                                return Err(
                                    "trim projection exceeds the verified 0-20 base shift".into()
                                );
                            }
                            any_shift |= output_text != cols[1];
                        }
                        if let (Some(window), Some(stage)) = (trim_window.as_mut(), stream.as_mut())
                        {
                            window.push(row, stage)?;
                        } else {
                            result.push_str(&row);
                        }
                    } else {
                        result.push_str(
                            &cols[..if sites_only.unwrap_or(false) {
                                8
                            } else {
                                cols.len()
                            }]
                                .join("\t"),
                        );
                    }
                    if trim_window.is_none() {
                        result.push('\n');
                    }
                }
            }
        }
        if let Some(stage) = stream.as_mut() {
            if result.len() > 8 * 1024 * 1024 {
                return Err("stream header/record buffer exceeds 8 MiB".into());
            }
            if flush {
                if header && let Some(other) = indel.as_mut() {
                    other.write(result.as_bytes())?;
                }
                stage.write(result.as_bytes())?;
                result.clear();
            }
        } else if result.len() > LIMIT {
            return Err(Failure::from("selected VCF exceeds 64 MiB output limit"));
        }
        Ok(())
    })?;
    if let (Some(window), Some(stage)) = (trim_window.as_mut(), stream.as_mut()) {
        window.finish(stage)?;
    }
    if let Some(stage) = stream {
        return stage.finish(&input, &output);
    }
    if any_shift {
        result = reorder_projected(&result, &input_contigs, input_disordered)?;
    }
    crate::vcf_output::publish(&output, &result)
}

/// One input visit and one complete reference audit; publish both outputs together.
fn split_types(args: &[String]) -> Result<(), Failure> {
    use std::{fs, path::Path};
    let mut paths = std::collections::HashMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2
            || !matches!(
                pair[0].as_str(),
                "-R" | "-V" | "-O" | "--rust-split-types" | "--rust-output-bundle"
            )
            || paths.insert(pair[0].as_str(), pair[1].as_str()).is_some()
        {
            return Err(Failure::cli(
                "split types: -R REF -V INPUT -O NEWDIR --rust-split-types true [--rust-output-bundle CSI] only",
            ));
        }
    }
    if paths.get("--rust-split-types") != Some(&"true")
        || paths
            .get("--rust-output-bundle")
            .is_some_and(|v| *v != "CSI")
    {
        return Err(Failure::cli("invalid split option"));
    }
    let reference = *paths
        .get("-R")
        .ok_or_else(|| Failure::cli("split requires -R"))?;
    let input = *paths
        .get("-V")
        .ok_or_else(|| Failure::cli("split requires -V"))?;
    let target = Path::new(
        *paths
            .get("-O")
            .ok_or_else(|| Failure::cli("split requires -O"))?,
    );
    match fs::symlink_metadata(target) {
        Ok(_) => return Err(Failure::from("split destination exists")),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(Failure::from(e.to_string())),
    }
    let parent = fs::canonicalize(
        target
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new(".")),
    )
    .map_err(|e| Failure::from(e.to_string()))?;
    let target = parent.join(target.file_name().ok_or("new directory name required")?);
    let mut directory = crate::vcf_workflow::Stage::new(&parent)?;
    let snps = directory.path.join("SNP.vcf.gz");
    let indels = directory.path.join("INDEL.vcf.gz");
    let mut other = crate::select_stream::Stage::new(&indels)?;
    let request = [
        "-R",
        reference,
        "-V",
        input,
        "-O",
        snps.to_str().ok_or("UTF-8 output path")?,
        "-select-type",
        "SNP",
        "--rust-stream-output",
        "true",
        "-OVI",
        "false",
        "--add-output-vcf-command-line",
        "false",
    ]
    .map(str::to_owned);
    run_inner(&request, Some(&mut other))?;
    other.finish(Path::new(input), &indels)?;
    if paths.contains_key("--rust-output-bundle") {
        for path in [&snps, &indels] {
            crate::vcf_index::run_quiet(&[
                "-I".into(),
                path.to_str().ok_or("UTF-8 path")?.into(),
                "--rust-index-format".into(),
                "CSI".into(),
            ])?;
            let index = fs::File::open(format!("{}.csi", path.display()))
                .map_err(|e| Failure::from(e.to_string()))?;
            crate::vcf_csi::validate(
                crate::vcf_index_stream::Lines::complete(index)
                    .with_decoded_limit(64 * 1024 * 1024),
            )
            .map_err(|e| Failure::from(e.to_string()))?;
        }
    }
    crate::directory_publish::publish(&directory.path, &target)
        .map_err(|e| Failure::from(e.to_string()))?;
    directory.published = true;
    Ok(())
}
/// Existing output is already <=64 MiB. Source starts are sorted and projection
/// moves right by at most 20 bases. An incoming projected start p proves every
/// future output is >= p-20, so pending starts strictly below that may be emitted.
/// The ordinal preserves ties. Bound pending density, not total emitted records.
fn reorder_projected(
    text: &str,
    input_contigs: &[String],
    input_disordered: bool,
) -> Result<String, Failure> {
    if input_disordered {
        return Err(
            "trim reordering requires coordinate-sorted input with contiguous contigs".into(),
        );
    }
    let mut dictionary = std::collections::HashMap::new();
    let mut header = String::new();
    let mut pending = std::collections::BinaryHeap::<std::cmp::Reverse<(u64, usize, &str)>>::new();
    let mut current_rank = None;
    let mut ordinal = 0_usize;
    for line in text.lines() {
        if line.starts_with('#') {
            if line.starts_with("##contig=") {
                let mut one = std::collections::HashMap::new();
                crate::interval::add_contig(line, &mut one)?;
                let (name, length) = one.into_iter().next().ok_or("missing contig")?;
                let rank = dictionary.len();
                if rank == 10_000 {
                    return Err("trim sorting exceeds 10000 dictionary contigs".into());
                }
                if dictionary.insert(name, (rank, length as u64)).is_some() {
                    return Err("duplicate sorting contig".into());
                }
            }
            header.push_str(line);
            header.push('\n');
        } else {
            let mut fields = line.split('\t');
            let chrom = fields.next().ok_or("missing sorting CHROM")?;
            let pos = fields
                .next()
                .ok_or("missing sorting POS")?
                .parse::<u64>()
                .map_err(|_| Failure::from("invalid sorting POS"))?;
            let (rank, length) = dictionary
                .get(chrom)
                .ok_or("sorting requires a complete ordered contig dictionary")?;
            if pos == 0 || pos > *length {
                return Err("sorting position outside contig".into());
            }
            if current_rank.is_some_and(|previous| *rank < previous) {
                return Err("projected contigs are not in dictionary order".into());
            }
            if current_rank != Some(*rank) {
                while let Some(std::cmp::Reverse((_, _, row))) = pending.pop() {
                    header.push_str(row);
                    header.push('\n');
                }
                current_rank = Some(*rank);
            }
            let lower_bound = pos.saturating_sub(20);
            while pending
                .peek()
                .is_some_and(|std::cmp::Reverse((start, _, _))| *start < lower_bound)
            {
                let std::cmp::Reverse((_, _, row)) = pending.pop().expect("peeked row");
                header.push_str(row);
                header.push('\n');
            }
            if pending.len() == 100_000 {
                return Err("trim window exceeds 100000 pending records".into());
            }
            pending.push(std::cmp::Reverse((pos, ordinal, line)));
            ordinal += 1;
        }
    }
    let mut previous = None;
    for chrom in input_contigs {
        let rank = dictionary
            .get(chrom)
            .ok_or("input contig absent from sorting dictionary")?
            .0;
        if previous.is_some_and(|p| rank <= p) {
            return Err("trim reordering requires input in dictionary contig order".into());
        }
        previous = Some(rank);
    }
    while let Some(std::cmp::Reverse((_, _, row))) = pending.pop() {
        header.push_str(row);
        header.push('\n');
    }
    Ok(header)
}

/// HTSJDK getType(true) skips both symbolic non-reference placeholders.
/// Literal spanning deletion `*` and other symbolic alleles remain in the type.
fn type_without_non_ref(reference: &str, alternate: &str) -> Result<&'static str, Failure> {
    let retained = alternate
        .split(',')
        .filter(|allele| !matches!(*allele, "<NON_REF>" | "<*>"))
        .collect::<Vec<_>>()
        .join(",");
    if retained.is_empty() {
        Ok("NO_VARIATION")
    } else {
        Ok(Properties::from_alleles(reference, &retained)?.kind)
    }
}

/// Called alternate alleles among unfiltered genotypes; no allele remapping.
fn polymorphic(cols: &[&str]) -> Result<bool, Failure> {
    if cols[4] == "." {
        return Ok(false);
    }
    let mut alternate = cols.len() == 8;
    if cols.len() > 8 {
        let mut keys = HashSet::new();
        if cols[8].split(':').any(|key| !keys.insert(key)) {
            return Err(Failure::from(
                "duplicate FORMAT keys are unsupported for genotype-based selection",
            ));
        }
        for column in 9..cols.len() {
            // Decode every sample, even if an earlier sample carries an alternate.
            let values = crate::genotype::genotype_values(cols, column, None)?;
            if !values.contains_key("FT") && keys.contains("GT") {
                let gt = cols[column]
                    .split(':')
                    .next()
                    .expect("nonempty validated field");
                for allele in gt.split(['/', '|']) {
                    if allele != "."
                        && allele
                            .parse::<usize>()
                            .map_err(|_| Failure::malformed("invalid genotype allele"))?
                            > 0
                    {
                        alternate = true;
                    }
                }
            }
        }
    }
    Ok(alternate && !matches!(cols[4], "*" | "<*:DEL>"))
}

/// Pinned HTSJDK getIndelLengths: only INDEL/MIXED, but then every ALT
/// contributes its length delta (including zero SNP delta and zero-length symbolic alleles).
fn indel_sizes_match(kind: &str, reference: &str, alternate: &str, min: i32, max: i32) -> bool {
    if !matches!(kind, "INDEL" | "MIXED") {
        return true;
    }
    alternate.split(',').all(|a| {
        let len = if a.starts_with('<') && a.ends_with('>') {
            0
        } else {
            a.len()
        };
        let difference = len.abs_diff(reference.len()) as i64;
        difference >= i64::from(min) && difference <= i64::from(max)
    })
}

/// Selection runs after validation so excluded records cannot hide damaged input.
fn interval_match(
    cols: &[&str],
    region: &crate::interval::IntervalSet,
    dictionary: &std::collections::HashMap<String, i32>,
) -> Result<bool, Failure> {
    let start = cols[1]
        .parse::<i32>()
        .map_err(|_| Failure::malformed("invalid position"))?;
    let mut end = start
        .checked_add(
            i32::try_from(cols[3].len() - 1)
                .map_err(|_| Failure::malformed("REF length overflow"))?,
        )
        .ok_or_else(|| Failure::malformed("record end overflow"))?;
    let mut seen_end = false;
    for value in cols[7].split(';').filter_map(|v| v.strip_prefix("END=")) {
        if seen_end {
            return Err(Failure::malformed(
                "duplicate END is unsupported for interval scans",
            ));
        }
        seen_end = true;
        end = value
            .parse()
            .map_err(|_| Failure::malformed("invalid END"))?;
    }
    let length = dictionary
        .get(cols[0])
        .ok_or_else(|| Failure::malformed("record contig absent from dictionary"))?;
    if end < start || end > *length {
        return Err(Failure::malformed("record outside contig bounds"));
    }
    Ok(region.overlaps(cols[0], start, end))
}

// HTSJDK sorts metadata by its text (Java UTF-16 order), except contig
// declarations retain dictionary order. Only called on the complete header.
pub(crate) fn order_metadata(header: &mut String) {
    let mut lines = header.lines();
    let version = lines.next().expect("validated VCF version");
    let mut metadata: Vec<_> = lines.collect();
    let columns = metadata.pop().expect("validated column header");
    metadata.sort_by(|a, b| {
        if a.starts_with("##contig=<") && b.starts_with("##contig=<") {
            std::cmp::Ordering::Equal
        } else {
            a.encode_utf16().cmp(b.encode_utf16())
        }
    });
    let ordered = std::iter::once(version)
        .chain(metadata)
        .chain(std::iter::once(columns))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    *header = ordered;
}

#[cfg(test)]
mod split_tests {
    use super::*;
    #[test]
    #[ignore = "requires explicitly supplied approved frozen fixture paths"]
    fn frozen_pair_counts_actual_scans() {
        let reference = std::env::var("GATK_SPLIT_REFERENCE").unwrap();
        let input = std::env::var("GATK_SPLIT_INPUT").unwrap();
        let target = std::env::var("GATK_SPLIT_OUTPUT").unwrap();
        let before = crate::reference::AUDIT_RUNS.with(|n| n.get());
        let scans = SCANS.with(|n| n.get());
        run(&[
            "-R",
            &reference,
            "-V",
            &input,
            "-O",
            &target,
            "--rust-split-types",
            "true",
        ]
        .map(str::to_owned))
        .unwrap();
        assert_eq!(crate::reference::AUDIT_RUNS.with(|n| n.get()) - before, 1);
        assert_eq!(SCANS.with(|n| n.get()) - scans, 1);
        println!("actual reference audits=1; actual VCF visits=1");
        let baseline_audits = crate::reference::AUDIT_RUNS.with(|n| n.get());
        let baseline_scans = SCANS.with(|n| n.get());
        for kind in ["SNP", "INDEL"] {
            let output = format!("{target}/baseline-{kind}.vcf.gz");
            run(&[
                "-R",
                &reference,
                "-V",
                &input,
                "-O",
                &output,
                "-select-type",
                kind,
                "--rust-stream-output",
                "true",
                "-OVI",
                "false",
                "--add-output-vcf-command-line",
                "false",
            ]
            .map(str::to_owned))
            .unwrap();
        }
        assert_eq!(
            crate::reference::AUDIT_RUNS.with(|n| n.get()) - baseline_audits,
            2
        );
        assert_eq!(SCANS.with(|n| n.get()) - baseline_scans, 2);
        println!("two old invocations: actual reference audits=2; actual VCF visits=2");
    }
}
