//! Bounded site selection with unchanged, sorted sample columns. Header/annotation text is preserved, not regenerated.
use crate::{Failure, VcfEvent, variant_properties::Properties, visit_vcf};
use std::{
    collections::HashSet,
    fs,
    io::{BufReader, Cursor, Read, Write},
    path::PathBuf,
};
const LIMIT: usize = 64 * 1024 * 1024;
const TYPES: &[&str] = &["SNP", "INDEL", "MNP", "MIXED", "SYMBOLIC", "NO_VARIATION"];

pub fn run(args: &[String]) -> Result<(), Failure> {
    let (mut input, mut output) = (None, None);
    let (mut include, mut exclude) = (HashSet::new(), HashSet::new());
    let (mut index, mut provenance, mut filtered, mut restriction) = (None, None, None, None);
    let (mut sites_only, mut nonvariants) = (None, None);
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
            "-V" | "--variant"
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
                | "--restrict-alleles-to"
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
            "--exclude-filtered" | "--sites-only-vcf-output" | "--exclude-non-variants"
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
                    "--exclude-filtered" => &mut filtered,
                    "--sites-only-vcf-output" => &mut sites_only,
                    "--exclude-non-variants" => &mut nonvariants,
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
    if output.extension().is_none_or(|x| x != "vcf") {
        return Err(Failure::cli("only plain .vcf output is supported"));
    }
    if input == output
        || (output.exists() && fs::canonicalize(&input).ok() == fs::canonicalize(&output).ok())
    {
        return Err(Failure::cli("input and output must differ"));
    }
    // Reject pre-existing index sidecars rather than leave a stale index after replacement.
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = output.as_os_str().to_os_string();
        p.push(suffix);
        if PathBuf::from(p).exists() {
            return Err(Failure::cli("output has an existing index sidecar"));
        }
    }
    let mut prepared = crate::vcf_input::prepare(&input, false, false)?;
    let mut first = String::new();
    prepared
        .reader
        .read_line(&mut first)
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut result = format!("{}\n", first.trim_end_matches(['\r', '\n']));
    let reader = BufReader::new(Cursor::new(first).chain(prepared.reader));
    visit_vcf(reader, None, None, |event| {
        match event {
            VcfEvent::Metadata(line) => {
                result.push_str(line);
                result.push('\n');
            }
            VcfEvent::Header(cols) => {
                if let Some(names) = cols.get(9..) {
                    if names.iter().any(|name| !name.is_ascii()) {
                        return Err(Failure::from(
                            "non-ASCII sample names require unsupported output encoding; refusing lossy name conversion",
                        ));
                    }
                    let mut unique = HashSet::new();
                    if names
                        .iter()
                        .any(|name| name.is_empty() || !unique.insert(*name))
                    {
                        return Err(Failure::malformed(
                            "sample names must be nonempty and unique",
                        ));
                    }
                    if names
                        .windows(2)
                        .any(|pair| pair[0].encode_utf16().cmp(pair[1].encode_utf16()).is_gt())
                    {
                        return Err(Failure::from(
                            "unsorted sample headers require unsupported genotype re-encoding; retain sorted sample columns",
                        ));
                    }
                }
                result.push_str(
                    &cols[..if sites_only.unwrap_or(false) {
                        8
                    } else {
                        cols.len()
                    }]
                        .join("\t"),
                );
                result.push('\n');
            }
            VcfEvent::Record(cols) => {
                let properties = Properties::from_alleles(cols[3], cols[4])?;
                let alleles = if cols[4] == "." {
                    1
                } else {
                    1 + cols[4].split(',').count()
                };
                let chosen = (include.is_empty() || include.contains(properties.kind))
                    && (keep_ids.is_empty() || keep_ids.matches(cols[2]))
                    && !remove_ids.matches(cols[2])
                    && (!filtered.unwrap_or(false) || matches!(cols[6], "PASS" | "."))
                    && match restriction.as_deref().unwrap_or("ALL") {
                        "BIALLELIC" => alleles == 2,
                        "MULTIALLELIC" => alleles != 2,
                        _ => true,
                    };
                if chosen && (!nonvariants.unwrap_or(false) || polymorphic(cols)?) {
                    result.push_str(
                        &cols[..if sites_only.unwrap_or(false) {
                            8
                        } else {
                            cols.len()
                        }]
                            .join("\t"),
                    );
                    result.push('\n');
                }
            }
        }
        if result.len() > LIMIT {
            return Err(Failure::from("selected VCF exceeds 64 MiB output limit"));
        }
        Ok(())
    })?;
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| std::path::Path::new("."));
    let temporary = parent.join(format!(".gatk-rust-select-{}.tmp", std::process::id()));
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temporary)
        .map_err(|e| Failure::from(e.to_string()))?;
    let publish = (|| {
        file.write_all(result.as_bytes())?;
        file.sync_all()?;
        fs::rename(&temporary, &output)
    })();
    if publish.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    publish.map_err(|e| Failure::from(e.to_string()))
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
