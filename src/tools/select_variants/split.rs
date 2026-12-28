//! `--rust-split-types`: SNPs and indels into two files from one pass over the input.
use crate::Failure;
use std::{collections::HashMap, fs, path::Path};

/// One input visit and one check of the whole reference; publish both outputs together.
pub(super) fn split_types(args: &[String]) -> Result<(), Failure> {
    let mut paths = HashMap::new();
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
    crate::reference::Reference::open(Path::new(reference))?;
    let mut directory = crate::directory_publish::StagingDirectory::new(&parent)?;
    let snps = directory.path.join("SNP.vcf.gz");
    let indels = directory.path.join("INDEL.vcf.gz");
    let mut other = crate::vcf::output::Output::create(&indels, true)?;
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
    super::select(&request, Some(&mut other))?;
    other.finish(Path::new(input))?;
    if paths.contains_key("--rust-output-bundle") {
        for path in [&snps, &indels] {
            crate::tools::index_feature_file::run_quiet(&[
                "-I".into(),
                path.to_str().ok_or("UTF-8 path")?.into(),
                "--rust-index-format".into(),
                "CSI".into(),
            ])?;
            let index = fs::File::open(format!("{}.csi", path.display()))
                .map_err(|e| Failure::from(e.to_string()))?;
            crate::vcf::csi::validate(
                crate::vcf::bgzf_lines::Lines::complete(index).with_decoded_limit(64 * 1024 * 1024),
            )
            .map_err(|e| Failure::from(e.to_string()))?;
        }
    }
    crate::directory_publish::publish(&directory.path, &target)
        .map_err(|e| Failure::from(e.to_string()))?;
    directory.published = true;
    Ok(())
}
