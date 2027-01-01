//! Shared sequential VCF input; structural indices do not prove data association.
use super::tabix;
use crate::Failure;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

pub fn open(path: &Path) -> Result<(BufReader<File>, bool), Failure> {
    let file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    gatk_rust::calling::files::check_whole(path)?;
    let mut reader = BufReader::new(file);
    let compressed = reader
        .fill_buf()
        .map_err(|e| e.to_string())?
        .starts_with(&[0x1f, 0x8b]);
    Ok((reader, compressed))
}

pub fn require_compressed_index(path: &Path) -> Result<(), Failure> {
    // Preserve the tested CountVariants error precedence: inspect at most 64 KiB
    // of the first member before index validation, then fully decode on traversal.
    let mut preflight = BufReader::new(File::open(path).map_err(|e| e.to_string())?);
    let magic = preflight
        .fill_buf()
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let standard_bgzf =
        magic.starts_with(&[31, 139, 8, 4]) && magic.get(12..16) == Some(&[66, 67, 2, 0]);
    let decoder = flate2::read::GzDecoder::new(preflight);
    io::copy(&mut decoder.take(65536), &mut io::sink())
        .map_err(|e| Failure::malformed(e.to_string()))?;
    let mut index_path = path.as_os_str().to_os_string();
    index_path.push(".tbi");
    let index = File::open(&index_path).map_err(|e| {
        Failure::from(format!(
            "a readable .tbi or .csi index is required for compressed input: {e}"
        ))
    })?;
    if !standard_bgzf {
        return Err(Failure::malformed(
            "indexed compressed input requires standard BGZF framing",
        ));
    }
    tabix::validate(flate2::read::MultiGzDecoder::new(index)).map_err(Failure::malformed)
}

/// Like `require_compressed_index`, but a `.csi` serves when there is no `.tbi`:
/// contigs over 512 Mb cannot have one.
pub fn require_index(path: &Path) -> Result<(), Failure> {
    let sidecar = |suffix: &str| {
        let mut name = path.as_os_str().to_os_string();
        name.push(suffix);
        std::path::PathBuf::from(name)
    };
    if sidecar_present(&sidecar(".tbi"))? || !sidecar_present(&sidecar(".csi"))? {
        return require_compressed_index(path);
    }
    let mut start = [0; 16];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut start))
        .map_err(|e| Failure::malformed(e.to_string()))?;
    if !start.starts_with(&[31, 139, 8, 4]) || start[12..16] != [66, 67, 2, 0] {
        return Err(Failure::malformed(
            "indexed compressed input requires standard BGZF framing",
        ));
    }
    let index = File::open(sidecar(".csi")).map_err(|e| Failure::malformed(e.to_string()))?;
    crate::vcf::csi::validate(crate::bgzf::Bgzf::new(index)).map_err(Failure::malformed)
}

pub fn decode(reader: BufReader<File>, compressed: bool) -> Box<dyn BufRead> {
    if compressed {
        // Traversal callers must consume every member/trailer before publishing output.
        // Header-only consumers intentionally stop early and do not validate the body.
        Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(reader)))
    } else {
        Box::new(reader)
    }
}

/// Shared interval-aware opening; still a sequential scan, never indexed seeking.
pub struct Prepared {
    pub reader: Box<dyn BufRead>,
    pub plain_counts: Option<std::collections::HashMap<String, u64>>,
}
pub fn prepare(
    input: &Path,
    has_intervals: bool,
    allow_unindexed: bool,
) -> Result<Prepared, Failure> {
    let (mut reader, compressed) = open(input)?;
    let mut plain_counts = None;
    if has_intervals {
        let magic = reader.fill_buf().map_err(|e| e.to_string())?;
        if allow_unindexed
            || (compressed
                && (!magic.starts_with(&[31, 139, 8, 4])
                    || magic.get(12..16) != Some(&[66, 67, 2, 0])))
        {
            return Err("interval scans require plain VCF with supported .idx or standard BGZF with .tbi; ordinary gzip/unindexed modes are unsupported".into());
        }
        if !compressed {
            let mut path = input.as_os_str().to_os_string();
            path.push(".idx");
            let index = File::open(path).map_err(|e| {
                format!("readable supported .idx required for plain VCF intervals: {e}")
            })?;
            let size = reader
                .get_ref()
                .metadata()
                .map_err(|e| e.to_string())?
                .len();
            plain_counts =
                crate::vcf::tribble::validate(index, size).map_err(Failure::malformed)?;
            if plain_counts.is_none() {
                eprintln!(
                    "INFO: interval-tree index has no feature counts; only structure and file-size/block bounds checked"
                );
            }
        }
    }
    if compressed && !allow_unindexed {
        require_index(input)?;
    }
    if has_intervals {
        eprintln!(
            "INFO: intervals use a full-file scan; index offsets are not used or checked against data"
        );
    }
    Ok(Prepared {
        reader: decode(reader, compressed),
        plain_counts,
    })
}

/// Explicit streaming-only full scan. Default and interval readers are unchanged.
pub fn prepare_stream_scan(input: &Path, has_intervals: bool) -> Result<Prepared, Failure> {
    let (_, compressed) = open(input)?;
    let name = input.file_name().and_then(|s| s.to_str()).unwrap_or("");
    if (compressed && !name.ends_with(".vcf.gz")) || (!compressed && !name.ends_with(".vcf")) {
        return Err(Failure::malformed(
            "stream input suffix must match plain .vcf or standard BGZF .vcf.gz",
        ));
    }
    // Streaming is an explicit Rust extension. Never silently choose between sidecars.
    let sidecar = |suffix: &str| {
        let mut name = input.as_os_str().to_os_string();
        name.push(suffix);
        std::path::PathBuf::from(name)
    };
    let tbi = sidecar(".tbi");
    let csi = sidecar(".csi");
    let (has_tbi, has_csi) = if compressed {
        (sidecar_present(&tbi)?, sidecar_present(&csi)?)
    } else {
        (false, false)
    };
    if compressed && has_tbi && has_csi {
        return Err("ambiguous VCF indexes: both TBI and CSI present".into());
    }
    let mut prepared = if compressed && has_csi {
        let index = File::open(csi).map_err(|e| Failure::malformed(e.to_string()))?;
        crate::vcf::csi::validate(crate::bgzf::Bgzf::new(index)).map_err(Failure::malformed)?;
        Prepared {
            reader: Box::new(BufReader::new(
                File::open(input).map_err(|e| e.to_string())?,
            )),
            plain_counts: None,
        }
    } else {
        prepare(input, has_intervals, false)?
    };
    if compressed {
        // Require a structurally checked sidecar. CSI is a streaming extension;
        // neither format proves association or supplies query offsets here.
        prepared.reader = Box::new(crate::vcf::bgzf_lines::Lines::complete(
            File::open(input).map_err(|e| Failure::from(e.to_string()))?,
        ));
    }
    Ok(prepared)
}

// Missing is the only metadata error that means absent. In particular, do not
// hide permission/path/race errors and then pick the other sidecar.
fn sidecar_present(path: &Path) -> Result<bool, Failure> {
    match std::fs::symlink_metadata(path) {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(Failure::from(format!(
            "cannot inspect index sidecar {}: {e}",
            path.display()
        ))),
    }
}
#[cfg(test)]
mod sidecar_tests {
    use super::*;
    #[test]
    fn only_not_found_is_absence() {
        let root =
            std::env::temp_dir().join(format!("gatk-sidecar-metadata-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        assert!(!sidecar_present(&root.join("absent")).unwrap());
        let file = root.join("file");
        std::fs::write(&file, b"x").unwrap();
        assert!(sidecar_present(&file).unwrap());
        assert!(sidecar_present(&file.join("child")).is_err());
        #[cfg(unix)]
        {
            let dangling = root.join("dangling");
            std::os::unix::fs::symlink("missing", &dangling).unwrap();
            assert!(sidecar_present(&dangling).unwrap());
        }
        std::fs::remove_dir_all(root).unwrap();
    }
}
