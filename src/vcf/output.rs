//! VCF output that appears under its name only once it is complete.
use crate::Failure;
use gatk_rust::calling::{
    header,
    vcfout::{Bgzf, Indexer, index_path},
};
use std::{
    collections::HashSet,
    fs::{self, File},
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};
fn compressed(path: &Path) -> bool {
    path.file_name()
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.ends_with(".vcf.gz"))
}
/// Check the two paths of a tool that writes no index.
pub fn validate(input: &Path, output: &Path) -> Result<(), Failure> {
    validate_paths(input, output, false)
}
/// `index` says that the index beside a compressed output is written anew.
pub fn validate_paths(input: &Path, output: &Path, index: bool) -> Result<(), Failure> {
    if output.extension().is_none_or(|x| x != "vcf") && !compressed(output) {
        return Err(Failure::cli("output must end in .vcf or .vcf.gz"));
    }
    if input == output
        || (output.exists() && fs::canonicalize(input).ok() == fs::canonicalize(output).ok())
    {
        return Err(Failure::cli("input and output must differ"));
    }
    #[cfg(unix)]
    if let (Ok(left), Ok(right)) = (fs::metadata(input), fs::metadata(output)) {
        use std::os::unix::fs::MetadataExt;
        if left.dev() == right.dev() && left.ino() == right.ino() {
            return Err(Failure::cli("input and output are hard-link aliases"));
        }
    }
    if index && compressed(output) {
        return Ok(());
    }
    // Reject pre-existing index sidecars rather than leave a stale index after replacement.
    for suffix in [".idx", ".tbi", ".csi"] {
        let mut p = output.as_os_str().to_os_string();
        p.push(suffix);
        if PathBuf::from(p).exists() {
            return Err(Failure::cli("output has an existing index sidecar"));
        }
    }
    Ok(())
}
/// Check the sample names of the `#CHROM` line.
pub fn sample_names(cols: &[&str]) -> Result<(), Failure> {
    let names = cols.get(9..).unwrap_or_default();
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
    Ok(())
}
/// Check the names for a tool that copies the genotypes as they are, which needs sorted samples.
pub fn samples(cols: &[&str]) -> Result<(), Failure> {
    sample_names(cols)?;
    if !cols.get(9..).unwrap_or_default().is_sorted() {
        return Err(Failure::from(
            "unsorted sample headers require unsupported genotype re-encoding; retain sorted sample columns",
        ));
    }
    Ok(())
}
/// HTSJDK sorts metadata by its text (Java UTF-16 order), except contig
/// declarations retain dictionary order. A line that is there twice is written once.
/// Only called on the complete header.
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
    metadata.dedup();
    let ordered = std::iter::once(version)
        .chain(metadata)
        .chain(std::iter::once(columns))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    *header = ordered;
}

/// Add lines to a complete header.
pub(crate) fn add_metadata(header: &mut String, lines: &[String]) {
    let columns = header.rfind("#CHROM").expect("validated column header");
    let mut text = lines.join("\n");
    if !text.is_empty() {
        text.push('\n');
        header.insert_str(columns, &text);
    }
    order_metadata(header);
}

/// The lines that say which command made a file.
pub(crate) fn provenance(tool: &str, args: &[String]) -> [String; 2] {
    let command = format!("{tool} {}", args.join(" "));
    [
        header::command_line(tool, &command),
        format!("##source={tool}"),
    ]
}

/// Write `result` to `output`, compressed with `level`, 0 to 9, if its name ends
/// with `.vcf.gz`, and put it in its place when it is complete.
pub fn publish_level(output: &Path, result: &str, level: u32) -> Result<(), Failure> {
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| std::path::Path::new("."));
    let temporary = parent.join(format!(".gatk-rust-vcf-{}.tmp", std::process::id()));
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temporary)
        .map_err(|e| Failure::from(e.to_string()))?;
    let publish = (|| {
        if compressed(output) {
            crate::bgzf::write_level(&mut file, result.as_bytes(), level)?;
        } else {
            file.write_all(result.as_bytes())?;
        }
        file.sync_all()?;
        fs::rename(&temporary, output)
    })();
    if publish.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    publish.map_err(|e| Failure::from(e.to_string()))
}

/// The compression level, as GATK's default.
const LEVEL: u32 = 2;

/// A VCF that is written record by record beside its destination and renamed when it is
/// complete, with its index. It needs no more memory for a longer file.
pub(crate) struct Output {
    path: PathBuf,
    temporary: PathBuf,
    writer: Option<Writer>,
    index: Option<Index>,
    /// Never replace a file, `--rust-stream-output true`.
    keep_existing: bool,
}

enum Writer {
    Plain(BufWriter<File>),
    Bgzf(Bgzf<BufWriter<File>>),
}

struct Index {
    entries: Indexer,
    contigs: Vec<String>,
    /// Contig and start of the last record.
    last: (usize, i32),
}

impl Output {
    pub fn create(path: &Path, keep_existing: bool) -> Result<Self, Failure> {
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        if keep_existing {
            if !cfg!(target_os = "linux") {
                return Err("--rust-stream-output true requires Linux; leave it out".into());
            }
            if fs::symlink_metadata(path).is_ok() {
                return Err("stream output destination already exists".into());
            }
        }
        let parent = path.parent().filter(|p| !p.as_os_str().is_empty());
        let temporary = parent.unwrap_or(Path::new(".")).join(format!(
            ".gatk-rust-vcf-{}-{}.tmp",
            std::process::id(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        let file = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
            .map_err(|e| Failure::from(format!("{}: {e}", temporary.display())))?;
        let file = BufWriter::with_capacity(1 << 16, file);
        Ok(Self {
            path: path.to_owned(),
            temporary,
            writer: Some(match compressed(path) {
                true => Writer::Bgzf(Bgzf::with_level(file, LEVEL)),
                false => Writer::Plain(file),
            }),
            index: None,
            keep_existing,
        })
    }

    fn write(&mut self, bytes: &[u8]) -> Result<(), Failure> {
        match self.writer.as_mut().expect("open until it is finished") {
            Writer::Plain(file) => file.write_all(bytes),
            Writer::Bgzf(file) => file.write_all(bytes),
        }
        .map_err(|e| Failure::from(format!("{}: {e}", self.path.display())))
    }

    /// Write the header. With `index`, a compressed file gets one: a `.tbi`, or a `.csi` if
    /// a contig is longer than a `.tbi` can hold.
    pub fn header(&mut self, text: &str, index: bool) -> Result<(), Failure> {
        if index && matches!(self.writer, Some(Writer::Bgzf(_))) {
            let lines: Vec<String> = (text.lines())
                .filter(|l| l.starts_with("##contig="))
                .map(str::to_owned)
                .collect();
            match header::contigs(&lines).filter(|c| !c.is_empty()) {
                None => eprintln!(
                    "warning: no index is written, because the header does not list the contigs with their lengths"
                ),
                Some(contigs) => {
                    let longest = contigs.iter().map(|c| c.len).max().unwrap_or(0);
                    let contigs: Vec<String> = contigs.into_iter().map(|c| c.name).collect();
                    let entries = Indexer::new(contigs.clone(), longest);
                    let other = index_path(&self.path, !entries.is_csi());
                    if other.exists() {
                        return Err(Failure::cli(format!(
                            "{} would be left beside the new file and its index",
                            other.display()
                        )));
                    }
                    self.index = Some(Index {
                        entries,
                        contigs,
                        last: (0, 0),
                    });
                }
            }
        }
        self.write(text.as_bytes())
    }

    /// Write one record from `start` to `end`, counted from 1. `line` ends with a newline.
    pub fn record(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        line: &[u8],
    ) -> Result<(), Failure> {
        let from = self.offset();
        self.write(line)?;
        let to = self.offset();
        let Some(index) = &mut self.index else {
            return Ok(());
        };
        let (last, position) = index.last;
        let unordered = |what: &str| {
            Failure::from(format!(
                "{contig}:{start}: {what}, so the output cannot be indexed; use -OVI false"
            ))
        };
        let tid = match index.contigs[last] == contig {
            true => last,
            false => (index.contigs.iter())
                .position(|c| c == contig)
                .ok_or_else(|| unordered("the contig is not in the header"))?,
        };
        if (tid, start) < (last, position) {
            return Err(unordered("the record is not in the order of the header"));
        }
        index.last = (tid, start);
        let (start, end) = (i64::from(start) - 1, i64::from(end));
        index.entries.add(tid, start, end, from, to);
        Ok(())
    }

    fn offset(&self) -> u64 {
        match &self.writer {
            Some(Writer::Bgzf(file)) => file.virtual_offset(),
            _ => 0,
        }
    }

    /// Put the file in its place. `input` must still be another file.
    pub fn finish(mut self, input: &Path) -> Result<(), Failure> {
        let failed = |e: std::io::Error| Failure::from(e.to_string());
        let file = match self.writer.take().expect("finished once") {
            Writer::Plain(file) => file,
            Writer::Bgzf(file) => file.finish().map_err(failed)?,
        };
        let file = file.into_inner().map_err(|e| failed(e.into_error()))?;
        file.sync_all().map_err(failed)?;
        drop(file);
        if let Some(index) = &self.index {
            let written = index.entries.write(&self.temporary_index());
            written.map_err(|e| Failure::from(e.to_string()))?;
        }
        validate_paths(input, &self.path, self.index.is_some())?;
        if self.keep_existing {
            crate::directory_publish::publish(&self.temporary, &self.path).map_err(failed)?;
        } else {
            fs::rename(&self.temporary, &self.path).map_err(failed)?;
        }
        if let Some(index) = &self.index {
            let path = index_path(&self.path, index.entries.is_csi());
            fs::rename(self.temporary_index(), path).map_err(failed)?;
        }
        Ok(())
    }

    fn temporary_index(&self) -> PathBuf {
        self.temporary.with_extension("index.tmp")
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        // Whatever is still there was not finished.
        let _ = fs::remove_file(&self.temporary);
        let _ = fs::remove_file(self.temporary_index());
    }
}

/// The INFO fields that GATK declares anew when it counts calls: ID, Number, Type and Description.
pub(crate) const COUNTS: [[&str; 4]; 4] = [
    [
        "AC",
        "A",
        "Integer",
        "Allele count in genotypes, for each ALT allele, in the same order as listed",
    ],
    [
        "AF",
        "A",
        "Float",
        "Allele Frequency, for each ALT allele, in the same order as listed",
    ],
    [
        "AN",
        "1",
        "Integer",
        "Total number of alleles in called genotypes",
    ],
    [
        "DP",
        "1",
        "Integer",
        "Approximate read depth; some reads may have been filtered",
    ],
];

/// The header line of an INFO field with this ID, Number, Type and Description.
/// Write `output.md5` with the MD5 digest of `output` in hexadecimal and no
/// newline, as GATK does for `-OVM true`.
pub(crate) fn write_md5(output: &Path) -> Result<(), Failure> {
    use std::io::Read;
    let fail = |p: &Path, e: std::io::Error| Failure::from(format!("{}: {e}", p.display()));
    let mut file = File::open(output).map_err(|e| fail(output, e))?;
    let (mut digest, mut buf) = (md5::Context::new(), vec![0u8; 1 << 20]);
    loop {
        let n = file.read(&mut buf).map_err(|e| fail(output, e))?;
        if n == 0 {
            break;
        }
        digest.consume(&buf[..n]);
    }
    let mut path = output.as_os_str().to_owned();
    path.push(".md5");
    let path = PathBuf::from(path);
    fs::write(&path, format!("{:x}", digest.finalize())).map_err(|e| fail(&path, e))
}

pub(crate) fn info_line([id, number, kind, description]: [&str; 4]) -> String {
    format!("##INFO=<ID={id},Number={number},Type={kind},Description=\"{description}\">")
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.2\n##contig=<ID=a,length=9000>\n##contig=<ID=b,length=600000000>\n#CHROM\n";

    fn directory(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!("gatkrs-{name}-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        path
    }

    #[test]
    fn a_file_comes_with_its_index_or_not_at_all() {
        let root = directory("output");
        let path = root.join("x.vcf.gz");
        let input = root.join("in.vcf");
        let mut output = Output::create(&path, false).unwrap();
        output.header(HEADER, true).unwrap();
        output.record("a", 5, 7, b"a\t5\n").unwrap();
        output
            .record("b", 599_999_999, 599_999_999, b"b\t5\n")
            .unwrap();
        assert!(output.record("a", 6, 6, b"a\t6\n").is_err());
        drop(output);
        assert_eq!(fs::read_dir(&root).unwrap().count(), 0);
        for _ in 0..2 {
            let mut output = Output::create(&path, false).unwrap();
            output.header(HEADER, true).unwrap();
            output.record("b", 5, 7, b"b\t5\n").unwrap();
            output.finish(&input).unwrap();
        }
        let mut names: Vec<_> = (fs::read_dir(&root).unwrap())
            .map(|f| f.unwrap().file_name().into_string().unwrap())
            .collect();
        names.sort();
        assert_eq!(names, ["x.vcf.gz", "x.vcf.gz.csi"]);
        // An index of the other kind would be out of date.
        fs::write(root.join("x.vcf.gz.tbi"), "").unwrap();
        let mut output = Output::create(&path, false).unwrap();
        assert!(output.header(HEADER, true).is_err());
        drop(output);
        fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn lines_are_added_once() {
        let mut header = HEADER.to_owned();
        let line = "##contig=<ID=a,length=9000>".to_owned();
        add_metadata(&mut header, &["##b".into(), "##a".into(), "##b".into()]);
        assert_eq!(
            header.lines().collect::<Vec<_>>()[..4],
            ["##fileformat=VCFv4.2", "##a", "##b", line.as_str()]
        );
        assert!(header.ends_with("\n#CHROM\n"));
    }
}
