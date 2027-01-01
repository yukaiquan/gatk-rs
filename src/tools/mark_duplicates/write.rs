//! Writing the output BAM, its index and its MD5.
use super::header::{Header, bytes};
use crate::Failure;
use gatk_rust::calling::files;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

/// Uncompressed bytes per BGZF block, as HTSlib.
const BLOCK: usize = 0xff00;
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

pub(super) struct BamWriter {
    path: String,
    output: files::Output,
    out: BufWriter<File>,
    pending: Vec<u8>,
    compressed: Vec<u8>,
    deflater: flate2::Compress,
    /// Only with `--CREATE_MD5_FILE true`.
    md5: Option<md5::Context>,
}

fn fail(path: &str, e: std::io::Error) -> Failure {
    Failure::from(format!("cannot write {path}: {e}"))
}

impl BamWriter {
    pub(super) fn create(
        path: &str,
        level: u32,
        md5: bool,
        header: &Header,
    ) -> Result<Self, Failure> {
        let (output, file) = files::Output::create(Path::new(path))?;
        let mut writer = Self {
            path: path.to_owned(),
            output,
            out: BufWriter::with_capacity(1 << 20, file),
            pending: Vec::with_capacity(2 * BLOCK),
            compressed: Vec::with_capacity(BLOCK + 1024),
            deflater: flate2::Compress::new(flate2::Compression::new(level), false),
            md5: md5.then(md5::Context::new),
        };
        let text = bytes(&header.text());
        let mut head = b"BAM\x01".to_vec();
        head.extend_from_slice(&(text.len() as i32).to_le_bytes());
        head.extend_from_slice(&text);
        head.extend_from_slice(&(header.sequences.len() as i32).to_le_bytes());
        for s in &header.sequences {
            let name = bytes(&s.name);
            head.extend_from_slice(&(name.len() as i32 + 1).to_le_bytes());
            head.extend_from_slice(&name);
            head.push(0);
            head.extend_from_slice(&s.length.to_le_bytes());
        }
        writer.write(&head)?;
        // HTSJDK starts the records in a new block.
        writer.flush_block()?;
        Ok(writer)
    }

    pub(super) fn write(&mut self, data: &[u8]) -> Result<(), Failure> {
        self.pending.extend_from_slice(data);
        while self.pending.len() >= BLOCK {
            self.flush_block()?;
        }
        Ok(())
    }

    fn emit(&mut self, bytes: &[u8]) -> Result<(), Failure> {
        if let Some(md5) = &mut self.md5 {
            md5.consume(bytes);
        }
        self.out.write_all(bytes).map_err(|e| fail(&self.path, e))
    }

    fn flush_block(&mut self) -> Result<(), Failure> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let n = self.pending.len().min(BLOCK);
        self.compressed.clear();
        self.deflater.reset();
        self.deflater
            .compress_vec(
                &self.pending[..n],
                &mut self.compressed,
                flate2::FlushCompress::Finish,
            )
            .map_err(|e| Failure::from(format!("compression failed: {e}")))?;
        let mut crc = flate2::Crc::new();
        crc.update(&self.pending[..n]);
        let size = self.compressed.len() + 26;
        let mut header = [31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 0, 0];
        header[16..18].copy_from_slice(&((size - 1) as u16).to_le_bytes());
        let mut trailer = [0; 8];
        trailer[..4].copy_from_slice(&crc.sum().to_le_bytes());
        trailer[4..].copy_from_slice(&(n as u32).to_le_bytes());
        self.emit(&header)?;
        let compressed = std::mem::take(&mut self.compressed);
        let written = self.emit(&compressed);
        self.compressed = compressed;
        written?;
        self.emit(&trailer)?;
        self.pending.drain(..n);
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<(), Failure> {
        while !self.pending.is_empty() {
            self.flush_block()?;
        }
        self.emit(&EOF)?;
        self.out.flush().map_err(|e| fail(&self.path, e))?;
        self.output.publish()?;
        if let Some(md5) = self.md5.take() {
            let digest = format!("{:x}", md5.finalize());
            let path = format!("{}.md5", self.path);
            files::write(Path::new(&path), digest.as_bytes())?;
        }
        Ok(())
    }
}

/// `--CREATE_INDEX true`: the index next to the output, named as HTSJDK
/// names it (`out.bai` for `out.bam`). References longer than 512 Mb do not
/// fit a BAI; then a CSI is written as `out.bam.csi`.
pub(super) fn index(path: &str) -> Result<(), Failure> {
    use noodles::bam;
    let index =
        bam::fs::index(path).map_err(|e| Failure::from(format!("cannot index {path}: {e}")))?;
    match index {
        bam::Index::Bai(bai) => {
            let target = match path.strip_suffix(".bam") {
                Some(base) => format!("{base}.bai"),
                None => format!("{path}.bai"),
            };
            bam::bai::fs::write(&target, &bai).map_err(|e| fail(&target, e))
        }
        bam::Index::Csi(csi) => {
            let target = format!("{path}.csi");
            noodles::csi::fs::write(&target, &csi).map_err(|e| fail(&target, e))
        }
    }
}

/// The time now as Java's `Date.toString` writes it, in UTC.
pub(super) fn java_date_now() -> String {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    let days = seconds.div_euclid(86_400);
    let rest = seconds.rem_euclid(86_400);
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    let weekday = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"][days.rem_euclid(7) as usize];
    let months = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    format!(
        "{weekday} {} {day:02} {:02}:{:02}:{:02} UTC {year}",
        months[(month - 1) as usize],
        rest / 3600,
        rest / 60 % 60,
        rest % 60
    )
}
