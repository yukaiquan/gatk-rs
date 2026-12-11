//! Limited CSI/full-scan association checking for bounded experimental gVCF input.
//! Does not prove source identity, loffset correctness or arbitrary query equivalence.
use std::{cell::Cell, fs::File, io::BufRead, rc::Rc};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const LIMIT: u64 = 1 << 20;
pub fn read_checked(data: File, index: File) -> Result<String> {
    for f in [&data, &index] {
        if !f.metadata()?.is_file() || f.metadata()?.len() > LIMIT {
            return Err("association input requires regular files <=1 MiB".into());
        }
    }
    read_streams(data, index)
}
/// Immutable bounded snapshots, so decoding and association see the same bytes.
pub(crate) fn read_snapshots(data: &[u8], index: &[u8]) -> Result<String> {
    if data.len() as u64 > LIMIT || index.len() as u64 > LIMIT {
        return Err("association snapshot budget".into());
    }
    read_streams(std::io::Cursor::new(data), std::io::Cursor::new(index))
}
fn read_streams(data: impl std::io::Read, index: impl std::io::Read) -> Result<String> {
    let index = crate::vcf_csi::parse(
        crate::vcf_index_stream::Lines::complete(index).with_decoded_limit(LIMIT),
    )?;
    let offsets = Rc::new(Cell::new((0, 0)));
    let mut reader = crate::vcf_index_stream::Lines::complete_with_offsets(data, offsets.clone())
        .with_decoded_limit(LIMIT);
    let mut text = String::new();
    let mut records = Vec::new();
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        if !line.starts_with('#') {
            let f: Vec<_> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
            if f.len() < 8 {
                return Err("association requires VCF records".into());
            }
            let pos: u64 = f[1].parse()?;
            let start = pos.checked_sub(1).ok_or("invalid VCF position")?;
            let mut end = start
                .checked_add(f[3].len() as u64)
                .ok_or("REF span overflow")?;
            let mut seen_end = false;
            for tag in f[7].split(';') {
                if let Some(value) = tag.strip_prefix("END=") {
                    if seen_end {
                        return Err("duplicate END".into());
                    }
                    seen_end = true;
                    end = value.parse()?;
                }
            }
            records.push(crate::vcf_csi::Record {
                contig: f[0].to_owned(),
                start,
                end,
                offsets: offsets.get(),
            });
        }
        text.push_str(&line);
    }
    index.check_records(&records)?;
    Ok(text)
}
