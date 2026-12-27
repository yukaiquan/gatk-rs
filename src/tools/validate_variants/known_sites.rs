//! The known sites that IDs are checked against.
use crate::{
    Failure, interval,
    vcf::{
        self,
        scan::{VcfEvent, visit_vcf},
    },
};
use std::{
    collections::{HashMap, HashSet},
    io::{BufReader, Cursor, Read},
    path::Path,
};

const LIMIT: u64 = 64 * 1024 * 1024;

struct KnownRecord {
    start: u32,
    end: u32,
    /// The largest `end` up to here, in order of `start`.
    prefix_end: u32,
    ids: Vec<String>,
}
/// The records of a `--dbsnp` file.
pub(super) struct KnownSites {
    records: HashMap<String, Vec<KnownRecord>>,
    pub dictionary: HashMap<String, i32>,
    /// Candidates looked at so far, against pathological files.
    work: usize,
}
/// Split and check an ID column.
pub(super) fn ids(value: &str) -> Result<Vec<String>, Failure> {
    if value.len() > 4096 || !value.is_ascii() || value.bytes().any(|b| b.is_ascii_whitespace()) {
        return Err(Failure::from(
            "IDS requires ASCII identifiers totaling <=4096 bytes",
        ));
    }
    let ids: Vec<_> = value.split(';').map(str::to_owned).collect();
    if ids.len() > 128 || ids.iter().any(String::is_empty) {
        return Err(Failure::from(
            "IDS supports 1..128 nonempty semicolon-separated identifiers",
        ));
    }
    Ok(ids)
}
impl KnownSites {
    pub fn load(path: &Path) -> Result<Self, Failure> {
        let prepared = vcf::input::prepare(path, true, false)?;
        let mut data = Vec::new();
        prepared
            .reader
            .take(LIMIT + 1)
            .read_to_end(&mut data)
            .map_err(|e| Failure::malformed(e.to_string()))?;
        if data.len() as u64 > LIMIT {
            return Err("known-site VCF exceeds 64 MiB".into());
        }
        let mut result = Self {
            records: HashMap::new(),
            dictionary: HashMap::new(),
            work: 0,
        };
        let mut count = 0;
        visit_vcf(
            BufReader::new(Cursor::new(data)),
            None,
            prepared.plain_counts.as_ref(),
            |event| {
                match event {
                    VcfEvent::Metadata(line) if line.starts_with("##contig=") => {
                        interval::add_contig(line, &mut result.dictionary)?
                    }
                    VcfEvent::Header(cols) if cols.len() != 8 => {
                        return Err("known-site resource must be sites-only VCF".into());
                    }
                    VcfEvent::Record(cols) => {
                        count += 1;
                        if count > 100_000 {
                            return Err("known-site resource exceeds 100000 records".into());
                        }
                        let record = result.known_record(cols)?;
                        let records = result.records.entry(cols[0].to_owned()).or_default();
                        records.push(record);
                    }
                    _ => {}
                }
                Ok(())
            },
        )?;
        for records in result.records.values_mut() {
            records.sort_by_key(|r| r.start);
            let mut max_end = 0;
            for r in records {
                max_end = max_end.max(r.end);
                r.prefix_end = max_end;
            }
        }
        Ok(result)
    }
    fn known_record(&self, cols: &[&str]) -> Result<KnownRecord, Failure> {
        let concrete = |a: &str| a.len() <= 1000 && a.bytes().all(|b| b"ACGTN".contains(&b));
        if cols[7].split(';').any(|x| x.starts_with("END="))
            || cols[4].split(',').count() > 2
            || !concrete(cols[3])
            || !cols[4].split(',').all(|a| a == "." || concrete(a))
        {
            return Err("known-site resource requires <=2 concrete ALT, alleles <=1000 bases, no END/symbolic/star".into());
        }
        let start = cols[1]
            .parse::<u32>()
            .map_err(|_| Failure::malformed("invalid known-site position"))?;
        let end = start
            .checked_add(cols[3].len() as u32 - 1)
            .ok_or("known-site span overflow")?;
        let length = self.dictionary.get(cols[0]);
        if length.is_none_or(|n| end > *n as u32) {
            return Err("known-site record outside declared dictionary".into());
        }
        Ok(KnownRecord {
            start,
            end,
            prefix_end: 0,
            ids: ids(cols[2])?,
        })
    }
    /// The IDs of the records that overlap `start..=end`.
    pub fn overlapping(
        &mut self,
        contig: &str,
        start: u32,
        end: u32,
    ) -> Result<HashSet<&str>, Failure> {
        let mut ids = HashSet::new();
        if let Some(records) = self.records.get(contig) {
            let stop = records.partition_point(|r| r.start <= end);
            for r in records[..stop].iter().rev() {
                if r.prefix_end < start {
                    break;
                }
                self.work += 1;
                if self.work > 1_000_000 {
                    return Err("known-site overlap work exceeds 1000000 candidates".into());
                }
                if r.end >= start {
                    ids.extend(r.ids.iter().map(String::as_str));
                }
            }
        }
        Ok(ids)
    }
}
