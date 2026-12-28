//! Bounded flat collections of IDs or sample names; list-file entries are literal, not
//! recursive arguments.
use crate::Failure;
use std::{collections::HashSet, fs::File, io::Read};
const MAX_BYTES: usize = 8 * 1024 * 1024;
const MAX_IDS: usize = 100_000;
#[derive(Default)]
pub struct IdSet {
    values: HashSet<String>,
    bytes: usize,
}
impl IdSet {
    pub fn add_argument(&mut self, value: &str) -> Result<(), Failure> {
        if value == "null" {
            self.values.clear();
            self.bytes = 0;
        } else if value.ends_with(".list") || value.ends_with(".args") {
            let file =
                File::open(value).map_err(|e| Failure::cli(format!("ID list {value}: {e}")))?;
            let mut bytes = Vec::new();
            file.take((MAX_BYTES + 1) as u64)
                .read_to_end(&mut bytes)
                .map_err(|e| Failure::cli(format!("ID list {value}: {e}")))?;
            if bytes.len() > MAX_BYTES {
                return Err(Failure::from("ID list exceeds 8 MiB limit"));
            }
            let text = std::str::from_utf8(&bytes)
                .map_err(|_| Failure::from("ID lists require valid UTF-8"))?;
            for line in text.split(['\r', '\n']) {
                // Match Java String.trim, not Unicode whitespace normalization.
                let line = line.trim_matches(|c: char| c <= '\u{20}');
                if !line.is_empty() && !line.starts_with('#') {
                    self.insert(line)?;
                }
            }
        } else {
            self.insert(value)?;
        }
        Ok(())
    }
    fn insert(&mut self, value: &str) -> Result<(), Failure> {
        if !self.values.contains(value) {
            if self.values.len() == MAX_IDS || value.len() > MAX_BYTES - self.bytes {
                return Err(Failure::from(
                    "ID collection exceeds 100000 IDs or 8 MiB limit",
                ));
            }
            self.bytes += value.len();
            self.values.insert(value.to_owned());
        }
        Ok(())
    }
    pub fn into_values(self) -> HashSet<String> {
        self.values
    }
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }
    pub fn matches(&self, ids: &str) -> bool {
        let trimmed = ids.trim_end_matches(';');
        // Java split discards all trailing empty tokens, including an all-delimiter field.
        !trimmed.is_empty() && trimmed.split(';').any(|id| self.values.contains(id))
    }
}
