//! Independently written bounded reader for TIDX v3 linear and interval-tree index layouts.
use std::{collections::HashMap, io::Read};

struct Cursor<'a>(&'a [u8]);
impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        if n > self.0.len() {
            return Err("truncated Tribble index".into());
        }
        let (v, rest) = self.0.split_at(n);
        self.0 = rest;
        Ok(v)
    }
    fn number(&mut self) -> Result<u32, String> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn count(&mut self) -> Result<usize, String> {
        let n = self.number()?;
        if n > i32::MAX as u32 {
            return Err("negative index count".into());
        }
        Ok(n as usize)
    }
    fn wide(&mut self) -> Result<u64, String> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn text(&mut self) -> Result<&'a str, String> {
        let n = self
            .0
            .iter()
            .position(|b| *b == 0)
            .ok_or("unterminated index string")?;
        let v = self.take(n + 1)?;
        std::str::from_utf8(&v[..n]).map_err(|_| "non-UTF8 index string".into())
    }
}

pub fn validate<R: Read>(
    reader: R,
    file_size: u64,
) -> Result<Option<HashMap<String, u64>>, String> {
    const LIMIT: u64 = 64 * 1024 * 1024;
    let mut bytes = Vec::new();
    reader
        .take(LIMIT + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() as u64 > LIMIT {
        return Err("Tribble index exceeds 64 MiB limit".into());
    }
    let mut c = Cursor(&bytes);
    if c.take(4)? != b"TIDX" {
        return Err("invalid TIDX magic".into());
    }
    let kind = c.number()?;
    if !matches!(kind, 1 | 2) || c.number()? != 3 {
        return Err("only TIDX v3 linear/interval-tree indices are supported".into());
    }
    let _stored_path = c.text()?;
    if c.wide()? != file_size {
        return Err("index/data file-size mismatch; rebuild index".into());
    }
    let _timestamp = c.wide()?;
    if !c.text()?.is_empty() {
        return Err("MD5-bearing Tribble index verification is not supported".into());
    }
    if c.number()? != 0 {
        return Err("nonzero Tribble flags are not supported".into());
    }
    let properties = c.count()?;
    if properties > c.0.len() / 2 {
        return Err("truncated property table".into());
    }
    for _ in 0..properties {
        c.text()?;
        c.text()?;
    }
    let tree = kind == 2;
    let chromosomes = c.count()?;
    if chromosomes > c.0.len() / (if tree { 6 } else { 29 }) {
        return Err("truncated chromosome table".into());
    }
    let mut counts = HashMap::new();
    for _ in 0..chromosomes {
        let name = c.text()?.to_owned();
        if tree {
            if name.is_empty() || counts.insert(name, 0).is_some() {
                return Err("empty or duplicate index contig".into());
            }
            validate_tree(&mut c, file_size)?;
        } else {
            if name.is_empty() || c.count()? == 0 {
                return Err("invalid contig/bin width".into());
            }
            let features = validate_bins(&mut c, file_size)?;
            if counts.insert(name, features).is_some() {
                return Err("duplicate index contig".into());
            }
        }
    }
    if !c.0.is_empty() {
        return Err("trailing Tribble index bytes".into());
    }
    // Tree blocks do not contain feature counts. Do not invent a count check.
    Ok(if tree { None } else { Some(counts) })
}

/// Check the interval tree of a contig.
fn validate_tree(c: &mut Cursor, file_size: u64) -> Result<(), String> {
    let blocks = c.count()?;
    if blocks > c.0.len() / 20 {
        return Err("truncated interval-tree blocks".into());
    }
    for _ in 0..blocks {
        let start = c.count()?;
        let end = c.count()?;
        let offset = c.wide()?;
        let size = c.count()? as u64;
        if start == 0 || end < start || size == 0 {
            return Err("invalid interval-tree coordinates/block size".into());
        }
        if offset.checked_add(size).is_none_or(|end| end > file_size) {
            return Err("interval-tree block outside data file".into());
        }
    }
    Ok(())
}

/// Check the linear index of a contig, after its bin width. Returns the number of
/// its features.
fn validate_bins(c: &mut Cursor, file_size: u64) -> Result<u64, String> {
    let bins = c.count()?;
    let _longest = c.count()?;
    if c.number()? != 0 {
        return Err("legacy Tribble v3 blocks are not supported".into());
    }
    let features = c.count()? as u64;
    if bins >= c.0.len() / 8 {
        return Err("truncated block table".into());
    }
    let mut previous = c.wide()?;
    if previous > file_size {
        return Err("index offset outside data file".into());
    }
    for _ in 0..bins {
        let next = c.wide()?;
        if next < previous || next > file_size {
            return Err("invalid index block offsets".into());
        }
        previous = next;
    }
    Ok(features)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn empty() -> Vec<u8> {
        let mut b = b"TIDX".to_vec();
        for n in [1u32, 3] {
            b.extend(n.to_le_bytes());
        }
        b.extend(b"file\0");
        b.extend(0u64.to_le_bytes());
        b.extend(0u64.to_le_bytes());
        b.push(0);
        for _ in 0..3 {
            b.extend(0u32.to_le_bytes());
        }
        b
    }
    #[test]
    fn bounded_truncation_and_size_checks() {
        let b = empty();
        assert!(validate(&b[..], 0).unwrap().unwrap().is_empty());
        for n in 0..b.len() {
            assert!(validate(&b[..n], 0).is_err());
        }
        assert!(validate(&b[..], 1).is_err());
    }
    #[test]
    fn tree_blocks_reject_truncation_overflow_and_invalid_coordinates() {
        let mut bytes = empty();
        bytes[4..8].copy_from_slice(&2u32.to_le_bytes());
        bytes[17..25].copy_from_slice(&100u64.to_le_bytes());
        let chromosomes = bytes.len() - 4;
        bytes[chromosomes..].copy_from_slice(&1u32.to_le_bytes());
        bytes.extend(b"1\0");
        let count_offset = bytes.len();
        bytes.extend(2u32.to_le_bytes());
        let block_offset = bytes.len();
        for (start, end, offset, size) in [(10u32, 20u32, 30u64, 10u32), (15, 25, 40, 20)] {
            bytes.extend(start.to_le_bytes());
            bytes.extend(end.to_le_bytes());
            bytes.extend(offset.to_le_bytes());
            bytes.extend(size.to_le_bytes());
        }
        assert_eq!(validate(&bytes[..], 100).unwrap(), None);
        for n in 0..bytes.len() {
            assert!(validate(&bytes[..n], 100).is_err());
        }
        for (offset, value) in [
            (count_offset, u32::MAX),
            (block_offset, 0),
            (block_offset, 21),
            (block_offset + 4, u32::MAX),
            (block_offset + 16, 0),
            (block_offset + 16, 100),
        ] {
            let mut bad = bytes.clone();
            bad[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
            assert!(validate(&bad[..], 100).is_err());
        }
        let mut overflow = bytes.clone();
        overflow[block_offset + 8..block_offset + 16].copy_from_slice(&u64::MAX.to_le_bytes());
        assert!(validate(&overflow[..], 100).is_err());
        let mut trailing = bytes.clone();
        trailing.push(0);
        assert!(validate(&trailing[..], 100).is_err());
        let mut duplicate = bytes;
        duplicate[chromosomes..chromosomes + 4].copy_from_slice(&2u32.to_le_bytes());
        duplicate.extend(b"1\0");
        duplicate.extend(0u32.to_le_bytes());
        assert!(validate(&duplicate[..], 100).is_err());
    }
}
