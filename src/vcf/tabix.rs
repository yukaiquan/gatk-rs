//! Structural TBI validation for sequential counting, not indexed traversal.
//! Format: https://samtools.github.io/hts-specs/tabix.pdf
use std::io::Read;

pub const MAX_INDEX_BYTES: u64 = 64 * 1024 * 1024;

pub fn validate<R: Read>(reader: R) -> Result<(), String> {
    let mut bytes = Vec::new();
    reader
        .take(MAX_INDEX_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() as u64 > MAX_INDEX_BYTES {
        return Err("TBI exceeds supported 64 MiB decompressed limit".into());
    }
    validate_bytes(&bytes)
}

fn validate_bytes(mut bytes: &[u8]) -> Result<(), String> {
    fn take<'a>(bytes: &mut &'a [u8], n: usize) -> Result<&'a [u8], String> {
        if bytes.len() < n {
            return Err("truncated TBI".into());
        }
        let (value, rest) = bytes.split_at(n);
        *bytes = rest;
        Ok(value)
    }
    fn integer(bytes: &mut &[u8]) -> Result<u32, String> {
        Ok(u32::from_le_bytes(take(bytes, 4)?.try_into().unwrap()))
    }
    fn count(bytes: &mut &[u8]) -> Result<usize, String> {
        let value = integer(bytes)?;
        if value > i32::MAX as u32 {
            return Err("negative TBI count".into());
        }
        Ok(value as usize)
    }
    if take(&mut bytes, 4)? != b"TBI\x01" {
        return Err("unsupported index magic (expected TBI)".into());
    }
    let references = count(&mut bytes)?;
    let format = integer(&mut bytes)?;
    let seq = integer(&mut bytes)?;
    let begin = integer(&mut bytes)?;
    let end = integer(&mut bytes)?;
    let meta = integer(&mut bytes)?;
    let skip = integer(&mut bytes)?;
    if (format, seq, begin, end, meta, skip) != (2, 1, 2, 0, 35, 0) {
        return Err("only standard VCF TBI configuration is supported".into());
    }
    let length = count(&mut bytes)?;
    let names = take(&mut bytes, length)?;
    if names.iter().filter(|b| **b == 0).count() != references
        || (length > 0 && names.last() != Some(&0))
    {
        return Err("TBI reference-name count mismatch".into());
    }
    // Bounds derive from remaining bytes; counts never control an allocation.
    if references > bytes.len() / 8 {
        return Err("truncated TBI reference table".into());
    }
    for _ in 0..references {
        let bins = count(&mut bytes)?;
        if bins > bytes.len() / 8 {
            return Err("truncated TBI bin table".into());
        }
        for _ in 0..bins {
            let _bin = integer(&mut bytes)?;
            let chunks = count(&mut bytes)?;
            let size = chunks.checked_mul(16).ok_or("TBI size overflow")?;
            take(&mut bytes, size)?;
        }
        let intervals = count(&mut bytes)?;
        let size = intervals.checked_mul(8).ok_or("TBI size overflow")?;
        take(&mut bytes, size)?;
    }
    if !matches!(bytes.len(), 0 | 8) {
        return Err("unexpected trailing TBI data".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;
    fn empty_index() -> Vec<u8> {
        let mut data = b"TBI\x01".to_vec();
        for i in [0u32, 2, 1, 2, 0, 35, 0, 0] {
            data.extend(i.to_le_bytes());
        }
        data
    }
    #[test]
    fn valid_empty_reference_table() {
        assert!(validate_bytes(&empty_index()).is_ok());
    }
    #[test]
    fn truncation_and_hostile_counts() {
        let data = empty_index();
        for n in 0..data.len() {
            assert!(validate_bytes(&data[..n]).is_err());
        }
        let mut hostile = data;
        hostile[4..8].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(validate_bytes(&hostile).is_err());
    }
    #[test]
    fn read_errors_are_reported() {
        struct Broken;
        impl Read for Broken {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::other("broken"))
            }
        }
        assert!(validate(Broken).is_err());
    }
}
