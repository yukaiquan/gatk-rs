//! Checks the structure of a VCF CSI index, not that it belongs to the file.
use std::{collections::HashSet, io::Read};
struct Parser<'a>(&'a [u8]);
impl<'a> Parser<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        if n > self.0.len() {
            return Err("truncated VCF CSI".into());
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    fn u32(&mut self) -> Result<u32, String> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64, String> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
}
pub fn validate(reader: impl Read) -> Result<(), String> {
    let mut data = Vec::new();
    reader
        .take(crate::vcf::tabix::MAX_INDEX_BYTES + 1)
        .read_to_end(&mut data)
        .map_err(|e| e.to_string())?;
    if data.len() as u64 > crate::vcf::tabix::MAX_INDEX_BYTES {
        return Err("CSI exceeds 64 MiB decompressed limit".into());
    }
    let mut p = Parser(&data);
    if p.take(4)? != b"CSI\x01" {
        return Err("expected CSI magic".into());
    }
    let shift = p.u32()?;
    let depth = p.u32()?;
    if shift != 14 || depth > 8 {
        return Err("VCF CSI requires min_shift 14 and depth 0..8".into());
    }
    let aux_len = p.u32()? as usize;
    let mut aux = Parser(p.take(aux_len)?);
    for expected in [2, 1, 2, 0, 35, 0] {
        if aux.u32()? != expected {
            return Err("CSI requires standard VCF configuration".into());
        }
    }
    let length = aux.u32()? as usize;
    if length > 8 * 1024 * 1024 {
        return Err("CSI names exceed 8 MiB".into());
    }
    let names = aux.take(length)?;
    if !aux.0.is_empty() || (!names.is_empty() && names.last() != Some(&0)) {
        return Err("invalid CSI auxiliary names".into());
    }
    let mut seen = HashSet::new();
    for name in names
        .strip_suffix(&[0])
        .unwrap_or(names)
        .split(|b| *b == 0)
        .filter(|n| !names.is_empty() || !n.is_empty())
    {
        if name.is_empty()
            || name.len() > 1024
            || !name.iter().all(u8::is_ascii_graphic)
            || !seen.insert(name)
            || seen.len() > 100000
        {
            return Err("invalid or duplicate CSI reference name".into());
        }
    }
    let refs = p.u32()? as usize;
    if refs > 100000 || refs != seen.len() || refs > p.0.len() / 4 {
        return Err("CSI reference count mismatch/budget".into());
    }
    let limit = ((1u32 << (3 * (depth + 1))) - 1) / 7;
    let mut total_bins = 0usize;
    let mut total_chunks = 0usize;
    for _ in 0..refs {
        let n = p.u32()? as usize;
        total_bins += n;
        if n > p.0.len() / 16 || total_bins > 1_000_000 {
            return Err("invalid CSI bin count".into());
        }
        let mut bins = HashSet::new();
        for _ in 0..n {
            let bin = p.u32()?;
            let _loffset = p.u64()?;
            let chunks = p.u32()? as usize;
            total_chunks += chunks;
            if total_chunks > 2_000_000 {
                return Err("CSI chunk budget exceeded".into());
            }
            let pseudo = bin == limit + 1;
            if (bin >= limit && !pseudo)
                || !bins.insert(bin)
                || chunks > p.0.len() / 16
                || (pseudo && chunks != 2)
            {
                return Err("invalid CSI bin/chunk table".into());
            }
            let mut previous = 0;
            for _ in 0..chunks {
                let begin = p.u64()?;
                let end = p.u64()?;
                if !pseudo && (begin >= end || begin < previous) {
                    return Err("invalid CSI chunk offsets".into());
                }
                previous = begin;
            }
        }
    }
    if !matches!(p.0.len(), 0 | 8) {
        return Err("unexpected trailing CSI data".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn one() -> Vec<u8> {
        let mut b = b"CSI\x01".to_vec();
        for x in [14u32, 6, 30, 2, 1, 2, 0, 35, 0, 2] {
            b.extend(x.to_le_bytes());
        }
        b.extend(b"a\0");
        for x in [1u32, 1, 37449] {
            b.extend(x.to_le_bytes());
        }
        b.extend(0u64.to_le_bytes());
        b.extend(1u32.to_le_bytes());
        b.extend(100u64.to_le_bytes());
        b.extend(200u64.to_le_bytes());
        b
    }
    #[test]
    fn exact_structure_and_truncation() {
        let b = one();
        assert!(validate(&b[..]).is_ok());
        for n in 0..b.len() {
            assert!(validate(&b[..n]).is_err(), "{n}");
        }
        let mut trailer = b.clone();
        trailer.push(0);
        assert!(validate(&trailer[..]).is_err());
        let mut reversed = b;
        let n = reversed.len();
        reversed[n - 8..].copy_from_slice(&50u64.to_le_bytes());
        assert!(validate(&reversed[..]).is_err());
    }
    #[test]
    fn hostile_geometry_aux_and_counts() {
        for (offset, value) in [
            (4, 31u32),
            (8, 32),
            (12, u32::MAX),
            (16, 1),
            (46, u32::MAX),
            (50, u32::MAX),
        ] {
            let mut b = one();
            b[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
            assert!(validate(&b[..]).is_err(), "{offset}");
        }
    }
}
