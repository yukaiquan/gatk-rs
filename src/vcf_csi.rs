//! Bounded CSI structure validation for full scans only; never proves association.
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
    parse(reader).map(|_| ())
}
struct Bin {
    id: u32,
    chunks: Vec<(u64, u64)>,
}
pub(crate) struct Index {
    depth: u32,
    names: Vec<String>,
    bins: Vec<Vec<Bin>>,
}
pub(crate) fn parse(reader: impl Read) -> Result<Index, String> {
    let mut data = Vec::new();
    reader
        .take(crate::tabix::MAX_INDEX_BYTES + 1)
        .read_to_end(&mut data)
        .map_err(|e| e.to_string())?;
    if data.len() as u64 > crate::tabix::MAX_INDEX_BYTES {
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
    let mut ordered_names = Vec::new();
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
        ordered_names.push(String::from_utf8(name.to_vec()).map_err(|e| e.to_string())?);
    }
    let refs = p.u32()? as usize;
    if refs > 100000 || refs != seen.len() || refs > p.0.len() / 4 {
        return Err("CSI reference count mismatch/budget".into());
    }
    let limit = ((1u32 << (3 * (depth + 1))) - 1) / 7;
    let mut total_bins = 0usize;
    let mut total_chunks = 0usize;
    let mut references = Vec::new();
    for _ in 0..refs {
        let mut reference = Vec::new();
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
            let mut ranges = Vec::new();
            let mut previous = 0;
            for _ in 0..chunks {
                let begin = p.u64()?;
                let end = p.u64()?;
                if !pseudo && (begin >= end || begin < previous) {
                    return Err("invalid CSI chunk offsets".into());
                }
                if !pseudo {
                    ranges.push((begin, end));
                }
                previous = begin;
            }
            if !pseudo {
                reference.push(Bin {
                    id: bin,
                    chunks: ranges,
                });
            }
        }
        references.push(reference);
    }
    if !matches!(p.0.len(), 0 | 8) {
        return Err("unexpected trailing CSI data".into());
    }
    Ok(Index {
        depth,
        names: ordered_names,
        bins: references,
    })
}

/// Limited full-scan association evidence, not file identity or query equivalence.
pub(crate) struct Record {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub offsets: (u64, u64),
}
impl Index {
    pub(crate) fn check_records(&self, records: &[Record]) -> Result<(), String> {
        let work_per_record = self.names.len()
            + self
                .bins
                .iter()
                .flatten()
                .map(|bin| 1 + bin.chunks.len())
                .sum::<usize>();
        if work_per_record.saturating_mul(records.len()) > 1_000_000 {
            return Err("CSI association comparison budget exceeded".into());
        }
        let mut boundaries = HashSet::new();
        for r in records {
            if r.start >= r.end || r.offsets.0 >= r.offsets.1 {
                return Err("invalid scanned record geometry".into());
            }
            boundaries.extend([r.offsets.0, r.offsets.1]);
        }
        for bins in &self.bins {
            for bin in bins {
                for &(a, b) in &bin.chunks {
                    if !boundaries.contains(&a) || !boundaries.contains(&b) {
                        return Err("CSI chunk does not end at scanned record boundaries".into());
                    }
                }
            }
        }
        for r in records {
            let i = self
                .names
                .iter()
                .position(|n| n == &r.contig)
                .ok_or("scanned contig missing from CSI")?;
            let covered = self.bins[i].iter().any(|bin| {
                let ancestor = (0..=self.depth).any(|level| {
                    let shift = 14 + 3 * (self.depth - level);
                    let offset = ((1_u64 << (3 * level)) - 1) / 7;
                    let first = r.start >> shift;
                    first == ((r.end - 1) >> shift) && offset + first == bin.id as u64
                });
                ancestor
                    && bin
                        .chunks
                        .iter()
                        .any(|&(a, b)| a <= r.offsets.0 && b >= r.offsets.1)
            });
            if !covered {
                return Err("CSI does not cover scanned record position/offset".into());
            }
        }
        Ok(())
    }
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
    fn finite_association_boundaries_and_position() {
        let index = parse(&one()[..]).unwrap();
        let record = |contig: &str, start, offsets| Record {
            contig: contig.to_owned(),
            start,
            end: start + 1,
            offsets,
        };
        assert!(index.check_records(&[record("a", 9, (100, 200))]).is_ok());
        assert!(index.check_records(&[record("b", 9, (100, 200))]).is_err());
        assert!(
            index
                .check_records(&[record("a", 40000, (100, 200))])
                .is_err()
        );
        assert!(index.check_records(&[record("a", 9, (101, 200))]).is_err());
        assert!(index.check_records(&[record("a", 9, (100, 199))]).is_err());
        assert!(index.check_records(&[]).is_err());
    }
    #[test]
    fn association_work_budget_includes_chunks() {
        let index = Index {
            depth: 6,
            names: vec!["a".into()],
            bins: vec![vec![Bin {
                id: 37449,
                chunks: vec![(100, 200); 1000],
            }]],
        };
        let records: Vec<_> = (0..1000)
            .map(|_| Record {
                contig: "a".into(),
                start: 9,
                end: 10,
                offsets: (100, 200),
            })
            .collect();
        assert_eq!(
            index.check_records(&records).unwrap_err(),
            "CSI association comparison budget exceeded"
        );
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
