//! Bounded BAM BAI/CSI indexes sharing virtual-offset traversal. No identity digest.
use crate::{
    Failure,
    bam::{Bam, Record},
    interval::IntervalSet,
};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{Read, Seek},
    path::Path,
};
#[derive(Clone, Copy, Debug)]
pub struct Chunk {
    start: u64,
    end: u64,
}
struct RefIndex {
    bins: BTreeMap<u32, Vec<Chunk>>,
    linear: Vec<u64>,
}
pub struct BamIndex {
    references: Vec<RefIndex>,
    min_shift: u32,
    depth: u32,
}
struct Parser<'a> {
    data: &'a [u8],
    at: usize,
}
impl Parser<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N], Failure> {
        let end = self.at.checked_add(N).ok_or("BAM index offset overflow")?;
        let b = self.data.get(self.at..end).ok_or("truncated BAM index")?;
        self.at = end;
        Ok(b.try_into().expect("fixed slice"))
    }
    fn u32(&mut self) -> Result<u32, Failure> {
        Ok(u32::from_le_bytes(self.take()?))
    }
    fn u64(&mut self) -> Result<u64, Failure> {
        Ok(u64::from_le_bytes(self.take()?))
    }
    fn count(&mut self, max: u32) -> Result<usize, Failure> {
        let n = self.u32()?;
        if n > max {
            return Err("BAM index count exceeds supported bounds".into());
        }
        Ok(n as usize)
    }
}
/// Reads the part of an index that belongs to one reference sequence.
struct ReferenceParser<'a> {
    data: Parser<'a>,
    csi: bool,
    /// The number of bins of the geometry. The bin after it holds metadata.
    bin_limit: u32,
    bam_size: u64,
    /// Bins and chunks so far, over all references.
    bins: usize,
    chunks: usize,
}
impl ReferenceParser<'_> {
    /// A virtual offset, which must lie inside the BAM.
    fn offset(&mut self) -> Result<u64, Failure> {
        let offset = self.data.u64()?;
        let block = offset >> 16;
        if block > self.bam_size || (block == self.bam_size && offset & 65535 != 0) {
            return Err("BAM index virtual offset lies outside BAM".into());
        }
        Ok(offset)
    }
    fn reference(&mut self) -> Result<RefIndex, Failure> {
        let count = self.data.count((self.bin_limit + 1).min(1_000_000))?;
        self.bins += count;
        if self.bins > 1_000_000 {
            return Err("BAM index bin budget exceeded".into());
        }
        let mut bins = BTreeMap::new();
        let mut seen = HashSet::new();
        for _ in 0..count {
            let bin = self.data.u32()?;
            if bin > self.bin_limit + 1 || bin == self.bin_limit || !seen.insert(bin) {
                return Err("invalid or duplicate BAM index bin".into());
            }
            if self.csi {
                self.offset()?;
            }
            let chunks = self.data.count(1_000_000)?;
            self.chunks += chunks;
            if self.chunks > 1_000_000 {
                return Err("BAM index chunk budget exceeded".into());
            }
            if bin == self.bin_limit + 1 {
                self.metadata_bin(chunks)?;
            } else {
                bins.insert(bin, self.bin(chunks)?);
            }
        }
        let count = if self.csi {
            0
        } else {
            self.data.count(131072)?
        };
        let mut linear = Vec::new();
        let mut previous = 0;
        for _ in 0..count {
            let offset = self.offset()?;
            if offset != 0 {
                if offset < previous {
                    return Err("unordered BAM index linear offsets".into());
                }
                previous = offset;
            }
            linear.push(offset);
        }
        Ok(RefIndex { bins, linear })
    }
    fn metadata_bin(&mut self, chunks: usize) -> Result<(), Failure> {
        if chunks != 2 {
            return Err("invalid BAM index metadata bin".into());
        }
        if self.offset()? > self.offset()? {
            return Err("reversed BAM index metadata range".into());
        }
        // The numbers of mapped and unmapped reads.
        self.data.u64()?;
        self.data.u64()?;
        Ok(())
    }
    fn bin(&mut self, chunks: usize) -> Result<Vec<Chunk>, Failure> {
        let mut entries: Vec<Chunk> = Vec::new();
        for _ in 0..chunks {
            let (start, end) = (self.offset()?, self.offset()?);
            if start >= end || entries.last().is_some_and(|c| start < c.start) {
                return Err("reversed or unordered BAM index chunks".into());
            }
            entries.push(Chunk { start, end });
        }
        Ok(entries)
    }
}
impl BamIndex {
    /// Discover exactly one supported sidecar; never silently choose a stale alternative.
    pub fn adjacent(path: &Path, reference_count: usize) -> Result<Self, Failure> {
        let mut candidates = Vec::new();
        for extension in ["bai", "csi"] {
            let mut adjacent = path.as_os_str().to_os_string();
            adjacent.push(format!(".{extension}"));
            for candidate in [
                std::path::PathBuf::from(adjacent),
                path.with_extension(extension),
            ] {
                if candidate.exists() && !candidates.contains(&candidate) {
                    candidates.push(candidate);
                }
            }
        }
        if candidates.len() > 1 {
            return Err("ambiguous BAM indexes: multiple BAI/CSI sidecars exist".into());
        }
        let index_path = candidates.first().ok_or("missing BAM BAI/CSI index")?;
        let size = std::fs::metadata(path).map_err(|e| e.to_string())?.len();
        Self::open(index_path, reference_count, size)
    }
    pub fn open(path: &Path, reference_count: usize, bam_size: u64) -> Result<Self, Failure> {
        let mut data = Vec::new();
        File::open(path)
            .map_err(|e| format!("cannot read BAM index: {e}"))?
            .take(64 * 1024 * 1024 + 1)
            .read_to_end(&mut data)
            .map_err(|e| e.to_string())?;
        if data.len() > 64 * 1024 * 1024 {
            return Err("BAM index exceeds 64 MiB".into());
        }
        if data.starts_with(&[0x1f, 0x8b]) {
            let mut inflated = Vec::new();
            crate::bgzf::Bgzf::new(data.as_slice())
                .take(64 * 1024 * 1024 + 1)
                .read_to_end(&mut inflated)
                .map_err(|e| format!("invalid compressed BAM index: {e}"))?;
            if inflated.len() > 64 * 1024 * 1024 {
                return Err("decoded BAM index exceeds 64 MiB".into());
            }
            if !inflated.starts_with(b"CSI\x01") {
                return Err("compressed BAM indexes must use CSI format".into());
            }
            data = inflated;
        }
        Self::parse(&data, reference_count, bam_size)
    }
    fn parse(data: &[u8], reference_count: usize, bam_size: u64) -> Result<Self, Failure> {
        let mut p = Parser { data, at: 0 };
        let magic = p.take::<4>()?;
        let csi = magic == *b"CSI\x01";
        if !csi && magic != *b"BAI\x01" {
            return Err("unsupported BAM index (BAI or CSI required)".into());
        }
        let (min_shift, depth) = if csi {
            let min_shift = p.u32()?;
            let depth = p.u32()?;
            if min_shift > 31 || depth > 10 || min_shift + 3 * depth > 62 {
                return Err("unsupported CSI bin geometry".into());
            }
            if p.u32()? != 0 {
                return Err("CSI auxiliary payload is unsupported for BAM".into());
            }
            (min_shift, depth)
        } else {
            (14, 5)
        };
        let bin_limit = (((1u64 << (3 * (depth + 1))) - 1) / 7) as u32;
        let n = p.count(100000)?;
        if n != reference_count {
            return Err("BAM index reference count differs from BAM".into());
        }
        let mut parser = ReferenceParser {
            data: p,
            csi,
            bin_limit,
            bam_size,
            bins: 0,
            chunks: 0,
        };
        let references = (0..n)
            .map(|_| parser.reference())
            .collect::<Result<_, _>>()?;
        let mut p = parser.data;
        if data.len() - p.at == 8 {
            p.u64()?;
        }
        if p.at != data.len() {
            return Err("unexpected BAM index trailing data".into());
        }
        Ok(Self {
            references,
            min_shift,
            depth,
        })
    }
    fn chunks(&self, reference: usize, start: i32, end: i32) -> Result<Vec<Chunk>, Failure> {
        let max_position = 1u64 << (self.min_shift + 3 * self.depth);
        if start < 1 || end < start || end as u64 > max_position {
            return Err("query coordinates exceed BAM index geometry".into());
        }
        let idx = self
            .references
            .get(reference)
            .ok_or("missing BAM index reference")?;
        let beg = start as u64 - 1;
        let last = end as u64 - 1;
        // BAM index linear pruning. CSI loffsets are validated but not used to prune:
        // all overlapping bins are safe candidates, including spanning records.
        let minimum = idx.linear.get((beg >> 14) as usize).copied().unwrap_or(0);
        let mut chunks = Vec::new();
        for level in 0..=self.depth {
            let base = ((1u64 << (3 * level)) - 1) / 7;
            let shift = self.min_shift + 3 * (self.depth - level);
            let first = (base + (beg >> shift)) as u32;
            let final_bin = (base + (last >> shift)) as u32;
            // Visit populated bins only: tiny min_shift must not cause billions
            // of empty-bin iterations for a whole-contig request.
            for (_, entries) in idx.bins.range(first..=final_bin) {
                chunks.extend(entries.iter().filter(|c| c.end > minimum).copied());
            }
        }
        Ok(chunks)
    }
    pub fn visit<R: Read + Seek>(
        &self,
        bam: &mut Bam<R>,
        regions: &IntervalSet,
        mut visitor: impl FnMut(&Record) -> Result<(), Failure>,
    ) -> Result<(), Failure> {
        let header_end = bam.reader.virtual_position();
        let mut chunks = Vec::new();
        for (idx, reference) in bam.references.iter().enumerate() {
            for (start, end) in regions.ranges(&reference.name) {
                chunks.extend(self.chunks(idx, start, end.min(reference.length))?);
                if chunks.len() > 1_000_000 {
                    return Err("BAM index query chunk budget exceeded".into());
                }
            }
        }
        // Normalize valid block-end aliases before merging physical ranges.
        for c in &mut chunks {
            c.start = bam
                .reader
                .seek_virtual(c.start)
                .map_err(|e| format!("invalid BAM index chunk start: {e}"))?;
            // A zero low offset is already canonical. Do not decode the
            // next block at this exclusive endpoint: it is outside the chunk.
            if c.end & 65535 != 0 {
                c.end = bam
                    .reader
                    .seek_virtual(c.end)
                    .map_err(|e| format!("invalid BAM index chunk end: {e}"))?;
            }
            if c.start < header_end || c.start >= c.end {
                return Err("BAM index chunk crosses BAM header or is empty".into());
            }
        }
        chunks.sort_by_key(|c| (c.start, c.end));
        let mut merged: Vec<Chunk> = Vec::new();
        for c in chunks {
            if let Some(last) = merged.last_mut()
                && c.start <= last.end
            {
                last.end = last.end.max(c.end);
            } else {
                merged.push(c);
            }
        }
        let mut previous = None;
        for c in merged {
            bam.reader
                .seek_virtual(c.start)
                .map_err(|e| e.to_string())?;
            loop {
                if bam.reader.virtual_position() >= c.end {
                    break;
                }
                if !bam
                    .reader
                    .prepare_record(c.end)
                    .map_err(|e| e.to_string())?
                {
                    if bam.reader.virtual_position() != c.end {
                        return Err("BAM index chunk ends outside a record/block boundary".into());
                    }
                    break;
                }
                let offset = bam.reader.virtual_position();
                if offset >= c.end {
                    break;
                }
                let read = bam.next_record()?.ok_or("truncated indexed BAM record")?;
                if bam.reader.virtual_position() > c.end {
                    return Err("BAM index chunk ends inside a BAM record".into());
                }
                if read.reference >= 0 && read.position >= 0 {
                    let key = (read.reference, read.position);
                    if previous.is_some_and(|p| p > key) {
                        return Err("indexed BAM records are not coordinate sorted".into());
                    }
                    previous = Some(key);
                    if regions.overlaps(
                        &bam.references[read.reference as usize].name,
                        read.position + 1,
                        read.alignment_end(),
                    ) {
                        visitor(&read)?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn csi_geometry_and_truncation() {
        let mut data = b"CSI\x01".to_vec();
        for n in [14u32, 6, 0, 1, 1, 0] {
            data.extend(n.to_le_bytes());
        }
        data.extend(0u64.to_le_bytes()); // loffset
        data.extend(1u32.to_le_bytes());
        data.extend((100u64 << 16).to_le_bytes());
        data.extend((200u64 << 16).to_le_bytes());
        let idx = BamIndex::parse(&data, 1, 1000).unwrap();
        assert_eq!(idx.chunks(0, 600_000_001, 600_000_007).unwrap().len(), 1);
        for end in 0..data.len() {
            assert!(BamIndex::parse(&data[..end], 1, 1000).is_err());
        }
        for (offset, value) in [(4, u32::MAX), (8, 11), (12, 1), (16, 2), (24, 299593)] {
            let mut bad = data.clone();
            bad[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
            assert!(BamIndex::parse(&bad, 1, 1000).is_err());
        }
        data.extend(0u64.to_le_bytes());
        assert!(BamIndex::parse(&data, 1, 1000).is_ok());
        data.push(0);
        assert!(BamIndex::parse(&data, 1, 1000).is_err());
    }
    #[test]
    fn csi_sparse_extreme_geometry_is_bounded() {
        let index = BamIndex {
            min_shift: 1,
            depth: 10,
            references: vec![RefIndex {
                bins: BTreeMap::from([(
                    0,
                    vec![Chunk {
                        start: 100,
                        end: 200,
                    }],
                )]),
                linear: vec![],
            }],
        };
        assert_eq!(index.chunks(0, 1, i32::MAX).unwrap().len(), 1);
        let empty = BamIndex {
            min_shift: 0,
            depth: 0,
            references: vec![RefIndex {
                bins: BTreeMap::new(),
                linear: vec![],
            }],
        };
        assert!(empty.chunks(0, 1, 1).unwrap().is_empty());
        assert!(empty.chunks(0, 1, 2).is_err());
    }
    #[test]
    fn bounded_parser_rejects_every_truncated_structure() {
        let mut b = b"BAI\x01".to_vec();
        for n in [1u32, 1, 4681, 1] {
            b.extend(n.to_le_bytes());
        }
        for n in [100u64 << 16, 200u64 << 16] {
            b.extend(n.to_le_bytes());
        }
        b.extend(1u32.to_le_bytes());
        b.extend((100u64 << 16).to_le_bytes());
        assert!(BamIndex::parse(&b, 1, 1000).is_ok());
        for end in 0..b.len() {
            assert!(
                BamIndex::parse(&b[..end], 1, 1000).is_err(),
                "accepted prefix {end}"
            );
        }
        b.extend(0u64.to_le_bytes());
        assert!(BamIndex::parse(&b, 1, 1000).is_ok());
        b.push(0);
        assert!(BamIndex::parse(&b, 1, 1000).is_err());
    }
    #[test]
    fn hierarchical_bins_cover_window_edges_and_linear_pruning() {
        let mut index = BamIndex {
            min_shift: 14,
            depth: 5,
            references: vec![RefIndex {
                bins: BTreeMap::from([
                    (
                        0,
                        vec![Chunk {
                            start: 100,
                            end: 120,
                        }],
                    ),
                    (
                        4681,
                        vec![Chunk {
                            start: 200,
                            end: 220,
                        }],
                    ),
                    (
                        4682,
                        vec![Chunk {
                            start: 300,
                            end: 320,
                        }],
                    ),
                ]),
                linear: vec![0, 0],
            }],
        };
        let starts = |chunks: Vec<Chunk>| chunks.iter().map(|c| c.start).collect::<Vec<_>>();
        assert_eq!(starts(index.chunks(0, 1, 16384).unwrap()), vec![100, 200]);
        assert_eq!(
            starts(index.chunks(0, 16385, 16385).unwrap()),
            vec![100, 300]
        );
        assert_eq!(
            starts(index.chunks(0, 16384, 16385).unwrap()),
            vec![100, 200, 300]
        );
        index.references[0].linear[1] = 300;
        assert_eq!(starts(index.chunks(0, 16385, 16385).unwrap()), vec![300]);
        assert!(index.chunks(0, 1, (1 << 29) + 1).is_err());
    }
}
