//! Owned, bounded form of the verified right-shift coordinate window.
use crate::{Failure, select_stream::Stage};
use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashMap},
};
#[derive(Default)]
pub struct Window {
    dictionary: HashMap<String, (usize, u64)>,
    source: Option<(usize, u64)>,
    pending: BinaryHeap<Reverse<(u64, usize, String)>>,
    ordinal: usize,
    bytes: usize,
}
impl Window {
    pub fn metadata(&mut self, line: &str) -> Result<(), Failure> {
        if !line.starts_with("##contig=") {
            return Ok(());
        }
        let mut one = HashMap::new();
        crate::interval::add_contig(line, &mut one)?;
        let (name, length) = one.into_iter().next().ok_or("missing trim contig")?;
        let rank = self.dictionary.len();
        if rank == 10_000
            || self
                .dictionary
                .insert(name, (rank, length as u64))
                .is_some()
        {
            return Err("stream trim requires unique dictionary contigs, at most 10000".into());
        }
        Ok(())
    }
    pub fn source(&mut self, cols: &[&str], stage: &mut Stage) -> Result<(), Failure> {
        let &(rank, length) = self
            .dictionary
            .get(cols[0])
            .ok_or("stream trim requires a complete ordered contig dictionary")?;
        let pos = cols[1]
            .parse::<u64>()
            .map_err(|_| Failure::from("invalid trim source POS"))?;
        if pos == 0 || pos > length {
            return Err("trim source position outside contig".into());
        }
        if let Some((previous_rank, previous_pos)) = self.source {
            if rank < previous_rank || (rank == previous_rank && pos < previous_pos) {
                return Err("stream trim requires input in dictionary/POS order".into());
            }
            if rank != previous_rank {
                self.finish(stage)?;
            }
        }
        self.source = Some((rank, pos));
        Ok(())
    }
    pub fn push(&mut self, row: String, stage: &mut Stage) -> Result<(), Failure> {
        let mut cols = row.split('\t');
        let chrom = cols.next().ok_or("missing projected CHROM")?;
        let pos = cols
            .next()
            .ok_or("missing projected POS")?
            .parse::<u64>()
            .map_err(|_| Failure::from("invalid projected POS"))?;
        let &(rank, length) = self
            .dictionary
            .get(chrom)
            .ok_or("unknown projected contig")?;
        let (source_rank, source_pos) = self.source.ok_or("missing source coordinate")?;
        if rank != source_rank
            || pos > length
            || pos.checked_sub(source_pos).is_none_or(|shift| shift > 20)
        {
            return Err("stream trim projection exceeds verified 0-20 base right shift".into());
        }
        // Same conservative frontier as reorder_projected: future projected POS
        // is at least current projected POS - 20. Strict inequality preserves ties.
        let lower = pos.saturating_sub(20);
        while self
            .pending
            .peek()
            .is_some_and(|Reverse((p, _, _))| *p < lower)
        {
            self.emit(stage)?;
        }
        if self.pending.len() == 100_000 {
            return Err("trim window exceeds 100000 pending records".into());
        }
        if row.len() + 1 > 8 * 1024 * 1024 - self.bytes {
            return Err("trim window exceeds 8 MiB pending text".into());
        }
        self.bytes += row.len() + 1;
        self.pending.push(Reverse((pos, self.ordinal, row)));
        self.ordinal = self
            .ordinal
            .checked_add(1)
            .ok_or("trim record ordinal overflow")?;
        Ok(())
    }
    fn emit(&mut self, stage: &mut Stage) -> Result<(), Failure> {
        let Reverse((_, _, row)) = self.pending.pop().ok_or("empty trim window")?;
        self.bytes -= row.len() + 1;
        stage.write(row.as_bytes())?;
        stage.write(b"\n")
    }
    pub fn finish(&mut self, stage: &mut Stage) -> Result<(), Failure> {
        while !self.pending.is_empty() {
            self.emit(stage)?;
        }
        Ok(())
    }
}
