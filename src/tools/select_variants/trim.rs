//! Records whose position moved when unused alleles were trimmed.
//!
//! Trimming moves a record right by at most 20 bases, so it can end up behind the next ones.
//! [`Window`] puts the records of a stream back in order, [`Projection`] those of a text in memory.
use crate::{Failure, vcf::stage::Stage};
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
        // Same conservative frontier as reorder: future projected POS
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

/// The order of the input and whether trimming moved any record.
#[derive(Default)]
pub struct Projection {
    contigs: Vec<String>,
    last: u64,
    disordered: bool,
    shifted: bool,
}
impl Projection {
    /// Note the position of an input record.
    pub fn source(&mut self, cols: &[&str]) -> Result<(), Failure> {
        let pos = position(cols[1], "invalid input POS")?;
        if self.contigs.last().is_some_and(|c| c == cols[0]) {
            self.disordered |= pos < self.last;
        } else {
            self.disordered |= self.contigs.iter().any(|c| c == cols[0]);
            if self.contigs.len() == 10_000 {
                return Err("trim input exceeds 10000 contig blocks".into());
            }
            self.contigs.push(cols[0].to_owned());
        }
        self.last = pos;
        Ok(())
    }
    /// Note the output `row` of the input record just seen.
    pub fn target(&mut self, row: &str) -> Result<(), Failure> {
        let text = row.split('\t').nth(1).ok_or("missing projected POS")?;
        let pos = position(text, "invalid projected POS")?;
        match pos.checked_sub(self.last) {
            Some(shift @ 0..=20) => self.shifted |= shift != 0,
            _ => return Err("trim projection exceeds the verified 0-20 base shift".into()),
        }
        Ok(())
    }
    /// Put the records of a whole VCF back in order.
    pub fn reorder(&self, text: String) -> Result<String, Failure> {
        if !self.shifted {
            return Ok(text);
        }
        reorder(&text, &self.contigs, self.disordered)
    }
}
fn position(text: &str, error: &str) -> Result<u64, Failure> {
    text.parse().map_err(|_| Failure::from(error))
}

/// Existing output is already <=64 MiB. Source starts are sorted and projection
/// moves right by at most 20 bases. An incoming projected start p proves every
/// future output is >= p-20, so pending starts strictly below that may be emitted.
/// The ordinal preserves ties. Bound pending density, not total emitted records.
fn reorder(
    text: &str,
    input_contigs: &[String],
    input_disordered: bool,
) -> Result<String, Failure> {
    if input_disordered {
        return Err(
            "trim reordering requires coordinate-sorted input with contiguous contigs".into(),
        );
    }
    let mut dictionary = HashMap::new();
    let mut header = String::new();
    let mut pending = BinaryHeap::<Reverse<(u64, usize, &str)>>::new();
    let mut current_rank = None;
    let mut ordinal = 0_usize;
    for line in text.lines() {
        if line.starts_with('#') {
            if line.starts_with("##contig=") {
                let mut one = HashMap::new();
                crate::interval::add_contig(line, &mut one)?;
                let (name, length) = one.into_iter().next().ok_or("missing contig")?;
                let rank = dictionary.len();
                if rank == 10_000 {
                    return Err("trim sorting exceeds 10000 dictionary contigs".into());
                }
                if dictionary.insert(name, (rank, length as u64)).is_some() {
                    return Err("duplicate sorting contig".into());
                }
            }
            header.push_str(line);
            header.push('\n');
        } else {
            let mut fields = line.split('\t');
            let chrom = fields.next().ok_or("missing sorting CHROM")?;
            let pos = fields
                .next()
                .ok_or("missing sorting POS")?
                .parse::<u64>()
                .map_err(|_| Failure::from("invalid sorting POS"))?;
            let (rank, length) = dictionary
                .get(chrom)
                .ok_or("sorting requires a complete ordered contig dictionary")?;
            if pos == 0 || pos > *length {
                return Err("sorting position outside contig".into());
            }
            if current_rank.is_some_and(|previous| *rank < previous) {
                return Err("projected contigs are not in dictionary order".into());
            }
            if current_rank != Some(*rank) {
                while let Some(Reverse((_, _, row))) = pending.pop() {
                    header.push_str(row);
                    header.push('\n');
                }
                current_rank = Some(*rank);
            }
            let lower_bound = pos.saturating_sub(20);
            while pending
                .peek()
                .is_some_and(|Reverse((start, _, _))| *start < lower_bound)
            {
                let Reverse((_, _, row)) = pending.pop().expect("peeked row");
                header.push_str(row);
                header.push('\n');
            }
            if pending.len() == 100_000 {
                return Err("trim window exceeds 100000 pending records".into());
            }
            pending.push(Reverse((pos, ordinal, line)));
            ordinal += 1;
        }
    }
    let mut previous = None;
    for chrom in input_contigs {
        let rank = dictionary
            .get(chrom)
            .ok_or("input contig absent from sorting dictionary")?
            .0;
        if previous.is_some_and(|p| rank <= p) {
            return Err("trim reordering requires input in dictionary contig order".into());
        }
        previous = Some(rank);
    }
    while let Some(Reverse((_, _, row))) = pending.pop() {
        header.push_str(row);
        header.push('\n');
    }
    Ok(header)
}
