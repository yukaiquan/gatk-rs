//! Bounded read-oriented GATK 4.7 PCR indel-quality adjustment; no PairHMM changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    None,
    Hostile,
    Aggressive,
    Conservative,
}
impl Model {
    pub fn parse(s: &str) -> Result<Self, &'static str> {
        match s {
            "NONE" => Ok(Self::None),
            "HOSTILE" => Ok(Self::Hostile),
            "AGGRESSIVE" => Ok(Self::Aggressive),
            "CONSERVATIVE" => Ok(Self::Conservative),
            _ => Err("PCR model NONE/HOSTILE/AGGRESSIVE/CONSERVATIVE required"),
        }
    }
    fn factor(self) -> f64 {
        match self {
            Self::None => 0.,
            Self::Hostile => 1.,
            Self::Aggressive => 2.,
            Self::Conservative => 3.,
        }
    }
}
fn repetitions(unit: &[u8], sequence: &[u8], forward: bool) -> usize {
    if forward {
        sequence
            .chunks_exact(unit.len())
            .take_while(|s| *s == unit)
            .count()
    } else {
        sequence
            .rchunks_exact(unit.len())
            .take_while(|s| *s == unit)
            .count()
    }
}
/// Read offset is zero-based, at the boundary immediately before the next base.
/// Preserve original shortest repeated-unit search and forward-unit fallback.
pub fn tandem(read: &[u8], offset: usize) -> Result<(Vec<u8>, usize), &'static str> {
    if read.is_empty()
        || read.len() > 4096
        || offset >= read.len()
        || read.iter().any(|b| !b"ACGTN".contains(b))
    {
        return Err("require 1..4096 ACGTN bases and valid offset");
    }
    let mut bw = 0;
    let mut back = &read[offset..offset + 1];
    for size in 1..=8.min(offset + 1) {
        let unit = &read[offset + 1 - size..offset + 1];
        bw = repetitions(unit, &read[..offset + 1], false);
        if bw > 1 {
            back = unit;
            break;
        }
    }
    let mut best = back;
    let mut count = bw;
    if offset + 1 < read.len() {
        let mut fw = 0;
        let mut front = &read[offset + 1..offset + 2];
        for size in 1..=8.min(read.len() - offset - 1) {
            let unit = &read[offset + 1..offset + 1 + size];
            fw = repetitions(unit, &read[offset + 1..], true);
            if fw > 1 {
                front = unit;
                break;
            }
        }
        best = front;
        count = if front == back {
            bw + fw
        } else {
            fw + repetitions(front, &read[..offset + 1], false)
        };
    }
    Ok((best.to_vec(), count.min(20)))
}
/// Work on a copy; both opening-quality arrays are capped at offsets 0..len-2.
/// The last base, substitution qualities and gap continuation are not modified.
/// Apply after aligned clipping, before general quality capping. No DRAGstr mode.
pub fn adjust(
    read: &[u8],
    ins: &[u8],
    del: &[u8],
    model: Model,
) -> Result<(Vec<u8>, Vec<u8>), &'static str> {
    if read.is_empty()
        || read.len() > 4096
        || ins.len() != read.len()
        || del.len() != read.len()
        || read.iter().any(|b| !b"ACGTN".contains(b))
        || ins.iter().chain(del).any(|q| *q > 127)
    {
        return Err("PCR input requires bounded ACGTN and matching gap qualities 0..127");
    }
    let mut i = ins.to_vec();
    let mut d = del.to_vec();
    if model != Model::None {
        let cache: Vec<u8> = (0..=20)
            .map(|n| {
                (41.0 - (n as f64 / (model.factor() * std::f64::consts::PI)).exp())
                    .round()
                    .max(10.) as u8
            })
            .collect();
        for pos in 0..read.len() - 1 {
            let (_, count) = tandem(read, pos)?;
            i[pos] = i[pos].min(cache[count]);
            d[pos] = d[pos].min(cache[count]);
        }
    }
    Ok((i, d))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn final_base_and_quality_floor_are_separate() {
        let (i, d) = adjust(
            b"AAAA",
            &[45, 1, 45, 45],
            &[5, 45, 45, 45],
            Model::Conservative,
        )
        .unwrap();
        assert_eq!(i, vec![39, 1, 39, 45]);
        assert_eq!(d, vec![5, 39, 39, 45]);
        assert_eq!(
            adjust(b"A", &[45], &[45], Model::Hostile).unwrap(),
            (vec![45], vec![45])
        );
        assert_eq!(tandem(&[b'A'; 40], 20).unwrap().1, 20);
    }
}
