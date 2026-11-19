//! Explicit known-pair overlap quality adjustment for single-M alignments only.
//! Does not discover mates or enable paired evidence in the caller.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Qualities {
    pub bases: Vec<u8>,
    pub insertions: Vec<u8>,
    pub deletions: Vec<u8>,
}
pub struct AlignedMate<'a> {
    pub name: &'a str,
    pub contig: &'a str,
    pub start: u32,
    pub cigar: &'a str,
    pub bases: &'a [u8],
    pub qualities: &'a Qualities,
}
fn validate(r: &AlignedMate<'_>) -> Result<u32, &'static str> {
    let n = r.bases.len();
    if n == 0 || n > 4096 || r.name.is_empty() || r.contig.is_empty() {
        return Err("require named mapped read of length 1..4096");
    }
    if r.cigar != format!("{n}M") {
        return Err("overlap adjustment requires single-M CIGAR");
    }
    if r.bases.iter().any(|b| !b"ACGTN".contains(b)) {
        return Err("require alignment-oriented ACGTN bases");
    }
    for q in [
        &r.qualities.bases,
        &r.qualities.insertions,
        &r.qualities.deletions,
    ] {
        if q.len() != n || q.iter().any(|&x| x > 93) {
            return Err("require complete explicit quality arrays in 0..93");
        }
    }
    r.start
        .checked_add(n as u32 - 1)
        .filter(|&end| r.start > 0 && end <= i32::MAX as u32)
        .ok_or("invalid alignment coordinates")
}
/// Returns adjusted qualities in argument order without mutating inputs.
/// Equal overlap bases are capped (default Q20); conflicts optionally become Q0.
/// Explicit indel cap applies to all overlapping bases, including conflicts.
pub fn adjust_overlap(
    a: AlignedMate<'_>,
    b: AlignedMate<'_>,
    zero_conflicts: bool,
    snv_cap: Option<u8>,
    indel_cap: Option<u8>,
) -> Result<(Qualities, Qualities), &'static str> {
    let ae = validate(&a)?;
    let be = validate(&b)?;
    if a.name != b.name {
        return Err("pair names must match");
    }
    if snv_cap.is_some_and(|q| q > 93) || indel_cap.is_some_and(|q| q > 93) {
        return Err("caps must be in 0..93");
    }
    let (mut aq, mut bq) = (a.qualities.clone(), b.qualities.clone());
    if a.contig != b.contig {
        return Ok((aq, bq));
    }
    let start = a.start.max(b.start);
    let end = ae.min(be);
    if start > end {
        return Ok((aq, bq));
    }
    for pos in start..=end {
        let i = (pos - a.start) as usize;
        let j = (pos - b.start) as usize;
        if a.bases[i] == b.bases[j] {
            aq.bases[i] = aq.bases[i].min(snv_cap.unwrap_or(20));
            bq.bases[j] = bq.bases[j].min(snv_cap.unwrap_or(20));
        } else if zero_conflicts {
            aq.bases[i] = 0;
            bq.bases[j] = 0;
        }
        if let Some(cap) = indel_cap {
            aq.insertions[i] = aq.insertions[i].min(cap);
            aq.deletions[i] = aq.deletions[i].min(cap);
            bq.insertions[j] = bq.insertions[j].min(cap);
            bq.deletions[j] = bq.deletions[j].min(cap);
        }
    }
    Ok((aq, bq))
}
