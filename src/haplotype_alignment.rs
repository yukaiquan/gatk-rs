//! Bounded pinned-Java affine alignment and restricted caller CIGAR construction.
//! Fixed NEW_SW_PARAMETERS; not general event extraction or native SIMD parity.
use crate::assembly_paths::AssemblyPaths;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Overhang {
    Softclip,
    Indel,
    LeadingIndel,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    pub offset: usize,
    pub cigar: Vec<(usize, char)>,
}
impl Alignment {
    pub fn cigar_string(&self) -> String {
        self.cigar
            .iter()
            .map(|(n, op)| format!("{n}{op}"))
            .collect()
    }
}
fn push(ops: &mut Vec<(usize, char)>, n: usize, op: char) {
    if n == 0 {
        return;
    }
    if let Some(last) = ops.last_mut()
        && last.1 == op
    {
        last.0 += n;
        return;
    }
    ops.push((n, op));
}
/// Matches SmithWatermanJavaAligner with 200/-150/-260/-11 scores and the
/// selected explicit overhang strategy. N is a literal base, not a wildcard.
pub fn align(
    reference: &[u8],
    alternate: &[u8],
    strategy: Overhang,
) -> Result<Alignment, &'static str> {
    align_scored(reference, alternate, strategy, [200, -150, -260, -11])
}
/// Pinned STANDARD_NGS parameters used only for dangling-end recovery.
pub(crate) fn align_dangling(
    reference: &[u8],
    alternate: &[u8],
) -> Result<Alignment, &'static str> {
    align_scored(
        reference,
        alternate,
        Overhang::LeadingIndel,
        [25, -50, -110, -6],
    )
}
fn align_scored(
    reference: &[u8],
    alternate: &[u8],
    strategy: Overhang,
    params: [i32; 4],
) -> Result<Alignment, &'static str> {
    let [match_score, mismatch, gap_open, gap_extend] = params;
    let n = reference.len();
    let m = alternate.len();
    if n == 0 || m == 0 || n > 1024 || m > 1024 || n * m > 1_000_000 {
        return Err("alignment requires 1..1024 bases and <=1000000 cells");
    }
    if reference
        .iter()
        .chain(alternate)
        .any(|b| !b"ACGTN".contains(b))
    {
        return Err("alignment supports uppercase ACGTN only");
    }
    if strategy == Overhang::Softclip
        && m <= n
        && let Some(offset) = reference.windows(m).rposition(|w| w == alternate)
    {
        return Ok(Alignment {
            offset,
            cigar: vec![(m, 'M')],
        });
    }
    let width = m + 1;
    let mut scores = vec![0i32; (n + 1) * width];
    let mut trace = vec![0i32; scores.len()];
    if strategy != Overhang::Softclip {
        for (j, value) in scores.iter_mut().take(width).enumerate().skip(1) {
            *value = gap_open + (j as i32 - 1) * gap_extend;
        }
        for i in 1..=n {
            scores[i * width] = gap_open + (i as i32 - 1) * gap_extend;
        }
    }
    let mut vertical = vec![i32::MIN / 2; width];
    let mut vlength = vec![0i32; width];
    for i in 1..=n {
        let mut horizontal = i32::MIN / 2;
        let mut hlength = 0i32;
        for j in 1..=m {
            let open = scores[(i - 1) * width + j] + gap_open;
            vertical[j] += gap_extend;
            if open > vertical[j] {
                vertical[j] = open;
                vlength[j] = 1;
            } else {
                vlength[j] += 1;
            }
            let open = scores[i * width + j - 1] + gap_open;
            horizontal += gap_extend;
            if open > horizontal {
                horizontal = open;
                hlength = 1;
            } else {
                hlength += 1;
            }
            let diagonal = scores[(i - 1) * width + j - 1]
                + if reference[i - 1] == alternate[j - 1] {
                    match_score
                } else {
                    mismatch
                };
            let (score, back) = if diagonal >= vertical[j] && diagonal >= horizontal {
                (diagonal, 0)
            } else if horizontal >= vertical[j] {
                (horizontal, -hlength)
            } else {
                (vertical[j], vlength[j])
            };
            scores[i * width + j] = score.max(-100_000_000);
            trace[i * width + j] = back;
        }
    }
    let (mut i, mut j) = (n, m);
    let mut trailing = 0usize;
    if strategy != Overhang::Indel {
        let mut best = i32::MIN;
        for row in 1..=n {
            if scores[row * width + m] >= best {
                best = scores[row * width + m];
                i = row;
            }
        }
        for col in (1..=m).filter(|_| strategy == Overhang::Softclip) {
            let s = scores[n * width + col];
            if s > best || (s == best && n.abs_diff(col) < i.abs_diff(j)) {
                i = n;
                j = col;
                best = s;
                trailing = m - col;
            }
        }
    }
    let mut reverse = vec![];
    push(&mut reverse, trailing, 'S');
    while i > 0 && j > 0 {
        let back = trace[i * width + j];
        if back > 0 {
            let k = back as usize;
            push(&mut reverse, k, 'D');
            i -= k;
        } else if back < 0 {
            let k = (-back) as usize;
            push(&mut reverse, k, 'I');
            j -= k;
        } else {
            push(&mut reverse, 1, 'M');
            i -= 1;
            j -= 1;
        }
    }
    let offset = if strategy == Overhang::Softclip {
        push(&mut reverse, j, 'S');
        i
    } else {
        push(&mut reverse, i, 'D');
        push(&mut reverse, j, 'I');
        0
    };
    reverse.reverse();
    Ok(Alignment {
        offset,
        cigar: reverse,
    })
}
/// Padded SOFTCLIP caller CIGAR, restricted to M-only substitutions or one pure
/// indel <=32 bases. Mixed substitutions+indel and compound gaps fail explicitly.
pub fn align_haplotype(reference: &[u8], candidate: &[u8]) -> Result<Alignment, &'static str> {
    align_haplotype_mode(reference, candidate, false)
}
/// Experimental one-gap normalization. A shift may only cross matching bases,
/// preserving every substitution; compound gaps remain unsupported.
pub fn align_mixed_haplotype(
    reference: &[u8],
    candidate: &[u8],
) -> Result<Alignment, &'static str> {
    align_haplotype_mode(reference, candidate, true)
}
fn align_haplotype_mode(
    reference: &[u8],
    candidate: &[u8],
    mixed: bool,
) -> Result<Alignment, &'static str> {
    if reference.is_empty()
        || candidate.is_empty()
        || reference.len() > 512
        || candidate.len() > 512
        || reference
            .iter()
            .chain(candidate)
            .any(|b| !b"ACGT".contains(b))
    {
        return Err("caller alignment requires 1..512 uppercase ACGT bases");
    }
    if reference == candidate {
        return Ok(Alignment {
            offset: 0,
            cigar: vec![(reference.len(), 'M')],
        });
    }
    let pad = |s: &[u8]| {
        let mut p = vec![b'N'; 10];
        p.extend_from_slice(s);
        p.extend_from_slice(&[b'N'; 10]);
        p
    };
    let raw = align(&pad(reference), &pad(candidate), Overhang::Softclip)?;
    if raw.offset != 0 || raw.cigar.iter().any(|(_, op)| *op == 'S') {
        return Err("padded alignment failed or soft-clipped");
    }
    if raw.cigar.first().is_none_or(|&(n, c)| c != 'M' || n < 10)
        || raw.cigar.last().is_none_or(|&(n, c)| c != 'M' || n < 10)
    {
        return Err("padding anchor alignment unsupported");
    }
    let mut cigar = raw.cigar;
    cigar[0].0 -= 10;
    let last = cigar.len() - 1;
    if cigar[last].0 < 10 {
        return Err("padding span invalid");
    }
    cigar[last].0 -= 10;
    cigar.retain(|(n, _)| *n > 0);
    let mut r = 0usize;
    let mut a = 0usize;
    let mut mismatches = 0;
    let mut gaps = vec![];
    for &(n, op) in &cigar {
        match op {
            'M' => {
                if r + n > reference.len() || a + n > candidate.len() {
                    return Err("alignment span overflow");
                }
                mismatches += reference[r..r + n]
                    .iter()
                    .zip(&candidate[a..a + n])
                    .filter(|(x, y)| x != y)
                    .count();
                r += n;
                a += n;
            }
            'I' => {
                gaps.push((a, n, op));
                a += n;
            }
            'D' => {
                gaps.push((r, n, op));
                r += n;
            }
            _ => return Err("unsupported caller CIGAR operation"),
        }
    }
    if r != reference.len() || a != candidate.len() {
        return Err("partial reference coverage needs unsupported fallback");
    }
    if gaps.len() > 1 || (!mixed && !gaps.is_empty() && mismatches > 0) {
        return Err("compound indels or mixed substitution/indel unsupported");
    }
    if let Some(&(mut pos, length, op)) = gaps.first() {
        if length > 32 {
            return Err("indel length exceeds 32");
        }
        let sequence = if op == 'I' { candidate } else { reference };
        while pos > 0
            && (!mixed || reference[pos - 1] == candidate[pos - 1])
            && sequence[pos - 1] == sequence[pos + length - 1]
        {
            pos -= 1;
        }
        let right = if op == 'I' {
            reference.len() - pos
        } else {
            candidate.len() - pos
        };
        cigar.clear();
        push(&mut cigar, pos, 'M');
        push(&mut cigar, length, op);
        push(&mut cigar, right, 'M');
    }
    Ok(Alignment { offset: 0, cigar })
}
/// All candidates must be supported: no silent skipping or row reordering.
pub fn align_candidates(assembly: &AssemblyPaths) -> Result<Vec<Alignment>, &'static str> {
    if assembly.candidates.is_empty() || assembly.candidates.len() > 256 {
        return Err("invalid candidate count");
    }
    let mut work = 0usize;
    for c in &assembly.candidates {
        if c.bases.len() > 512 || assembly.graph.reference_bases.len() > 512 {
            return Err("candidate/reference length exceeds 512");
        }
        work += (c.bases.len() + 20) * (assembly.graph.reference_bases.len() + 20);
        if work > 5_000_000 {
            return Err("candidate alignment work budget");
        }
    }
    assembly
        .candidates
        .iter()
        .map(|c| align_haplotype(&assembly.graph.reference_bases, &c.bases))
        .collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_substring_and_repeat_indel() {
        assert_eq!(align(b"ACAC", b"AC", Overhang::Softclip).unwrap().offset, 2);
        assert_eq!(
            align_haplotype(b"CAAAAAG", b"CAAAAG")
                .unwrap()
                .cigar_string(),
            "1M1D5M"
        );
        assert_eq!(
            align_haplotype(b"ACGT", b"AGGT").unwrap().cigar_string(),
            "4M"
        );
    }
    #[test]
    fn boundary_rejections() {
        assert!(align_haplotype(b"", b"A").is_err());
        assert!(align_haplotype(b"N", b"A").is_err());
        assert!(align(&vec![b'A'; 1024], &vec![b'A'; 1024], Overhang::Indel).is_err());
    }
    #[test]
    fn candidate_preflight_and_all_or_error() {
        use crate::assembly_paths::{CandidatePath, prune_and_extract};
        let mut assembly = prune_and_extract(2, b"ACGT", &[], 0).unwrap();
        assembly.candidates.push(CandidatePath {
            bases: b"AGTTAC".to_vec(),
            score: -1.0,
        });
        assert_eq!(
            align_candidates(&assembly).unwrap_err(),
            "compound indels or mixed substitution/indel unsupported"
        );
        assembly.graph.reference_bases = vec![b'A'; 500];
        assembly.candidates = (0..20)
            .map(|_| CandidatePath {
                bases: vec![b'A'; 500],
                score: 0.0,
            })
            .collect();
        assert_eq!(
            align_candidates(&assembly).unwrap_err(),
            "candidate alignment work budget"
        );
        assembly.candidates.clear();
        assert_eq!(
            align_candidates(&assembly).unwrap_err(),
            "invalid candidate count"
        );
    }
}
