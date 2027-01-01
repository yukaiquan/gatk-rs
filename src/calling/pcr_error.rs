//! GATK's PCR error model: lower indel qualities in short tandem repeats.
use super::jmath;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    None,
    Hostile,
    Aggressive,
    Conservative,
}
impl Model {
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
    let (best, count) = tandem_unchecked(read, offset);
    Ok((best.to_vec(), count))
}

/// `tandem` on a read that is already checked: the repeat unit as a slice
/// of `read`, and its count capped at 20.
fn tandem_unchecked(read: &[u8], offset: usize) -> (&[u8], usize) {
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
    (best, count.min(20))
}
/// The longest repeat unit looked for.
const UNIT: usize = 8;

/// Call `done` with the count of `tandem_unchecked` at each offset but the last.
///
/// A unit of `s` bases is repeated as long as each base is the one `s` places
/// before it. The lengths of these runs, for all `s` side by side, answer every
/// question that comparing units would.
fn repeat_counts(read: &[u8], mut done: impl FnMut(usize, usize)) {
    type Runs = [u32; UNIT];
    type Kept = (Vec<Runs>, Vec<u8>);
    thread_local! {
        static KEPT: std::cell::RefCell<Kept> = const { std::cell::RefCell::new((Vec::new(), Vec::new())) };
    }
    let n = read.len();
    if n < 2 {
        return;
    }
    KEPT.with(|kept| {
        // runs[i][s - 1]: how many bases up to i are the one s places before.
        let (runs, counts) = &mut *kept.borrow_mut();
        runs.clear();
        let mut run: Runs = [0; UNIT];
        for i in 0..n {
            let mut earlier = [0; UNIT];
            if i >= UNIT {
                earlier.copy_from_slice(&read[i - UNIT..i]);
                earlier.reverse();
            } else {
                for s in 1..=i {
                    earlier[s - 1] = read[i - s];
                }
            }
            for (length, before) in run.iter_mut().zip(earlier) {
                *length = if before == read[i] { *length + 1 } else { 0 };
            }
            runs.push(run);
        }
        // The shortest unit that is there more than once, and how often.
        let shortest = |run: &Runs| {
            let mut found = 0u32;
            for (k, &length) in run.iter().enumerate() {
                found |= u32::from(length as usize > k) << k;
            }
            (found != 0).then(|| {
                let s = found.trailing_zeros() as usize + 1;
                (s, 1 + run[s - 1] as usize / s)
            })
        };
        // How many of the bases from i on are the one s places after, for i = n - 1.
        let mut ahead: Runs = [0; UNIT];
        counts.clear();
        counts.resize(n, 0);
        for i in (1..n).rev() {
            let mut later = [0; UNIT];
            if i + UNIT < n {
                later.copy_from_slice(&read[i + 1..=i + UNIT]);
            } else {
                later[..n - 1 - i].copy_from_slice(&read[i + 1..]);
            }
            for (length, after) in ahead.iter_mut().zip(later) {
                *length = if after == read[i] { *length + 1 } else { 0 };
            }
            // The boundary before base i.
            let offset = i - 1;
            let (back, backward) = shortest(&runs[offset]).unwrap_or((1, 1));
            let (front, forward) = shortest(&ahead).unwrap_or((1, 1));
            let same = front == back && read[i..i + front] == read[i - back..i];
            let count = if same {
                backward + forward
            } else {
                // Copies of the unit ahead that end at the boundary.
                forward + runs[offset + front][front - 1] as usize / front
            };
            counts[offset] = count.min(20) as u8;
        }
        for (offset, &count) in counts[..n - 1].iter().enumerate() {
            done(offset, usize::from(count));
        }
    });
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
    let (mut i, mut d) = (ins.to_vec(), del.to_vec());
    adjust_in_place(read, &mut i, &mut d, model)?;
    Ok((i, d))
}

/// `adjust` on the qualities themselves, which an error leaves as they are.
pub fn adjust_in_place(
    read: &[u8],
    ins: &mut [u8],
    del: &mut [u8],
    model: Model,
) -> Result<(), &'static str> {
    if read.is_empty()
        || ins.len() != read.len()
        || del.len() != read.len()
        || read.iter().any(|b| !b"ACGTN".contains(b))
        || ins.iter().chain(&*del).any(|q| *q > 127)
    {
        return Err("PCR input requires bounded ACGTN and matching gap qualities 0..127");
    }
    if model != Model::None {
        // The capped quality for each repeat count, computed once per model.
        static CACHES: [std::sync::OnceLock<[u8; 21]>; 3] =
            [const { std::sync::OnceLock::new() }; 3];
        let slot = match model {
            Model::Hostile => 0,
            Model::Aggressive => 1,
            _ => 2,
        };
        let cache = CACHES[slot].get_or_init(|| {
            let mut c = [0u8; 21];
            for (n, v) in c.iter_mut().enumerate() {
                *v = (41.0 - jmath::exp(n as f64 / (model.factor() * std::f64::consts::PI)))
                    .round()
                    .max(10.) as u8;
            }
            c
        });
        repeat_counts(read, |pos, count| {
            ins[pos] = ins[pos].min(cache[count]);
            del[pos] = del[pos].min(cache[count]);
        });
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;

    /// Reads with many repeats, and none.
    #[test]
    fn run_lengths_count_the_same_repeats() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        for round in 0..3000 {
            let alphabet: &[u8] = [&b"ACGTN"[..], b"AC", b"AAAAAAC"][round % 3];
            let mut read = Vec::new();
            for _ in 0..1 + rnd(5) {
                let unit: Vec<u8> = (0..1 + rnd(10))
                    .map(|_| alphabet[rnd(alphabet.len())])
                    .collect();
                for _ in 0..1 + rnd(30) {
                    read.extend_from_slice(&unit);
                }
                read.truncate(4096);
            }
            let mut counts = Vec::new();
            repeat_counts(&read, |offset, count| counts.push((offset, count)));
            let wanted = (0..read.len() - 1).map(|i| (i, tandem_unchecked(&read, i).1));
            assert_eq!(counts, wanted.collect::<Vec<_>>());
        }
    }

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
