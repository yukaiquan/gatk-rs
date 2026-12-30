//! One sample's column of a merged record.
use super::format::KeyIndex;
use super::record::Record;
use crate::calling::genotype::{PlPlans, genotype_count};
use crate::calling::gvcf::{MAX_GQ, gt_ploidy, parse_gq, parse_int, push_int};

/// A comma-separated list of integers, kept as text. Entries that are not
/// integers are left out.
#[derive(Default)]
pub(super) struct IntList {
    text: Vec<u8>,
    ends: Vec<u32>,
}

impl IntList {
    fn set(&mut self, v: &[u8]) {
        self.text.clear();
        self.ends.clear();
        for x in v.split(|&b| b == b',') {
            let plain = !x.is_empty()
                && x.len() <= 18
                && x.iter().all(u8::is_ascii_digit)
                && (x[0] != b'0' || x.len() == 1);
            if plain {
                self.text.extend_from_slice(x);
            } else if let Some(n) = parse_int(x) {
                push_int(&mut self.text, n);
            } else {
                continue;
            }
            self.ends.push(self.text.len() as u32);
        }
    }
    fn len(&self) -> usize {
        self.ends.len()
    }
    pub fn get(&self, i: usize) -> Option<&[u8]> {
        let end = *self.ends.get(i)? as usize;
        let start = if i == 0 { 0 } else { self.ends[i - 1] as usize };
        Some(&self.text[start..end])
    }
}

/// Buffers reused from sample to sample.
#[derive(Default)]
pub(super) struct Scratch {
    pl: IntList,
    map: Vec<usize>,
}

/// The keys, by their place in the output, that have a value: one bit each.
/// Keys from the 64th on are not kept track of.
#[derive(Clone, Copy, Default)]
pub(super) struct Given(u64);

impl Given {
    /// The first `keys` keys.
    fn first(keys: usize) -> Self {
        Self(if keys < 64 { (1 << keys) - 1 } else { !0 })
    }
    fn add(&mut self, key: usize) {
        if key < 64 {
            self.0 |= 1 << key;
        }
    }
    /// Whether each of the first `keys` keys surely has a value.
    pub fn all(self, keys: usize) -> bool {
        keys < 64 && self.0 == (1 << keys) - 1
    }
}

impl std::ops::BitOrAssign for Given {
    fn bitor_assign(&mut self, other: Self) {
        self.0 |= other.0;
    }
}

/// One sample's column, with the places of the output's FORMAT keys in it.
pub(super) struct SampleText<'a> {
    text: &'a [u8],
    index: &'a KeyIndex,
}

impl<'a> SampleText<'a> {
    pub fn new(rec: &'a Record, col: usize, index: &'a KeyIndex) -> Self {
        Self {
            text: rec.sample(col).unwrap_or(b""),
            index,
        }
    }

    /// The value at place `i`, unless missing.
    fn value(&self, i: Option<usize>) -> Option<&'a [u8]> {
        self.text
            .split(|&b| b == b':')
            .nth(i?)
            .filter(|v| *v != b".")
    }

    /// The ploidy of the GT; `.` is a haploid sample's.
    pub fn gt_ploidy(&self) -> Option<usize> {
        let gt = self.text.split(|&b| b == b':').nth(self.index.gt?);
        gt.map(gt_ploidy)
    }

    /// Tab and no-call genotype; phased (`.|.`) when the input genotype was phased.
    pub fn push_gt(&self, out: &mut Vec<u8>, ploidy: usize) {
        let phased = self.value(self.index.gt).is_some_and(|g| g.contains(&b'|'));
        out.push(b'\t');
        push_no_call(out, ploidy, phased);
    }

    /// The other values, leaving out trailing missing ones. `write` appends
    /// the value of key `k`, or returns false (appending nothing) if there is none.
    /// Returns the keys that have a value.
    pub fn push_values(
        &self,
        out: &mut Vec<u8>,
        keys: usize,
        mut write: impl FnMut(&mut Vec<u8>, usize, &[u8]) -> bool,
    ) -> Given {
        let mut given = Given::default();
        let mut keep = out.len();
        for k in 0..keys {
            out.push(b':');
            match self.value(self.index.keys[k]) {
                Some(v) if write(out, k, v) => {
                    keep = out.len();
                    given.add(k);
                }
                _ => out.push(b'.'),
            }
        }
        out.truncate(keep);
        given
    }

    /// The sample over the merged alleles. `n_alleles` is how many the record
    /// has; `map_alleles` appends the record's allele for each merged one,
    /// given the sample's PLs and ploidy. Returns the keys that have a value.
    pub fn push_remapped(
        &self,
        out: &mut Vec<u8>,
        keys: &[Vec<u8>],
        plans: &mut PlPlans,
        scratch: &mut Scratch,
        n_alleles: usize,
        map_alleles: impl FnOnce(Option<&IntList>, usize, &mut Vec<usize>),
    ) -> Given {
        let Scratch { pl, map } = scratch;
        let has_pl = keys
            .iter()
            .position(|k| k == b"PL")
            .and_then(|k| self.value(self.index.keys[k]))
            .map(|v| pl.set(v))
            .is_some();
        let ploidy = self
            .gt_ploidy()
            .or_else(|| has_pl.then(|| ploidy_from_pl(pl.len(), n_alleles))?)
            .unwrap_or(2);
        map.clear();
        map_alleles(has_pl.then_some(&*pl), ploidy, map);
        self.push_gt(out, ploidy);
        self.push_values(out, keys.len(), |out, k, v| {
            let start = out.len();
            let ok = match keys[k].as_slice() {
                b"PL" => push_remapped_pl(out, pl, plans.get(map, ploidy)),
                b"AD" => {
                    let plain = is_int_list(v);
                    for (i, &j) in map.iter().enumerate().filter(|_| plain) {
                        if i > 0 {
                            out.push(b',');
                        }
                        // GATK fills up a list that is too short.
                        let x = v.split(|&b| b == b',').nth(j);
                        out.extend_from_slice(x.unwrap_or(b"0"));
                    }
                    plain
                }
                key => push_as_is(out, key, v),
            };
            // A computed value can come out missing.
            let ok = ok && &out[start..] != b".";
            if !ok {
                out.truncate(start);
            }
            ok
        })
    }
}

/// Append a sample's column of a merged reference block, which keeps the values
/// of the record. Returns the keys that have a value.
pub(super) fn push_block(
    out: &mut Vec<u8>,
    text: &[u8],
    index: &KeyIndex,
    keys: &[Vec<u8>],
) -> Given {
    if index.same && is_plain(text, keys) {
        out.extend_from_slice(b"\t./.");
        out.extend_from_slice(&text[3..]);
        return Given::first(keys.len());
    }
    let s = SampleText { text, index };
    s.push_gt(out, s.gt_ploidy().unwrap_or(2));
    s.push_values(out, keys.len(), |out, k, v| push_as_is(out, &keys[k], v))
}

/// Whether a column with a GT and a value for each of `keys` is a diploid
/// one without phase whose values are written just as they are.
fn is_plain(text: &[u8], keys: &[Vec<u8>]) -> bool {
    let [_, b'/', _, rest @ ..] = text else {
        return false;
    };
    let mut rest = rest;
    for key in keys {
        let [b':', value @ ..] = rest else {
            return false;
        };
        let digits = matches!(key.as_slice(), b"GQ" | b"PL" | b"AD");
        let list = digits && key != b"GQ";
        // Digits since the last comma.
        let (mut n, mut len) = (0, 0);
        for &b in value.iter().take_while(|b| **b != b':') {
            len += 1;
            if b.is_ascii_digit() {
                n += 1;
            } else if digits {
                if !(list && b == b',' && (1..=18).contains(&n)) {
                    return false;
                }
                n = 0;
            }
        }
        let good = match (digits, list) {
            (true, true) => (1..=18).contains(&n),
            (true, false) => (1..=2).contains(&n),
            _ => len > 0 && value[0] != b'.',
        };
        if !good {
            return false;
        }
        rest = &value[len..];
    }
    rest.is_empty()
}

/// Whether htsjdk reads `v` as a list of integers. If not, the value of an AD
/// or PL counts as missing.
fn is_int_list(v: &[u8]) -> bool {
    v.split(|&b| b == b',').all(|x| parse_int(x).is_some())
}

/// A value that the merge does not change, but for a GQ that htsjdk would
/// write in another way. False if it counts as missing.
fn push_as_is(out: &mut Vec<u8>, key: &[u8], v: &[u8]) -> bool {
    if matches!(key, b"AD" | b"PL") && !is_int_list(v) {
        return false;
    }
    let plain = v.len() <= 2 && v.iter().all(u8::is_ascii_digit);
    if key != b"GQ" || plain {
        out.extend_from_slice(v);
        return true;
    }
    let gq = parse_gq(v);
    if let Some(gq) = gq {
        push_int(out, gq.min(MAX_GQ));
    }
    gq.is_some()
}

/// PL over the merged alleles: each merged genotype takes the PL of the
/// sample genotype its alleles map to. False if the sample has too few PLs.
fn push_remapped_pl(out: &mut Vec<u8>, pl: &IntList, plan: &[u32]) -> bool {
    for (i, &j) in plan.iter().enumerate() {
        let Some(v) = pl.get(j as usize) else {
            return false;
        };
        if i > 0 {
            out.push(b',');
        }
        out.extend_from_slice(v);
    }
    true
}

pub(super) fn push_no_call(out: &mut Vec<u8>, ploidy: usize, phased: bool) {
    out.push(b'.');
    for _ in 1..ploidy {
        out.extend_from_slice(if phased { b"|." } else { b"/." });
    }
}

fn ploidy_from_pl(len: usize, alleles: usize) -> Option<usize> {
    (1..=20).find(|&p| genotype_count(p, alleles) == len)
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    pub fn int_list(v: &str) -> IntList {
        let mut l = IntList::default();
        l.set(v.as_bytes());
        l
    }

    #[test]
    fn remapped_pl_moves_missing_alleles_to_non_ref() {
        // Input alleles A,T,<NON_REF>; merged alleles A,G,T,<NON_REF>.
        let mut plans = PlPlans::default();
        let plan = plans.get(&[0, 2, 1, 2], 2).to_vec();
        let mut out = Vec::new();
        assert!(push_remapped_pl(&mut out, &int_list("0,1,2,3,4,5"), &plan));
        assert_eq!(out, b"0,3,5,1,4,2,3,5,4,5");
        // Too short a PL for the ploidy gives no value instead of a panic.
        assert!(!push_remapped_pl(&mut out, &int_list("0,1,2"), &plan));
    }

    #[test]
    fn int_lists_keep_only_integers() {
        let l = int_list("7,x,007,,-3,0");
        let v: Vec<&[u8]> = (0..l.len()).map(|i| l.get(i).unwrap()).collect();
        assert_eq!(v, [&b"7"[..], b"7", b"-3", b"0"]);
        assert_eq!(l.get(4), None);
    }

    #[test]
    fn no_calls_keep_ploidy_and_phasing() {
        let text = |ploidy, phased| {
            let mut v = Vec::new();
            push_no_call(&mut v, ploidy, phased);
            String::from_utf8(v).unwrap()
        };
        assert_eq!(text(2, false), "./.");
        assert_eq!(text(2, true), ".|.");
        assert_eq!(text(6, false), "./././././.");
    }
}
