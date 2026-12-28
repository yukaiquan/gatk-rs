//! Read ends and the duplicate sets among them, as `MarkDuplicates.java`
//! finds them.
//!
//! A read end is the unclipped 5' position of a read; a pair has two. Picard
//! sorts all pairs and all single reads, takes each run of equal positions as
//! a duplicate set and keeps the read (or pair) with the highest score, the
//! first one in sorted order on ties. The sets never span two references, so
//! they are found one reference at a time here, which gives the same sets.
use super::optical;
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

pub(super) const F: u8 = 0;
pub(super) const R: u8 = 1;
const FF: u8 = 2;
const FR: u8 = 3;
const RR: u8 = 4;
const RF: u8 = 5;

/// `ReadEnds.getOrientationByte`.
pub(super) fn orientation(first_reverse: bool, second_reverse: bool) -> u8 {
    match (first_reverse, second_reverse) {
        (true, true) => RR,
        (true, false) => RF,
        (false, true) => FR,
        (false, false) => FF,
    }
}

/// `ReadEndsForMarkDuplicates`.
#[derive(Clone, Copy, Debug)]
pub(super) struct End {
    pub library: i16,
    pub orientation: u8,
    pub reference1: i32,
    pub coordinate1: i32,
    pub reference2: i32,
    pub coordinate2: i32,
    pub index1: i64,
    pub index2: i64,
    pub score: i16,
    pub read_group: i16,
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub optical_orientation: i8,
}

impl Default for End {
    fn default() -> Self {
        Self {
            library: 0,
            orientation: F,
            reference1: -1,
            coordinate1: -1,
            reference2: -1,
            coordinate2: -1,
            index1: -1,
            index2: -1,
            score: 0,
            read_group: -1,
            tile: -1,
            x: -1,
            y: -1,
            optical_orientation: -1,
        }
    }
}

impl End {
    pub(super) fn paired(&self) -> bool {
        self.reference2 != -1
    }

    /// `ReadEndsMDComparator` without barcodes.
    fn compare(&self, other: &Self) -> Ordering {
        self.position_key()
            .cmp(&other.position_key())
            .then_with(|| {
                (
                    self.coordinate2,
                    self.tile,
                    self.x,
                    self.y,
                    self.index1,
                    self.index2,
                )
                    .cmp(&(
                        other.coordinate2,
                        other.tile,
                        other.x,
                        other.y,
                        other.index1,
                        other.index2,
                    ))
            })
    }

    /// Library, first end, strands and second reference in one number that
    /// sorts as they do, so most comparisons take one step.
    fn position_key(&self) -> u128 {
        let signed32 = |v: i32| u128::from(v as u32 ^ 0x8000_0000);
        (u128::from(self.library as u16 ^ 0x8000) << 104)
            | (signed32(self.reference1) << 72)
            | (signed32(self.coordinate1) << 40)
            | (u128::from(self.orientation) << 32)
            | signed32(self.reference2)
    }

    fn same_set(&self, other: &Self, pairs: bool) -> bool {
        self.library == other.library
            && self.reference1 == other.reference1
            && self.coordinate1 == other.coordinate1
            && self.orientation == other.orientation
            && (!pairs
                || (self.reference2 == other.reference2 && self.coordinate2 == other.coordinate2))
    }
}

/// Record numbers in a `SortingLongCollection`: sorted, with repeats.
#[derive(Default)]
pub(super) struct IndexSet {
    bits: Vec<u64>,
    repeats: HashMap<u64, u32>,
    pub count: u64,
}

impl IndexSet {
    pub(super) fn add(&mut self, index: i64) {
        let i = index as u64;
        let word = (i / 64) as usize;
        if word >= self.bits.len() {
            self.bits.resize(word + 1, 0);
        }
        let bit = 1u64 << (i % 64);
        if self.bits[word] & bit != 0 {
            *self.repeats.entry(i).or_default() += 1;
        } else {
            self.bits[word] |= bit;
        }
        self.count += 1;
    }

    pub(super) fn stream(&self) -> IndexStream<'_> {
        IndexStream {
            set: self,
            next: 0,
            copies: 0,
            value: 0,
        }
    }
}

/// The indexes of an [`IndexSet`] in order, as Picard pulls them.
pub(super) struct IndexStream<'a> {
    set: &'a IndexSet,
    next: u64,
    copies: u32,
    value: u64,
}

impl IndexStream<'_> {
    pub(super) fn pull(&mut self) -> Option<i64> {
        if self.copies > 0 {
            self.copies -= 1;
            return Some(self.value as i64);
        }
        let bits = &self.set.bits;
        let mut word = (self.next / 64) as usize;
        if word >= bits.len() {
            return None;
        }
        let mut current = bits[word] & (u64::MAX << (self.next % 64));
        while current == 0 {
            word += 1;
            if word >= bits.len() {
                return None;
            }
            current = bits[word];
        }
        let value = word as u64 * 64 + u64::from(current.trailing_zeros());
        self.next = value + 1;
        self.value = value;
        self.copies = self.set.repeats.get(&value).copied().unwrap_or(0);
        Some(value as i64)
    }
}

/// `RepresentativeReadIndexer`.
#[derive(Clone, Copy)]
pub(super) struct Representative {
    pub read: i32,
    pub representative: i32,
    pub size: i32,
}

/// Settings of the duplicate search.
pub(super) struct Settings {
    /// READ_NAME_REGEX is not null.
    pub optical: bool,
    pub distance: i32,
    pub max_optical_set: i64,
    /// The record numbers of optical duplicates are needed for the output.
    pub index_optical: bool,
    pub tag_sets: bool,
}

/// What the search finds: the duplicates and the counts of the metrics file.
#[derive(Default)]
pub(super) struct Marks {
    pub duplicates: IndexSet,
    pub optical: IndexSet,
    pub representatives: Vec<Representative>,
    /// Set sizes counted for `all_sets`, `non_optical_sets`, `optical_sets`.
    pub all_sets: BTreeMap<i64, f64>,
    pub non_optical_sets: BTreeMap<i64, f64>,
    pub optical_sets: BTreeMap<i64, f64>,
    /// Optical duplicates by library id.
    pub optical_by_library: HashMap<i16, f64>,
}

fn bump(histogram: &mut BTreeMap<i64, f64>, key: i64, by: f64) {
    *histogram.entry(key).or_insert(0.0) += by;
}

/// The first end with the highest score, as Picard picks it.
fn best(list: &[End]) -> usize {
    let mut best = 0;
    for (i, end) in list.iter().enumerate().skip(1) {
        if end.score > list[best].score {
            best = i;
        }
    }
    best
}

impl Marks {
    /// The duplicate sets among pairs whose second end lies on one reference.
    pub(super) fn pairs(&mut self, mut pairs: Vec<End>, settings: &Settings) -> Result<(), String> {
        pairs.sort_unstable_by(End::compare);
        let mut start = 0;
        while start < pairs.len() {
            let mut stop = start + 1;
            while stop < pairs.len() && pairs[start].same_set(&pairs[stop], true) {
                stop += 1;
            }
            let set = &mut pairs[start..stop];
            if set.len() == 1 {
                bump(&mut self.all_sets, 1, 1.0);
                bump(&mut self.non_optical_sets, 1, 1.0);
            } else {
                self.duplicate_pairs(set, settings)?;
            }
            start = stop;
        }
        Ok(())
    }

    fn duplicate_pairs(&mut self, set: &mut [End], settings: &Settings) -> Result<(), String> {
        let keep = best(set);
        let mut optical = vec![false; set.len()];
        if settings.optical {
            optical = self.track_optical(set, keep, settings)?;
        }
        for (i, end) in set.iter().enumerate() {
            if i == keep {
                continue;
            }
            self.duplicates.add(end.index1);
            if end.index2 != end.index1 {
                self.duplicates.add(end.index2);
            }
            if optical[i] && settings.index_optical {
                self.optical.add(end.index1);
                if end.index2 != end.index1 {
                    self.optical.add(end.index2);
                }
            }
        }
        if settings.tag_sets {
            let best = &set[keep];
            for end in set.iter() {
                let mut add = |read: i64| {
                    self.representatives.push(Representative {
                        read: read as i32,
                        representative: best.index1 as i32,
                        size: set.len() as i32,
                    })
                };
                add(end.index1);
                if end.index1 != end.index2 {
                    add(end.index2);
                }
            }
        }
        Ok(())
    }

    /// `trackOpticalDuplicates`, with the counts of the set sizes.
    fn track_optical(
        &mut self,
        set: &[End],
        keep: usize,
        settings: &Settings,
    ) -> Result<Vec<bool>, String> {
        let has_fr = set.iter().any(|e| e.optical_orientation == FR as i8);
        let has_rf = set.iter().any(|e| e.optical_orientation == RF as i8);
        let mut flags = vec![false; set.len()];
        let mut groups: Vec<Vec<usize>> = Vec::new();
        if has_fr && has_rf {
            let mut forward = Vec::new();
            let mut reverse = Vec::new();
            for (i, e) in set.iter().enumerate() {
                if e.optical_orientation == FR as i8 {
                    forward.push(i);
                } else if e.optical_orientation == RF as i8 {
                    reverse.push(i);
                } else {
                    return Err(format!(
                        "found an unexpected orientation: {}",
                        e.orientation
                    ));
                }
            }
            groups.push(forward);
            groups.push(reverse);
        } else {
            groups.push((0..set.len()).collect());
        }
        let mut count = 0;
        for group in groups {
            let list: Vec<&End> = group.iter().map(|&i| &set[i]).collect();
            let keeper = group.iter().position(|&i| i == keep);
            let found = optical::find(&list, keeper, settings.distance, settings.max_optical_set);
            let n = found.iter().filter(|&&f| f).count();
            for (k, &f) in found.iter().enumerate() {
                if f {
                    flags[group[k]] = true;
                }
            }
            if n > 0 {
                *self
                    .optical_by_library
                    .entry(list[0].library)
                    .or_insert(0.0) += n as f64;
            }
            count += n;
        }
        let size = set.len() as i64;
        bump(&mut self.all_sets, size, 1.0);
        if size - count as i64 > 0 {
            bump(&mut self.non_optical_sets, size - count as i64, 1.0);
        }
        if count > 0 {
            bump(&mut self.optical_sets, count as i64 + 1, 1.0);
        }
        Ok(flags)
    }

    /// The duplicate sets among single reads of one reference: `unpaired`
    /// holds the reads without a mapped mate; `has_pair` says whether a read
    /// with one starts at the same end (library, position, strand).
    pub(super) fn fragments(&mut self, mut unpaired: Vec<End>, has_pair: impl Fn(&End) -> bool) {
        unpaired.sort_unstable_by(End::compare);
        let mut start = 0;
        while start < unpaired.len() {
            let mut stop = start + 1;
            while stop < unpaired.len() && unpaired[start].same_set(&unpaired[stop], false) {
                stop += 1;
            }
            let set = &unpaired[start..stop];
            if has_pair(&set[0]) {
                for end in set {
                    self.duplicates.add(end.index1);
                }
            } else if set.len() > 1 {
                let keep = best(set);
                for (i, end) in set.iter().enumerate() {
                    if i != keep {
                        self.duplicates.add(end.index1);
                    }
                }
            }
            start = stop;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings() -> Settings {
        Settings {
            optical: true,
            distance: 100,
            max_optical_set: 300000,
            index_optical: true,
            tag_sets: true,
        }
    }

    fn pair(index: i64, score: i16, x: i32) -> End {
        End {
            library: 1,
            orientation: FR,
            reference1: 0,
            coordinate1: 100,
            reference2: 0,
            coordinate2: 300,
            index1: index,
            index2: index + 1000,
            score,
            read_group: 0,
            tile: 1101,
            x,
            y: 10,
            optical_orientation: FR as i8,
        }
    }

    #[test]
    fn keeps_first_best_and_counts_optical() {
        let mut marks = Marks::default();
        let mut lone = pair(9, 5, 1);
        lone.coordinate2 = 301;
        let set = vec![pair(3, 50, 5000), pair(1, 60, 20), pair(2, 60, 10), lone];
        marks.pairs(set, &settings()).unwrap();
        let mut stream = marks.duplicates.stream();
        let found: Vec<i64> = std::iter::from_fn(|| stream.pull()).collect();
        // Sorted by x: index 2 (x 10, kept), 1 (x 20), 3 (x 5000).
        assert_eq!(found, vec![1, 3, 1001, 1003]);
        let mut stream = marks.optical.stream();
        assert_eq!(stream.pull(), Some(1));
        assert_eq!(marks.all_sets.get(&3), Some(&1.0));
        assert_eq!(marks.all_sets.get(&1), Some(&1.0));
        assert_eq!(marks.optical_sets.get(&2), Some(&1.0));
        assert_eq!(marks.non_optical_sets.get(&2), Some(&1.0));
        assert_eq!(marks.representatives.len(), 6);
    }

    #[test]
    fn single_reads_beside_a_pair_are_all_duplicates() {
        let mut marks = Marks::default();
        let mut a = pair(5, 10, 1);
        a.orientation = F;
        a.reference2 = -1;
        a.coordinate2 = -1;
        let mut b = a;
        b.index1 = 6;
        b.score = 20;
        marks.fragments(vec![a, b], |_| false);
        assert_eq!(marks.duplicates.stream().pull(), Some(5));
        let mut marks = Marks::default();
        marks.fragments(vec![a, b], |_| true);
        assert_eq!(marks.duplicates.count, 2);
        let mut set = IndexSet::default();
        set.add(4);
        set.add(4);
        set.add(70);
        let mut s = set.stream();
        assert_eq!(
            (s.pull(), s.pull(), s.pull(), s.pull()),
            (Some(4), Some(4), Some(70), None)
        );
    }
}
