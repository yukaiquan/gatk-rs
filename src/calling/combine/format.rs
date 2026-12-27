//! The FORMAT columns of the inputs and the merged ones.
use std::collections::BTreeSet;

/// The FORMAT columns seen so far and, for each set of them that met at one
/// position, the merged keys (sorted, without GT).
#[derive(Default)]
pub(super) struct Formats {
    columns: Vec<Vec<u8>>,
    pub sets: Vec<KeySet>,
    /// Members of the set being looked up, as a bit set.
    want: Vec<u64>,
}

pub(super) struct KeySet {
    members: Vec<u64>,
    pub keys: Vec<Vec<u8>>,
    /// The output FORMAT column.
    pub text: Vec<u8>,
    /// For each known FORMAT column, where GT and each key are in it.
    pub index: Vec<Option<KeyIndex>>,
}

#[derive(Clone, Default)]
pub(super) struct KeyIndex {
    pub gt: Option<usize>,
    pub keys: Vec<Option<usize>>,
}

impl Formats {
    pub fn id(&mut self, format: &[u8]) -> usize {
        match self.columns.iter().position(|f| f == format) {
            Some(i) => i,
            None => {
                self.columns.push(format.to_vec());
                self.columns.len() - 1
            }
        }
    }

    /// The key set for the FORMAT columns `ids`.
    pub fn key_set(&mut self, ids: impl Iterator<Item = usize>) -> usize {
        self.want.clear();
        self.want.resize(self.columns.len().div_ceil(64), 0);
        for i in ids {
            self.want[i / 64] |= 1 << (i % 64);
        }
        while self.want.last() == Some(&0) {
            self.want.pop();
        }
        if let Some(i) = self.sets.iter().position(|s| s.members == self.want) {
            return i;
        }
        let split = |f: &Vec<u8>| -> Vec<Vec<u8>> {
            f.split(|&b| b == b':')
                .filter(|_| !f.is_empty())
                .map(<[u8]>::to_vec)
                .collect()
        };
        let mut index = vec![None; self.columns.len()];
        let mut keys: BTreeSet<Vec<u8>> = BTreeSet::new();
        let members: Vec<usize> = (0..self.want.len() * 64)
            .filter(|&i| self.want[i / 64] >> (i % 64) & 1 == 1)
            .collect();
        for &m in &members {
            keys.extend(split(&self.columns[m]).into_iter().filter(|k| k != b"GT"));
        }
        let keys: Vec<Vec<u8>> = keys.into_iter().collect();
        for &m in &members {
            let f = split(&self.columns[m]);
            let find = |k: &[u8]| f.iter().position(|x| x == k);
            index[m] = Some(KeyIndex {
                gt: find(b"GT"),
                keys: keys.iter().map(|k| find(k)).collect(),
            });
        }
        let mut text = b"GT".to_vec();
        for k in &keys {
            text.push(b':');
            text.extend_from_slice(k);
        }
        self.sets.push(KeySet {
            members: self.want.clone(),
            keys,
            text,
            index,
        });
        self.sets.len() - 1
    }
}
