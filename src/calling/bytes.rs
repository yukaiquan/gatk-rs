//! Bytes that are shared between copies: a read is copied for each region and
//! each step that clips it, and its bases stay the same.
use std::ops::Deref;
use std::sync::Arc;

/// A part of a shared buffer.
#[derive(Clone, Default)]
pub struct Bytes {
    /// `None` when empty.
    all: Option<Arc<[u8]>>,
    start: u32,
    end: u32,
}

impl Bytes {
    /// Cut `parts`, in order, out of one buffer that holds them all.
    pub fn split<const N: usize>(all: &[u8], parts: [usize; N]) -> [Self; N] {
        let all: Arc<[u8]> = all.into();
        let mut start = 0;
        parts.map(|n| {
            let end = start + n;
            assert!(end <= all.len());
            let part = Self {
                all: (n > 0).then(|| Arc::clone(&all)),
                start: start as u32,
                end: end as u32,
            };
            start = end;
            part
        })
    }

    /// Keep the first `n`.
    pub fn truncate(&mut self, n: usize) {
        self.end = self.end.min(self.start + n as u32);
    }

    /// Drop the first `n`.
    pub fn skip(&mut self, n: usize) {
        self.start = self.end.min(self.start + n as u32);
    }

    pub fn clear(&mut self) {
        *self = Self::default();
    }

    /// The bytes to change, in a buffer of their own.
    pub fn to_mut(&mut self) -> &mut [u8] {
        let alone = (self.all.as_mut()).is_some_and(|all| Arc::get_mut(all).is_some());
        if !alone {
            *self = Self::from(&self[..]);
        }
        match self.all.as_mut().and_then(Arc::get_mut) {
            Some(all) => &mut all[self.start as usize..self.end as usize],
            None => &mut [],
        }
    }
}

impl Deref for Bytes {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match &self.all {
            Some(all) => &all[self.start as usize..self.end as usize],
            None => &[],
        }
    }
}

/// Compared and hashed as the bytes, so that a map can be asked for a slice.
impl PartialEq for Bytes {
    fn eq(&self, other: &Self) -> bool {
        self[..] == other[..]
    }
}
impl Eq for Bytes {}
impl std::hash::Hash for Bytes {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self[..].hash(state);
    }
}
impl std::borrow::Borrow<[u8]> for Bytes {
    fn borrow(&self) -> &[u8] {
        self
    }
}

impl From<&[u8]> for Bytes {
    fn from(x: &[u8]) -> Self {
        let [all] = Self::split(x, [x.len()]);
        all
    }
}

impl From<Vec<u8>> for Bytes {
    fn from(x: Vec<u8>) -> Self {
        Self::from(&x[..])
    }
}

impl std::fmt::Debug for Bytes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", String::from_utf8_lossy(self))
    }
}

#[cfg(test)]
mod tests {
    use super::Bytes;

    #[test]
    fn parts_are_cut_and_changed_apart() {
        let [name, mut seq, mut qual] = Bytes::split(b"r1ACGTACGTIIIIIIII", [2, 8, 8]);
        let whole = seq.clone();
        seq.skip(2);
        seq.truncate(5);
        assert_eq!((&name[..], &seq[..]), (&b"r1"[..], &b"GTACG"[..]));
        let before = qual.clone();
        qual.to_mut()[3] = b'!';
        qual.to_mut()[0] = b'#';
        assert_eq!(&qual[..], b"#II!IIII");
        assert_eq!(
            (&before[..], &whole[..]),
            (&b"IIIIIIII"[..], &b"ACGTACGT"[..])
        );
        seq.truncate(9);
        seq.skip(9);
        assert!(seq.is_empty() && seq.to_mut().is_empty());
        assert!(Bytes::from(Vec::new()).is_empty());
    }
}
