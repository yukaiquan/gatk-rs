//! A list that holds up to `N` values in place and moves to the heap only when
//! it grows past that. The assembly graph has thousands of vertices with one or
//! two edges and a short k-mer each, where a `Vec` would allocate every time.
use std::ops::Deref;

#[derive(Clone, Debug)]
pub struct Few<T, const N: usize> {
    /// Values in `few`; unused once `more` holds the list.
    len: u32,
    few: [T; N],
    /// All the values once there are more than `N`. Behind a pointer, because
    /// it is rarely there and lists are kept by the thousand.
    #[allow(clippy::box_collection)]
    more: Option<Box<Vec<T>>>,
}

impl<T: Copy + Default, const N: usize> Few<T, N> {
    pub fn new() -> Self {
        Self {
            len: 0,
            few: [T::default(); N],
            more: None,
        }
    }

    pub fn push(&mut self, x: T) {
        if let Some(more) = &mut self.more {
            more.push(x);
        } else if (self.len as usize) < N {
            self.few[self.len as usize] = x;
            self.len += 1;
        } else {
            let mut more = Vec::with_capacity(2 * N + 1);
            more.extend_from_slice(&self.few);
            more.push(x);
            self.more = Some(Box::new(more));
        }
    }

    pub fn retain(&mut self, keep: impl Fn(&T) -> bool) {
        if let Some(more) = &mut self.more {
            more.retain(keep);
            return;
        }
        let mut kept = 0;
        for i in 0..self.len as usize {
            if keep(&self.few[i]) {
                self.few[kept] = self.few[i];
                kept += 1;
            }
        }
        self.len = kept as u32;
    }
}

impl<T, const N: usize> Deref for Few<T, N> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        match &self.more {
            None => &self.few[..self.len as usize],
            Some(more) => more,
        }
    }
}

impl<T: Copy + Default, const N: usize> Default for Few<T, N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Copy + Default, const N: usize> From<Vec<T>> for Few<T, N> {
    fn from(xs: Vec<T>) -> Self {
        if xs.len() <= N {
            return Self::from(&xs[..]);
        }
        Self {
            more: Some(Box::new(xs)),
            ..Self::new()
        }
    }
}

impl<'a, T, const N: usize> IntoIterator for &'a Few<T, N> {
    type Item = &'a T;
    type IntoIter = std::slice::Iter<'a, T>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<T: Copy + Default, const N: usize> From<&[T]> for Few<T, N> {
    fn from(xs: &[T]) -> Self {
        let mut list = Self::new();
        if xs.len() <= N {
            list.few[..xs.len()].copy_from_slice(xs);
            list.len = xs.len() as u32;
        } else {
            list.more = Some(Box::new(xs.to_vec()));
        }
        list
    }
}

#[cfg(test)]
mod tests {
    use super::Few;

    /// Random pushes and removals give what a `Vec` gives, on both sides of
    /// the limit.
    #[test]
    fn same_as_vec() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        for _ in 0..500 {
            let start: Vec<u64> = (0..rnd(8)).collect();
            let mut few: Few<u64, 4> = Few::from(&start[..]);
            let mut vec = start;
            for _ in 0..60 {
                if rnd(3) > 0 {
                    let x = rnd(6);
                    few.push(x);
                    vec.push(x);
                } else {
                    let x = rnd(6);
                    few.retain(|&y| y != x);
                    vec.retain(|&y| y != x);
                }
                assert_eq!(few[..], vec[..]);
                assert_eq!(few.clone()[..], vec[..]);
            }
        }
    }
}
