//! The few pieces of Java whose behavior shows in MarkDuplicates' output: the
//! iteration order of a `HashSet<String>`, `Double.toString` and the number
//! format of Picard's metrics files.

/// `String.hashCode` of text whose characters are all below 256.
fn string_hash(text: &str) -> i32 {
    text.chars()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(c as i32))
}

/// `HashMap.hash`: the high half of the hash code folded into the low half.
fn spread(hash: i32) -> u32 {
    let h = hash as u32;
    h ^ (h >> 16)
}

/// A `java.util.HashSet<String>` that may hold `null`, kept only for the order
/// in which Java iterates it.
pub(super) struct JavaHashSet {
    buckets: Vec<Vec<Option<String>>>,
    size: usize,
}

impl Default for JavaHashSet {
    fn default() -> Self {
        Self {
            buckets: vec![Vec::new(); 16],
            size: 0,
        }
    }
}

impl JavaHashSet {
    fn bucket(key: &Option<String>, capacity: usize) -> usize {
        let hash = key.as_deref().map_or(0, |k| spread(string_hash(k)));
        hash as usize & (capacity - 1)
    }

    pub(super) fn contains(&self, key: &Option<String>) -> bool {
        self.buckets[Self::bucket(key, self.buckets.len())].contains(key)
    }

    /// `contains` for a value given as Latin-1 bytes, without making a string.
    pub(super) fn contains_bytes(&self, key: Option<&[u8]>) -> bool {
        let hash = key.map_or(0, |k| {
            spread(
                k.iter()
                    .fold(0i32, |h, &c| h.wrapping_mul(31).wrapping_add(i32::from(c))),
            )
        });
        let latin1_eq = |s: &str, k: &[u8]| {
            s.chars()
                .map(|c| c as u32)
                .eq(k.iter().map(|&c| u32::from(c)))
        };
        self.buckets[hash as usize & (self.buckets.len() - 1)]
            .iter()
            .any(|stored| match (stored, key) {
                (None, None) => true,
                (Some(s), Some(k)) => latin1_eq(s, k),
                _ => false,
            })
    }

    pub(super) fn insert(&mut self, key: Option<String>) {
        if self.contains(&key) {
            return;
        }
        let at = Self::bucket(&key, self.buckets.len());
        self.buckets[at].push(key);
        self.size += 1;
        if self.size > self.buckets.len() / 4 * 3 {
            // Java splits each bucket into two and keeps the order within each.
            let capacity = self.buckets.len() * 2;
            let mut grown = vec![Vec::new(); capacity];
            for bucket in std::mem::take(&mut self.buckets) {
                for key in bucket {
                    grown[Self::bucket(&key, capacity)].push(key);
                }
            }
            self.buckets = grown;
        }
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &Option<String>> {
        self.buckets.iter().flatten()
    }
}

/// The order in which a `HashMap<Integer, _>` holding the keys `0..n` hands
/// them out: by `HashMap.hash` of the key, since every key has a bucket of its
/// own in a table of at least `n` buckets.
pub(super) fn integer_key_order(n: usize) -> Vec<usize> {
    let mut keys: Vec<usize> = (0..n).collect();
    if n > 1 << 16 {
        keys.sort_by_key(|&k| spread(k as i32));
    }
    keys
}

/// `Double.toString`.
pub(super) fn double_string(value: f64) -> String {
    if value.is_nan() {
        return "NaN".into();
    }
    if value.is_infinite() {
        return if value < 0.0 { "-Infinity" } else { "Infinity" }.into();
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0.0"
        } else {
            "0.0"
        }
        .into();
    }
    let sign = if value < 0.0 { "-" } else { "" };
    let magnitude = value.abs();
    // Shortest digits that read back as the same double, as Java 19 and later.
    let scientific = format!("{magnitude:e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    if (1e-3..1e7).contains(&magnitude) {
        let point = exponent + 1;
        let text = if point <= 0 {
            format!("0.{}{digits}", "0".repeat((-point) as usize))
        } else if point as usize >= digits.len() {
            format!("{digits}{}.0", "0".repeat(point as usize - digits.len()))
        } else {
            format!(
                "{}.{}",
                &digits[..point as usize],
                &digits[point as usize..]
            )
        };
        format!("{sign}{text}")
    } else {
        let tail = if digits.len() > 1 { &digits[1..] } else { "0" };
        format!("{sign}{}.{tail}E{exponent}", &digits[..1])
    }
}

/// `FormatUtil.format(double)` of HTSJDK: `DecimalFormat` with at most six
/// decimals, rounding half down, no grouping, `?` for NaN and infinity.
pub(super) fn metric_double(value: f64) -> String {
    if value.is_nan() {
        return "?".into();
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    if value.is_infinite() {
        return format!("{sign}?");
    }
    let magnitude = value.abs();
    let bits = magnitude.to_bits();
    let (mantissa, exponent) = if bits >> 52 == 0 {
        (bits & ((1 << 52) - 1), -1074i32)
    } else {
        (
            (bits & ((1 << 52) - 1)) | (1 << 52),
            (bits >> 52) as i32 - 1075,
        )
    };
    if exponent >= 0 {
        // A whole number: every digit, exactly.
        return format!("{sign}{magnitude:.0}");
    }
    let scaled = u128::from(mantissa) * 1_000_000;
    let shift = -exponent as u32;
    let rounded = if shift > 100 {
        0
    } else {
        let quotient = scaled >> shift;
        let remainder = scaled & ((1u128 << shift) - 1);
        // Half down: only a remainder above one half rounds up.
        quotient + u128::from(remainder > 1u128 << (shift - 1))
    };
    let (whole, fraction) = (rounded / 1_000_000, rounded % 1_000_000);
    if fraction == 0 {
        format!("{sign}{whole}")
    } else {
        let decimals = format!("{fraction:06}");
        format!("{sign}{whole}.{}", decimals.trim_end_matches('0'))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn double_strings_match_java() {
        assert_eq!(double_string(1.0), "1.0");
        assert_eq!(double_string(100.0), "100.0");
        assert_eq!(double_string(1234567.0), "1234567.0");
        assert_eq!(double_string(12345678.0), "1.2345678E7");
        assert_eq!(double_string(1e7), "1.0E7");
        assert_eq!(double_string(0.001), "0.001");
        assert_eq!(double_string(0.0001), "1.0E-4");
        assert_eq!(double_string(0.5), "0.5");
    }

    #[test]
    fn metric_doubles_round_half_down() {
        assert_eq!(metric_double(0.293617), "0.293617");
        assert_eq!(metric_double(1178.0), "1178");
        assert_eq!(metric_double(0.0), "0");
        assert_eq!(metric_double(3.0 / 128.0), "0.023437");
        assert_eq!(metric_double(5.0 / 128.0), "0.039062");
        assert_eq!(metric_double(0.0000005), "0");
        assert_eq!(metric_double(0.0000006), "0.000001");
        assert_eq!(metric_double(1.9999999), "2");
        assert_eq!(metric_double(f64::NAN), "?");
        assert_eq!(metric_double(1e20), "100000000000000000000");
    }

    #[test]
    fn hash_set_finds_latin1_bytes() {
        let mut set = JavaHashSet::default();
        set.insert(Some("bwa".to_owned()));
        set.insert(Some("caf\u{e9}".to_owned()));
        assert!(set.contains_bytes(Some(b"bwa")));
        assert!(set.contains_bytes(Some(b"caf\xe9")));
        assert!(!set.contains_bytes(Some(b"bw")));
        assert!(!set.contains_bytes(None));
        set.insert(None);
        assert!(set.contains_bytes(None));
    }

    #[test]
    fn hash_set_iterates_like_java() {
        let mut set = JavaHashSet::default();
        set.insert(Some("bwa".into()));
        set.insert(None);
        set.insert(Some("MarkDuplicates".into()));
        // "bwa".hashCode() = 97735, spread & 15 = 2; "MarkDuplicates" lands in 13.
        let order: Vec<_> = set.iter().cloned().collect();
        assert_eq!(order[0], None);
        assert!(set.contains(&Some("bwa".into())));
        for i in 0..40 {
            set.insert(Some(format!("id{i}")));
        }
        assert_eq!(set.iter().count(), 43);
        assert_eq!(integer_key_order(3), vec![0, 1, 2]);
        let big = integer_key_order(70_000);
        assert_eq!(&big[65_535..65_538], &[65_535, 65_537, 65_536]);
    }
}
