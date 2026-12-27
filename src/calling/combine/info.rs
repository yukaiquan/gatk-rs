//! INFO of a merged variant record.
use super::site::Kind;
use crate::calling::gvcf::{Rec, median, parse_float, parse_int};
use crate::calling::number::format_vcf_double;

const DROP_INFO: &[&[u8]] = &[
    b"DP",
    b"END",
    b"MLEAC",
    b"MLEAF",
    b"AC",
    b"AF",
    b"AN",
    b"RAW_MQandDP",
];

/// What the merged records add up to.
pub(super) struct Info<'a> {
    /// The depth, and whether a record that starts here has one in its INFO.
    dp: i64,
    has_dp: bool,
    raw_mq: Option<Vec<f64>>,
    /// The values of each annotation that is a number, and the first one of each other.
    numeric: Vec<(&'a [u8], Vec<f64>)>,
    other: Vec<(&'a [u8], Option<&'a [u8]>)>,
}

impl<'a> Info<'a> {
    pub fn new(block_depth: i64) -> Self {
        Self {
            dp: block_depth,
            has_dp: false,
            raw_mq: None,
            numeric: Vec::new(),
            other: Vec::new(),
        }
    }

    /// Add a variant record with this many samples.
    pub fn add(&mut self, rec: &'a Rec, kind: Kind, samples: usize) {
        // GATK calculateVCDepth.
        self.dp += match rec.info(b"DP") {
            Some(v) => parse_int(v).unwrap_or(0),
            None => sample_depth(rec, samples),
        };
        if kind == Kind::Span {
            return;
        }
        self.has_dp |= rec.info(b"DP").is_some();
        for (key, value) in rec.info_entries() {
            if key == b"RAW_MQandDP" {
                if let Some(v) = value {
                    self.add_raw_mq(v);
                }
            } else if !DROP_INFO.contains(&key) {
                self.add_entry(key, value);
            }
        }
    }

    fn add_raw_mq(&mut self, value: &[u8]) {
        let x: Vec<f64> = value
            .split(|&b| b == b',')
            .filter_map(parse_float)
            .collect();
        match &mut self.raw_mq {
            Some(sum) if sum.len() == x.len() => {
                for (a, x) in sum.iter_mut().zip(x) {
                    *a += x;
                }
            }
            Some(_) => {}
            None => self.raw_mq = Some(x),
        }
    }

    fn add_entry(&mut self, key: &'a [u8], value: Option<&'a [u8]>) {
        if let Some(x) = value.and_then(parse_float) {
            match self.numeric.iter_mut().find(|(k, _)| *k == key) {
                Some((_, v)) => v.push(x),
                None => self.numeric.push((key, vec![x])),
            }
        } else if !self.other.iter().any(|(k, _)| *k == key) {
            self.other.push((key, value));
        }
    }

    /// Append the INFO column, in order of the keys.
    pub fn push(self, line: &mut Vec<u8>) {
        let mut info: Vec<(&[u8], Option<Vec<u8>>)> = Vec::new();
        // GATK writes a depth of 0 only when a record that starts here has it
        // in its INFO.
        if self.dp > 0 || self.has_dp {
            info.push((b"DP", Some(self.dp.to_string().into_bytes())));
        }
        if let Some(v) = self.raw_mq {
            let v: Vec<String> = v.into_iter().map(fmt_num).collect();
            info.push((b"RAW_MQandDP", Some(v.join(",").into_bytes())));
        }
        for (k, mut v) in self.numeric {
            if let Some(m) = median(&mut v) {
                info.push((k, Some(format_vcf_double(m).into_bytes())));
            }
        }
        info.extend(self.other.iter().map(|(k, v)| (*k, v.map(<[u8]>::to_vec))));
        info.sort_by_key(|x| x.0);
        if info.is_empty() {
            line.push(b'.');
        }
        for (i, (k, v)) in info.iter().enumerate() {
            if i > 0 {
                line.push(b';');
            }
            line.extend_from_slice(k);
            if let Some(v) = v {
                line.push(b'=');
                line.extend_from_slice(v);
            }
        }
    }
}

/// What a record without INFO DP adds to it: each sample's MIN_DP, or DP without one.
pub(super) fn sample_depth(r: &Rec, samples: usize) -> i64 {
    (0..samples)
        .filter_map(|s| {
            r.fmt(s, b"MIN_DP")
                .or_else(|| r.fmt(s, b"DP"))
                .and_then(parse_int)
        })
        .sum()
}

fn fmt_num(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 9.0e15 {
        format!("{}", x as i64)
    } else {
        format_vcf_double(x)
    }
}
