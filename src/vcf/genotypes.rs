//! The genotypes of a record as HTSJDK reads and writes them.
//!
//! GATK's tools copy the genotype columns as text as long as they need not look at them.
//! As soon as they do, they write them anew: GT first and the other fields by name, only
//! the fields that a sample has, no missing values at the end of a column.
use super::canonical::Annotations;
use crate::Failure;
use gatk_rust::calling::{gvcf::push_int, number::format_vcf_double};
use std::borrow::Cow;

/// The fields that HTSJDK keeps as numbers or treats apart. All others stay text.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Gt,
    Ad,
    Dp,
    Ft,
    Gq,
    Pl,
    Text,
}

struct Key<'a> {
    name: &'a str,
    kind: Kind,
}

/// The genotypes of the chosen samples, in the order they are written in.
pub(crate) struct Genotypes<'a> {
    /// The fields of FORMAT, by name with GT first.
    keys: Vec<Key<'a>>,
    /// Per sample the value of each key, `None` if it is missing. The value of GT is unused.
    values: Vec<Option<Cow<'a, str>>>,
    /// The called alleles of all samples, `None` for a missing one.
    alleles: Vec<Option<u16>>,
    calls: Vec<Call>,
    /// The places of FT, DP and GQ among the keys.
    ft: usize,
    dp: Option<usize>,
    gq: Option<usize>,
}

/// Where the alleles of a sample are.
#[derive(Clone, Copy)]
struct Call {
    from: u32,
    to: u32,
    phased: bool,
}

/// How often each allele is called in the samples without a filter, the reference first.
pub(crate) struct Counts {
    pub alleles: Vec<i32>,
}

impl Counts {
    pub fn total(&self) -> i32 {
        self.alleles.iter().sum()
    }

    /// Write AC, AF and AN (`VariantContextUtils.calculateChromosomeCounts`). With `clear`,
    /// a site without any call has none of them.
    pub fn annotate(&self, info: &mut Annotations, clear: bool) {
        let total = self.total();
        if total == 0 && clear {
            for key in ["AC", "AF", "AN"] {
                info.remove(key);
            }
            return;
        }
        info.set("AN", total.to_string());
        let alternate = &self.alleles[1..];
        if alternate.is_empty() {
            info.remove("AC");
            info.remove("AF");
            return;
        }
        let frequency = |n: &i32| match total {
            0 => format_vcf_double(0.0),
            _ => format_vcf_double(f64::from(*n) / f64::from(total)),
        };
        let ac: Vec<String> = alternate.iter().map(i32::to_string).collect();
        let af: Vec<String> = alternate.iter().map(frequency).collect();
        info.set("AC", ac.join(","));
        info.set("AF", af.join(","));
    }
}

impl<'a> Genotypes<'a> {
    /// Read the samples in `columns` of the record `cols` with `allele_count` alleles. As in
    /// GATK, all other samples must be readable too.
    /// FT is among the keys in any case; it is written if a sample has a filter.
    pub fn read(cols: &[&'a str], columns: &[usize], allele_count: usize) -> Result<Self, Failure> {
        let format: Vec<&'a str> = cols[8].split(':').collect();
        let mut order: Vec<usize> = (0..format.len()).collect();
        order.sort_unstable_by_key(|&i| (format[i] != "GT", format[i]));
        if order.windows(2).any(|w| format[w[0]] == format[w[1]]) {
            return Err("duplicate FORMAT keys are unsupported when genotypes are read".into());
        }
        if format.iter().skip(1).any(|k| *k == "GT") {
            return Err(Failure::malformed("GT must be the first genotype field"));
        }
        if format.contains(&"GL") {
            return Err("GL is unsupported when genotypes are rewritten; use PL".into());
        }
        // The place of each field of FORMAT among the sorted keys.
        let mut place = vec![0; format.len()];
        for (to, &from) in order.iter().enumerate() {
            place[from] = to;
        }
        let kind = |name: &str| match name {
            "GT" => Kind::Gt,
            "AD" => Kind::Ad,
            "DP" => Kind::Dp,
            "FT" => Kind::Ft,
            "GQ" => Kind::Gq,
            "PL" => Kind::Pl,
            _ => Kind::Text,
        };
        let mut keys: Vec<Key<'a>> = order
            .iter()
            .map(|&i| Key {
                name: format[i],
                kind: kind(format[i]),
            })
            .collect();
        if !format.contains(&"FT") {
            let at = keys.partition_point(|k| k.kind == Kind::Gt || k.name < "FT");
            let (name, kind) = ("FT", Kind::Ft);
            keys.insert(at, Key { name, kind });
            for to in place.iter_mut().filter(|to| **to >= at) {
                *to += 1;
            }
        }
        let width = keys.len();
        let place_of = |kind| keys.iter().position(|k| k.kind == kind);
        let (ft, dp, gq) = (
            place_of(Kind::Ft).expect("always there"),
            place_of(Kind::Dp),
            place_of(Kind::Gq),
        );
        let mut read = Self {
            ft,
            dp,
            gq,
            values: vec![None; width * columns.len()],
            alleles: Vec::with_capacity(2 * columns.len()),
            calls: Vec::with_capacity(columns.len()),
            keys,
        };
        for (s, &column) in columns.iter().enumerate() {
            let from = read.alleles.len() as u32;
            let mut phased = false;
            let mut rest = cols[column];
            for i in 0.. {
                let Some(&at) = place.get(i) else {
                    return Err(Failure::malformed("more genotype values than FORMAT keys"));
                };
                let (end, digits) = first_value(rest);
                let text = &rest[..end];
                match read.keys[at].kind {
                    Kind::Gt => {
                        phased = text.contains('|');
                        for index in text.split(['/', '|']).filter(|t| !t.is_empty()) {
                            read.alleles.push(allele(index, allele_count)?);
                        }
                    }
                    // As they are written: no zeros in front, no signs, no spaces.
                    Kind::Ad | Kind::Pl if digits != Digits::None => {
                        read.values[s * width + at] = Some(text.into());
                    }
                    Kind::Dp if digits == Digits::One => {
                        read.values[s * width + at] = Some(text.into());
                    }
                    kind => read.values[s * width + at] = value(kind, text)?,
                }
                if end == rest.len() {
                    break;
                }
                rest = &rest[end + 1..];
            }
            let to = read.alleles.len() as u32;
            if to == from && format[0] == "GT" {
                return Err(Failure::malformed("empty GT"));
            }
            read.calls.push(Call { from, to, phased });
        }
        if columns.len() < cols.len() - 9 {
            let kinds: Vec<Kind> = place.iter().map(|&at| read.keys[at].kind).collect();
            let mut chosen = vec![false; cols.len()];
            columns.iter().for_each(|&column| chosen[column] = true);
            for column in (9..cols.len()).filter(|&column| !chosen[column]) {
                check(cols[column], &kinds, allele_count)?;
            }
        }
        Ok(read)
    }

    pub fn samples(&self) -> usize {
        self.calls.len()
    }

    pub fn alleles(&self, sample: usize) -> &[Option<u16>] {
        let call = self.calls[sample];
        &self.alleles[call.from as usize..call.to as usize]
    }

    /// Whether at least one allele is called.
    pub fn is_called(&self, sample: usize) -> bool {
        self.alleles(sample).iter().any(Option::is_some)
    }

    /// Whether all alleles are called and they differ.
    pub fn is_het(&self, sample: usize) -> bool {
        let alleles = self.alleles(sample);
        alleles.iter().all(Option::is_some) && alleles.windows(2).any(|w| w[0] != w[1])
    }

    /// The allele that a sample has only copies of.
    pub fn is_hom(&self, sample: usize) -> Option<u16> {
        let alleles = self.alleles(sample);
        let first = (*alleles.first()?)?;
        alleles.iter().all(|a| *a == Some(first)).then_some(first)
    }

    /// The place of a field that is kept as text among the fields of FORMAT.
    pub fn place(&self, name: &str) -> Option<usize> {
        let found = |k: &Key| k.name == name && k.kind == Kind::Text;
        self.keys.iter().position(found)
    }

    /// The value of the field at `place`.
    pub fn text(&self, sample: usize, place: usize) -> Option<&str> {
        self.get(sample, Some(place))
    }

    fn get(&self, sample: usize, at: Option<usize>) -> Option<&str> {
        self.values[sample * self.keys.len() + at?].as_deref()
    }

    fn number(&self, sample: usize, at: Option<usize>) -> Option<i32> {
        self.get(sample, at)
            .map(|v| v.parse().expect("checked number"))
    }

    pub fn depth(&self, sample: usize) -> Option<i32> {
        self.number(sample, self.dp)
    }

    pub fn quality(&self, sample: usize) -> Option<i32> {
        self.number(sample, self.gq)
    }

    /// The AD column of a sample.
    pub fn allele_depths(&self, sample: usize) -> Option<&str> {
        let at = self.keys.iter().position(|k| k.kind == Kind::Ad);
        self.get(sample, at)
    }

    /// Take the field `name` out of every sample, if it is one kept as text.
    pub fn drop_text(&mut self, name: &str) {
        if let Some(at) = self.place(name) {
            let width = self.keys.len();
            for sample in 0..self.samples() {
                self.values[sample * width + at] = None;
            }
        }
    }

    /// The names of the filters that the sample failed, joined with `;`.
    pub fn filters(&self, sample: usize) -> Option<&str> {
        self.get(sample, Some(self.ft))
    }

    /// Replace the filters of a sample. `None` means that it passed.
    pub fn set_filters(&mut self, sample: usize, names: Option<Cow<'a, str>>) {
        self.values[sample * self.keys.len() + self.ft] = names;
    }

    /// Turn each call with a filter into a missing one of the same ploidy, and count the
    /// calls anew if there was any (`GATKVariantContextUtils.setFilteredGenotypeToNocall`).
    /// Returns the new counts.
    pub fn uncall_filtered(
        &mut self,
        allele_count: usize,
        info: &mut Annotations,
    ) -> Option<Counts> {
        let mut changed = false;
        for sample in 0..self.samples() {
            if self.is_called(sample) && self.filters(sample).is_some() {
                let call = self.calls[sample];
                self.alleles[call.from as usize..call.to as usize].fill(None);
                changed = true;
            }
        }
        let counts = changed.then(|| self.counts(allele_count));
        if let Some(counts) = &counts {
            counts.annotate(info, true);
        }
        counts
    }

    /// Per allele, whether a sample has it. The reference always counts.
    pub fn used(&self, allele_count: usize) -> Vec<bool> {
        let mut used = vec![false; allele_count];
        used[0] = true;
        for allele in self.alleles.iter().flatten() {
            used[usize::from(*allele)] = true;
        }
        used
    }

    pub fn counts(&self, allele_count: usize) -> Counts {
        let mut alleles = vec![0; allele_count];
        for sample in 0..self.samples() {
            if self.filters(sample).is_none() {
                for allele in self.alleles(sample).iter().flatten() {
                    alleles[usize::from(*allele)] += 1;
                }
            }
        }
        Counts { alleles }
    }

    /// Keep only the alleles `kept` (indices among `allele_count`, the reference first) and
    /// what AD, PL and GQ say about them (`AlleleSubsettingUtils.subsetAlleles`). Each kept
    /// allele must cover all called ones. `non_ref` is the new index of `<NON_REF>`, if kept.
    pub fn keep_alleles(
        &mut self,
        kept: &[usize],
        allele_count: usize,
        non_ref: Option<usize>,
    ) -> Result<(), Failure> {
        let width = self.keys.len();
        if self.keys.iter().any(|k| k.name == "SAC") {
            return Err("removing alleles is unsupported with FORMAT/SAC".into());
        }
        let place = |kind| self.keys.iter().position(|k| k.kind == kind);
        let (ad, gq, pl) = (place(Kind::Ad), place(Kind::Gq), place(Kind::Pl));
        let stale: Vec<usize> = (0..width)
            .filter(|&i| matches!(self.keys[i].name, "GP" | "PG" | "PP"))
            .collect();
        let mut indices = PlIndices::default();
        for sample in 0..self.samples() {
            let call = self.calls[sample];
            let range = call.from as usize..call.to as usize;
            let quality = self.quality(sample);
            let depth = self.depth(sample);
            let row = &mut self.values[sample * width..(sample + 1) * width];
            let ploidy = range.len();
            // Neither called nor supported: GATK takes the call back (`makeGenotypeCall`).
            let alleles = &mut self.alleles[range];
            let all = |call| alleles.iter().all(|a| *a == call);
            if quality == Some(0) && ploidy > 0 && (all(None) || all(Some(0))) {
                alleles.fill(None);
                if depth == Some(0) {
                    for at in 0..width {
                        if self.keys[at].kind != Kind::Ft {
                            row[at] = None;
                        }
                    }
                    continue;
                }
            }
            for allele in alleles.iter_mut().flatten() {
                let new = kept.iter().position(|k| *k == usize::from(*allele));
                *allele = new.expect("called allele kept") as u16;
            }
            for &at in &stale {
                row[at] = None;
            }
            if let Some(at) = pl
                && let Some(text) = row[at].take()
            {
                let old = integers(&text);
                let subset = indices.get(ploidy, allele_count, kept)?;
                let mut new_quality = None;
                if old.len() == subset.of {
                    let mut new: Vec<i64> = subset.from.iter().map(|&i| old[i]).collect();
                    let least = *new.iter().min().expect("the reference stays");
                    new.iter_mut().for_each(|v| *v -= least);
                    new_quality = match new.len() {
                        1 => quality.map(i64::from),
                        _ => Some(second_least(&new)),
                    };
                    row[at] = Some(joined(&new).into());
                }
                if let Some(at) = gq {
                    let new = new_quality.filter(|_| quality.is_some());
                    row[at] = new.map(|q| q.to_string().into());
                }
            }
            if let Some(at) = ad
                && let Some(text) = &row[at]
            {
                let old = integers(text);
                let count = |(new, &from): (usize, &usize)| match non_ref == Some(new) {
                    true => Some(0),
                    false => old.get(from).copied(),
                };
                let new: Option<Vec<i64>> = kept.iter().enumerate().map(count).collect();
                let new =
                    new.ok_or_else(|| Failure::malformed("AD has fewer values than alleles"))?;
                row[at] = Some(joined(&new).into());
            }
        }
        Ok(())
    }

    /// Append FORMAT and the samples, each after a tab. `declared` says whether the header
    /// has a field.
    pub fn write(&self, out: &mut Vec<u8>, declared: impl Fn(&str) -> bool) -> Result<(), Failure> {
        let width = self.keys.len();
        let has = |at: usize| match self.keys[at].kind {
            Kind::Gt => true,
            _ => (0..self.samples()).any(|s| self.values[s * width + at].is_some()),
        };
        let shown: Vec<usize> = (0..width).filter(|&at| has(at)).collect();
        if shown.is_empty() {
            return Err("a record without any genotype value is unsupported".into());
        }
        for (i, &at) in shown.iter().enumerate() {
            let name = self.keys[at].name;
            if !declared(name) {
                return Err(super::canonical::undeclared("FORMAT", name));
            }
            out.push(if i == 0 { b'\t' } else { b':' });
            out.extend_from_slice(name.as_bytes());
        }
        for sample in 0..self.samples() {
            out.push(b'\t');
            let row = &self.values[sample * width..(sample + 1) * width];
            let mut shown = shown.as_slice();
            // Missing values at the end are left out, but GT stays.
            while let Some((&at, rest)) = shown.split_last() {
                let missing = match self.keys[at].kind {
                    Kind::Gt | Kind::Ft => false,
                    _ => row[at]
                        .as_deref()
                        .is_none_or(|v| v.bytes().all(|b| matches!(b, b'.' | b','))),
                };
                if !missing {
                    break;
                }
                shown = rest;
            }
            for (i, &at) in shown.iter().enumerate() {
                if i > 0 {
                    out.push(b':');
                }
                match (self.keys[at].kind, &row[at]) {
                    (Kind::Gt, _) => self.write_call(out, sample),
                    // The writer shows no quality above 99.
                    (Kind::Gq, Some(value)) if value.len() > 2 => {
                        let quality: i64 = value.parse().expect("checked number");
                        push_int(out, quality.min(99));
                    }
                    (_, Some(value)) => out.extend_from_slice(value.as_bytes()),
                    (Kind::Ft, None) => out.extend_from_slice(b"PASS"),
                    (_, None) => out.push(b'.'),
                }
            }
        }
        Ok(())
    }

    fn write_call(&self, out: &mut Vec<u8>, sample: usize) {
        for (i, allele) in self.alleles(sample).iter().enumerate() {
            if i > 0 {
                out.push(if self.calls[sample].phased {
                    b'|'
                } else {
                    b'/'
                });
            }
            match allele {
                Some(n) => push_int(out, i64::from(*n)),
                None => out.push(b'.'),
            }
        }
    }
}

/// Whether HTSJDK can read a sample's column with these fields.
fn check(column: &str, kinds: &[Kind], allele_count: usize) -> Result<(), Failure> {
    let mut rest = column;
    for i in 0.. {
        let Some(kind) = kinds.get(i) else {
            return Err(Failure::malformed("more genotype values than FORMAT keys"));
        };
        let (end, digits) = first_value(rest);
        let text = &rest[..end];
        match kind {
            Kind::Gt => {
                for index in text.split(['/', '|']).filter(|t| !t.is_empty()) {
                    allele(index, allele_count)?;
                }
            }
            Kind::Dp | Kind::Gq if digits != Digits::One => {
                value(*kind, text)?;
            }
            _ => {}
        }
        if end == rest.len() {
            break;
        }
        rest = &rest[end + 1..];
    }
    Ok(())
}

fn allele(text: &str, allele_count: usize) -> Result<Option<u16>, Failure> {
    if text == "." {
        return Ok(None);
    }
    match text.parse::<u16>() {
        Ok(n) if usize::from(n) < allele_count => Ok(Some(n)),
        _ => Err(Failure::malformed(format!("invalid GT allele {text}"))),
    }
}

/// A value as HTSJDK writes it after reading it, `None` if it counts as missing.
fn value(kind: Kind, text: &str) -> Result<Option<Cow<'_, str>>, Failure> {
    if text == "." {
        return Ok(None);
    }
    Ok(match kind {
        Kind::Gt | Kind::Text => Some(text.into()),
        Kind::Ft => {
            let names = text.trim_end_matches(';');
            if names == "PASS" || names.is_empty() {
                None
            } else if !names.contains(';') {
                Some(names.into())
            } else {
                let mut names: Vec<&str> = names.split(';').collect();
                names.sort_unstable();
                Some(names.join(";").into())
            }
        }
        Kind::Dp => match text.parse::<i32>() {
            Ok(-1) => None,
            Ok(n) => Some(n.to_string().into()),
            Err(_) => return Err(Failure::malformed("invalid genotype DP")),
        },
        Kind::Gq if matches!(text.as_bytes(), [b'0'..=b'9'] | [b'1'..=b'9', b'0'..=b'9']) => {
            Some(text.into())
        }
        Kind::Gq => {
            let quality = text.parse::<f64>();
            let quality = quality.map_err(|_| Failure::malformed("invalid genotype GQ"))?;
            // Java's Math.round
            let quality = (quality + 0.5).floor() as i32;
            (quality != -1).then(|| quality.to_string().into())
        }
        // A list that is not all integers counts as missing.
        Kind::Ad | Kind::Pl => {
            let list: Result<Vec<i32>, _> = text.split(',').map(str::parse).collect();
            list.ok().map(|list| {
                let list: Vec<i64> = list.into_iter().map(i64::from).collect();
                joined(&list).into()
            })
        }
    })
}

/// Whether a value is a list of integers below 10^9, written as Java writes them.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Digits {
    None,
    One,
    Many,
}

/// The length of the first value in a sample's column and what it consists of.
fn first_value(column: &str) -> (usize, Digits) {
    let bytes = column.as_bytes();
    let (mut from, mut found) = (0, Digits::One);
    for (i, &b) in bytes.iter().enumerate() {
        if b.is_ascii_digit() {
            continue;
        }
        let number = &bytes[from..i];
        let plain = (1..=9).contains(&number.len()) && (number[0] != b'0' || number.len() == 1);
        match b {
            b':' if plain => return (i, found),
            b':' => return (i, Digits::None),
            b',' if plain => (from, found) = (i + 1, Digits::Many),
            _ => {
                let end = bytes[i..].iter().position(|&b| b == b':');
                return (end.map_or(bytes.len(), |n| i + n), Digits::None);
            }
        }
    }
    let number = &bytes[from..];
    let plain = (1..=9).contains(&number.len()) && (number[0] != b'0' || number.len() == 1);
    (bytes.len(), if plain { found } else { Digits::None })
}

fn integers(text: &str) -> Vec<i64> {
    let number = |v: &str| v.parse().expect("checked list");
    text.split(',').map(number).collect()
}

fn joined(values: &[i64]) -> String {
    let mut out = Vec::with_capacity(4 * values.len());
    for (i, v) in values.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        push_int(&mut out, *v);
    }
    String::from_utf8(out).expect("digits")
}

fn second_least(values: &[i64]) -> i64 {
    let (mut least, mut second) = (i64::MAX, i64::MAX);
    for &v in values {
        if v < least {
            (least, second) = (v, least);
        } else if v < second {
            second = v;
        }
    }
    second - least
}

/// Where the likelihoods of the genotypes of the kept alleles are among the old ones.
#[derive(Default)]
struct PlIndices {
    by_ploidy: Vec<(usize, PlSubset)>,
}

struct PlSubset {
    /// The number of genotypes of all alleles.
    of: usize,
    from: Vec<usize>,
}

impl PlIndices {
    fn get(
        &mut self,
        ploidy: usize,
        allele_count: usize,
        kept: &[usize],
    ) -> Result<&PlSubset, Failure> {
        let known = self.by_ploidy.iter().position(|(p, _)| *p == ploidy);
        let at = match known {
            Some(at) => at,
            None => {
                self.by_ploidy
                    .push((ploidy, PlSubset::new(ploidy, allele_count, kept)?));
                self.by_ploidy.len() - 1
            }
        };
        Ok(&self.by_ploidy[at].1)
    }
}

impl PlSubset {
    fn new(ploidy: usize, allele_count: usize, kept: &[usize]) -> Result<Self, Failure> {
        let too_many = || Failure::from("too many alleles for this ploidy");
        let of = choose(allele_count + ploidy - 1, ploidy).ok_or_else(too_many)?;
        let new = choose(kept.len() + ploidy - 1, ploidy).ok_or_else(too_many)?;
        let mut from = Vec::with_capacity(new);
        // The genotypes in VCF order: the last allele changes slowest.
        let mut genotype = vec![0usize; ploidy];
        for _ in 0..new {
            let index = |(i, &a): (usize, &usize)| choose(kept[a] + i, i + 1);
            let index: Option<usize> = genotype.iter().enumerate().map(index).sum();
            from.push(index.ok_or_else(too_many)?);
            let next = (0..ploidy).find(|&i| i + 1 == ploidy || genotype[i] < genotype[i + 1]);
            if let Some(i) = next {
                genotype[i] += 1;
                genotype[..i].fill(0);
            }
        }
        Ok(Self { of, from })
    }
}

/// The binomial coefficient, unless it is too large to be the length of a list.
fn choose(n: usize, k: usize) -> Option<usize> {
    if k > n {
        return Some(0);
    }
    let k = k.min(n - k);
    let mut result = 1usize;
    for i in 0..k {
        result = result.checked_mul(n - i)? / (i + 1);
    }
    (result <= i32::MAX as usize).then_some(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record<'a>(format: &'a str, samples: &[&'a str]) -> Vec<&'a str> {
        let mut cols = vec!["1", "5", ".", "A", "C,G", ".", ".", ".", format];
        cols.extend(samples);
        cols
    }

    fn read<'a>(cols: &[&'a str]) -> Genotypes<'a> {
        let columns: Vec<usize> = (9..cols.len()).collect();
        Genotypes::read(cols, &columns, 3).unwrap()
    }

    fn written(genotypes: &Genotypes) -> String {
        let mut out = Vec::new();
        genotypes.write(&mut out, |_| true).unwrap();
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn fields_are_sorted_and_missing_ones_dropped() {
        let cols = record(
            "GT:PL:DP:AD:XX:FT:YY",
            &["0/1:1,0,2,3,4,5:07:1,2,0:.:b;a", ".|1:.:.:.,.,.:.:PASS:.,."],
        );
        assert_eq!(
            written(&read(&cols)),
            "\tGT:AD:DP:FT:PL:YY\t0/1:1,2,0:7:a;b:1,0,2,3,4,5\t.|1:.:.:PASS"
        );
        let cols = record("GT:GQ", &["0/1:150", "2:12.5", "./.:-1"]);
        assert_eq!(written(&read(&cols)), "\tGT:GQ\t0/1:99\t2:13\t./.");
    }

    #[test]
    fn alleles_go_with_their_values() {
        let cols = record(
            "GT:AD:DP:GQ:PL:GP",
            &[
                "0/2:3,1,4:8:9:9,50,60,0,70,80:1",
                "0/0:0,0,0:0:0:0,0,0,0,0,0:1",
                "0/0:4,0,0:4:0:0,0,9,0,9,9:1",
                "2:1,0,2:3:5:7,8,0:.",
                "0/2:1,0,2:3:5:0,1,2",
            ],
        );
        let mut genotypes = read(&cols);
        assert_eq!(genotypes.used(3), [true, false, true]);
        genotypes.keep_alleles(&[0, 2], 3, None).unwrap();
        assert_eq!(
            written(&genotypes),
            "\tGT:AD:DP:GQ:PL\t0/1:3,4:8:9:9,0,80\t./.\t./.:4,0:4:0:0,0,9\t1:1,2:3:7:7,0\t0/1:1,2:3"
        );
    }

    #[test]
    fn likelihoods_of_any_ploidy() {
        // Per genotype of 4 copies of 4 alleles, in VCF order, its alleles.
        let mut all = Vec::new();
        for d in 0..4 {
            for c in 0..=d {
                for b in 0..=c {
                    for a in 0..=b {
                        all.push([a, b, c, d]);
                    }
                }
            }
        }
        let subset = PlSubset::new(4, 4, &[0, 1, 3]).unwrap();
        assert_eq!(subset.of, all.len());
        let kept: Vec<_> = (all.iter())
            .enumerate()
            .filter(|(_, g)| !g.contains(&2))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(subset.from, kept);
    }

    #[test]
    fn filters_and_counts() {
        let cols = record("GT:PL", &["0/1:1", "1|2:2", "./2"]);
        let mut genotypes = read(&cols);
        assert_eq!(genotypes.counts(3).alleles, [1, 2, 2]);
        assert!(genotypes.is_het(1) && !genotypes.is_het(2));
        genotypes.set_filters(1, Some("b;z".into()));
        genotypes.set_filters(0, None);
        assert_eq!(genotypes.counts(3).alleles, [1, 1, 1]);
        let counted = |genotypes: &mut Genotypes, info| {
            let mut info = Annotations::new(info);
            genotypes.uncall_filtered(3, &mut info);
            let mut text = Vec::new();
            info.write(&mut text);
            String::from_utf8(text).unwrap()
        };
        let info = "AC=9,9;AF=1,1;AN=9;DP=2";
        let counts = "AC=1,1;AF=0.333,0.333;AN=3;DP=2";
        assert_eq!(counted(&mut genotypes, info), counts);
        assert_eq!(
            written(&genotypes),
            "\tGT:FT:PL\t0/1:PASS:1\t.|.:b;z:2\t./2:PASS"
        );
        // Nothing is left to take back.
        assert_eq!(counted(&mut genotypes, info), info);
        for sample in 0..3 {
            genotypes.set_filters(sample, Some("b".into()));
        }
        assert_eq!(counted(&mut genotypes, info), "DP=2");
    }

    #[test]
    fn samples_left_out_must_be_readable() {
        let result = |other| {
            let cols = record("GT:DP:GQ:PL", &["0/1:3:4:1,0,2", other]);
            Genotypes::read(&cols, &[9], 3).map(|_| ())
        };
        for good in ["0/2:1:2.6:x", ".", "./.:.:."] {
            assert!(result(good).is_ok(), "{good}");
        }
        for bad in ["0/3", "0/1:x", "0/1:1:x", "0/1:1:2:.:5"] {
            assert!(result(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn values_are_told_apart() {
        for (text, expected) in [
            ("0", (1, Digits::One)),
            ("12:3", (2, Digits::One)),
            ("10,0,999999999:.", (14, Digits::Many)),
            ("1:", (1, Digits::One)),
            ("", (0, Digits::None)),
            (":", (0, Digits::None)),
            ("1,:2", (2, Digits::None)),
            (",1", (2, Digits::None)),
            ("01", (2, Digits::None)),
            ("1,00", (4, Digits::None)),
            ("-1:2", (2, Digits::None)),
            ("1234567890", (10, Digits::None)),
            ("1,.:4", (3, Digits::None)),
        ] {
            assert_eq!(first_value(text), expected, "{text}");
        }
    }

    #[test]
    fn broken_input_stops() {
        for (format, sample) in [
            ("GT", "0/3"),
            ("GT", "0/1:3"),
            ("GT:DP", "0/1:x"),
            ("DP:GT", "3:0/1"),
            ("GT:DP:DP", "0/1:3:3"),
        ] {
            let cols = record(format, &[sample]);
            assert!(
                Genotypes::read(&cols, &[9], 3).is_err(),
                "{format} {sample}"
            );
        }
    }
}
