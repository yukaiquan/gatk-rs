//! What happens to a selected record: fewer samples, fewer alleles, filtered calls taken back.
//!
//! The steps and their order are those of `SelectVariants.apply` in GATK. A record goes
//! through [`Genotypes`] only if one of the options needs it.
use super::{
    Options,
    expressions::{Changed, Expressions, counted, given},
};
use std::cell::OnceCell;

use crate::tools::jexl::{expression::Value, site::Record};
use crate::{
    Failure,
    vcf::{
        canonical::{Annotations, Canonical},
        genotypes::{Counts, Genotypes},
        output::sample_names,
        scan::record_end,
    },
};

pub struct Subset {
    /// Keep only records for which one of these holds.
    expressions: Option<Expressions>,
    /// The columns of the samples that are written, in their order.
    columns: Vec<usize>,
    /// How many samples the input has.
    total: usize,
    /// Whether samples were chosen by name.
    by_name: bool,
    remove_unused: bool,
    filtered_nocall: bool,
    variants_only: bool,
    keep_ac: bool,
    keep_dp: bool,
    sites_only: bool,
    preserve_alleles: bool,
    nocalls: Option<(i32, f64)>,
    filtered: Option<super::Bounds>,
    drop_info: Vec<String>,
    drop_format: Vec<String>,
    /// Whether the genotypes are read and written anew instead of copied.
    rewrite: bool,
}

/// FORMAT fields that HTSJDK keeps apart from the other attributes of a
/// genotype: `--drop-genotype-annotation` cannot take them away.
const INLINE: &[&str] = &["GT", "AD", "DP", "FT", "GQ", "PL"];

impl Subset {
    /// `cols` is the `#CHROM` line.
    pub fn new(options: &Options, cols: &[&str]) -> Result<Self, Failure> {
        sample_names(cols)?;
        let names = cols.get(9..).unwrap_or_default();
        // GATK's `createSampleNameInclusionList`.
        let mut samples = options.samples.clone();
        let mut absent: Vec<&str> = (samples.iter())
            .map(String::as_str)
            .filter(|name| !names.contains(name))
            .collect();
        if !absent.is_empty() {
            if options.allow_absent {
                let absent: Vec<String> = absent.iter().map(|s| (*s).to_owned()).collect();
                samples.retain(|s| !absent.contains(s));
            } else {
                absent.sort_unstable();
                return Err(Failure::cli(format!(
                    "samples of -sn that are not in the VCF: {}; to leave them out, add \
                     --allow-nonoverlapping-command-line-samples",
                    absent.join(", ")
                )));
            }
        }
        let all = samples.is_empty();
        let by_name = !all || !options.excluded.is_empty();
        let mut columns: Vec<usize> = (9..cols.len())
            .filter(|&i| all || samples.contains(cols[i]))
            .filter(|&i| !options.excluded.contains(cols[i]))
            .collect();
        if by_name && columns.is_empty() {
            return Err(Failure::cli(
                "all samples requested to be included were also requested to be excluded",
            ));
        }
        if options.fail_on_unsorted && !names.is_sorted() {
            return Err(Failure::cli(
                "input file genotypes are unsorted and --fail-on-unsorted-genotype is true",
            ));
        }
        if options.remove_unused && names.is_empty() {
            return Err("--remove-unused-alternates needs genotypes".into());
        }
        columns.sort_unstable_by_key(|&i| cols[i]);
        let mut expressions = Expressions::new(&options.select)?;
        if let Some(own) = &mut expressions {
            let left = columns.iter().map(|&i| cols[i]).collect();
            own.resolve(&if own.first { names.to_vec() } else { left });
        }
        Ok(Self {
            expressions,
            total: names.len(),
            by_name,
            remove_unused: options.remove_unused,
            filtered_nocall: options.filtered_nocall,
            variants_only: options.variants_only,
            keep_ac: options.keep_ac,
            keep_dp: options.keep_dp,
            sites_only: options.sites_only,
            preserve_alleles: options.preserve_alleles,
            nocalls: options.nocalls,
            filtered: options.filtered,
            drop_info: options.drop_info.clone(),
            drop_format: options.drop_format.clone(),
            // HTSJDK reads all genotypes if it has to sort the samples.
            rewrite: !names.is_empty()
                && (by_name
                    || options.remove_unused
                    || options.filtered_nocall
                    || options.variants_only
                    || !options.drop_format.is_empty()
                    || !names.is_sorted()),
            columns,
        })
    }

    /// The `#CHROM` line of the output.
    pub fn header(&self, cols: &[&str]) -> String {
        if self.sites_only || self.total == 0 {
            return cols[..8].join("\t");
        }
        let mut line = cols[..9].join("\t");
        for &i in &self.columns {
            line.push('\t');
            line.push_str(cols[i]);
        }
        line
    }

    /// Append the record to `out` as a line and return its first and last position.
    /// `None` if `--exclude-non-variants` drops it.
    pub fn record(
        &self,
        canonical: &Canonical,
        cols: &[&str],
        out: &mut Vec<u8>,
    ) -> Result<Option<(i32, i32)>, Failure> {
        let row = canonical.record(cols)?;
        let start: i32 = (cols[1].parse()).map_err(|_| Failure::malformed("invalid position"))?;
        // HTSJDK writes genotypes anew once an expression has looked at them.
        let mut rewrite = self.rewrite;
        let passes = |first: bool, columns: &[usize], rewrite: &mut bool| {
            let Some(own) = self.expressions.as_ref().filter(|x| x.first == first) else {
                return Ok(true);
            };
            let read = OnceCell::new();
            let genotypes = || {
                if self.total > 0 && read.get().is_none() {
                    let alleles = allele_count(cols[4]);
                    let _ = read.set(Genotypes::read(cols, columns, alleles)?);
                }
                Ok(read.get())
            };
            let holds = own.pass(
                Record {
                    contig: cols[0],
                    start,
                    reference: cols[3],
                    alternate: cols[4],
                    quality: cols[5],
                    info: cols[7],
                    filters: &filters(cols[6]),
                    changed: &[],
                },
                &|name| canonical.is_flag(name),
                &genotypes,
            );
            *rewrite |= read.get().is_some();
            holds
        };
        let all: Vec<usize> = (9..9 + self.total).collect();
        if !passes(true, &all, &mut rewrite)? || !self.counts_pass(cols)? {
            return Ok(None);
        }
        if !rewrite {
            // Without genotypes, a site with an alternate allele counts as variable.
            if self.variants_only && (cols[4] == "." || is_spanning(&row[4])) {
                return Ok(None);
            }
            if !passes(false, &self.columns, &mut rewrite)? {
                return Ok(None);
            }
        }
        if !rewrite {
            let end = if self.sites_only { 8 } else { row.len() };
            for (i, column) in row[..end].iter().enumerate() {
                if i > 0 {
                    out.push(b'\t');
                }
                if i == 7 && !self.drop_info.is_empty() {
                    let mut info = Annotations::new(column);
                    self.drop_info.iter().for_each(|key| info.remove(key));
                    info.write(out);
                } else {
                    out.extend_from_slice(column.as_bytes());
                }
            }
            out.push(b'\n');
            return Ok(Some((start, record_end(cols, start)?)));
        }
        let mut alleles: Vec<&str> = vec![&row[3]];
        if cols[4] != "." {
            alleles.extend(row[4].split(','));
        }
        let mut genotypes = Genotypes::read(cols, &self.columns, alleles.len())?;
        let mut info = Annotations::new(&row[7]);
        let mut changed = Changed::new();
        let mut shift = 0;
        if self.by_name || self.remove_unused {
            let kept: Vec<usize> = match self.remove_unused {
                true => {
                    let used = genotypes.used(alleles.len());
                    (0..alleles.len()).filter(|&i| used[i]).collect()
                }
                false => (0..alleles.len()).collect(),
            };
            let fewer = kept.len() < alleles.len();
            if fewer || genotypes.samples() < self.total {
                let depth = depth(&genotypes);
                let old = std::mem::take(&mut alleles);
                alleles = kept.iter().map(|&i| old[i]).collect();
                if fewer {
                    let non_ref = alleles.iter().position(|a| *a == "<NON_REF>");
                    genotypes.keep_alleles(&kept, old.len(), non_ref)?;
                }
                let counts = genotypes.counts(alleles.len());
                self.annotate(&mut info, &counts, fewer.then_some(&kept), depth)?;
                if self.expressions.is_some() {
                    self.change(cols[7], &counts, fewer, depth, &mut changed);
                }
                if !self.preserve_alleles {
                    shift = trim_alleles(&mut alleles);
                }
            }
        }
        if self.filtered_nocall {
            let counts = genotypes.uncall_filtered(alleles.len(), &mut info);
            if let Some(counts) = counts {
                counted(&counts, true, &mut changed);
            }
        }
        if self.variants_only {
            let counts = genotypes.counts(alleles.len());
            let spanning = alleles.len() == 2 && is_spanning(alleles[1]);
            if alleles.len() == 1 || counts.alleles[0] == counts.total() || spanning {
                return Ok(None);
            }
        }
        let end = match shift {
            0 => record_end(cols, start)?,
            _ => start + shift + alleles[0].len() as i32 - 1,
        };
        let start = start + shift;
        let position = start.to_string();
        let alternate = match alleles.len() {
            1 => ".".to_owned(),
            _ => alleles[1..].join(","),
        };
        if let Some(own) = self.expressions.as_ref().filter(|x| !x.first) {
            let record = Record {
                contig: cols[0],
                start,
                reference: alleles[0],
                alternate: &alternate,
                quality: cols[5],
                info: cols[7],
                filters: &filters(cols[6]),
                changed: &changed,
            };
            let genotypes = || Ok(Some(&genotypes));
            if !own.pass(record, &|name| canonical.is_flag(name), &genotypes)? {
                return Ok(None);
            }
        }
        for column in [&row[0], &*position, &row[2], alleles[0]] {
            out.extend_from_slice(column.as_bytes());
            out.push(b'\t');
        }
        for column in [&*alternate, &row[5], &row[6]] {
            out.extend_from_slice(column.as_bytes());
            out.push(b'\t');
        }
        self.drop_info.iter().for_each(|key| info.remove(key));
        info.write(out);
        if !self.sites_only {
            for key in &self.drop_format {
                if INLINE.contains(&key.as_str()) && cols[8].split(':').any(|k| k == key) {
                    return Err(Failure::cli(format!(
                        "{}:{}: FORMAT/{key} cannot be dropped: GATK stops here, because \
                         the field stays in the genotypes while its header line is gone",
                        cols[0], cols[1]
                    )));
                }
                genotypes.drop_text(key);
            }
            genotypes.write(out, |name| canonical.declares_format(name))?;
        }
        out.push(b'\n');
        Ok(Some((start, end)))
    }

    /// Whether the numbers of missing and filtered calls of the chosen samples are within
    /// the bounds that are asked for (`SelectVariants.apply`).
    fn counts_pass(&self, cols: &[&str]) -> Result<bool, Failure> {
        if self.nocalls.is_none() && self.filtered.is_none() {
            return Ok(true);
        }
        let alleles = allele_count(cols[4]);
        let (mut missing, mut filtered) = (0i32, 0i32);
        if self.total > 0 {
            let genotypes = Genotypes::read(cols, &self.columns, alleles)?;
            for sample in 0..genotypes.samples() {
                let calls = genotypes.alleles(sample);
                if !calls.is_empty() && calls.iter().all(Option::is_none) {
                    missing += 1;
                }
                if genotypes.filters(sample).is_some() {
                    filtered += 1;
                }
            }
        }
        let samples = if self.total > 0 {
            self.columns.len() as i32
        } else {
            0
        };
        if let Some(b) = self.filtered {
            // GATK divides whole numbers here, so the fraction is 0 or 1.
            let fraction = if samples == 0 {
                0.0
            } else {
                f64::from(filtered / samples)
            };
            if filtered > b.max
                || filtered < b.min
                || fraction > b.max_fraction
                || fraction < b.min_fraction
            {
                return Ok(false);
            }
        }
        if let Some((max, max_fraction)) = self.nocalls {
            let fraction = if samples == 0 {
                0.0
            } else {
                f64::from(missing) / f64::from(samples)
            };
            if missing > max || fraction > max_fraction {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// What [`Self::annotate`] changes in INFO, as an expression sees it. `fewer` says
    /// whether alleles are gone.
    fn change<'a>(
        &self,
        info: &'a str,
        counts: &Counts,
        fewer: bool,
        depth: Option<i32>,
        changed: &mut Changed<'a>,
    ) {
        changed.extend([("MLEAC", Value::Missing), ("MLEAF", Value::Missing)]);
        if self.keep_ac {
            for (key, original) in [("AC", "AC_Orig"), ("AF", "AF_Orig"), ("AN", "AN_Orig")] {
                let value = given(info, key);
                // The values for some of the alleles are a list, even of one.
                let list = value.filter(|_| fewer && key != "AN").map(|_| Value::List);
                changed.extend(list.or(value).map(|value| (original, value)));
            }
        }
        counted(counts, false, changed);
        if self.keep_dp {
            changed.extend(given(info, "DP").map(|value| ("DP_Orig", value)));
        }
        changed.extend(depth.map(|depth| ("DP", Value::Integer(depth))));
    }

    /// Bring INFO in line with the samples and alleles that are left. `kept` has the old
    /// numbers of the alleles, if some are gone; `depth` is the sum of FORMAT/DP.
    fn annotate(
        &self,
        info: &mut Annotations,
        counts: &Counts,
        kept: Option<&Vec<usize>>,
        depth: Option<i32>,
    ) -> Result<(), Failure> {
        info.remove("MLEAC");
        info.remove("MLEAF");
        if self.keep_ac {
            for (key, original) in [("AC", "AC_Orig"), ("AF", "AF_Orig")] {
                let Some(value) = info.get(key) else {
                    continue;
                };
                let value = match kept {
                    None => value.to_owned(),
                    Some(kept) if kept.len() == 1 => ".".to_owned(),
                    Some(kept) => {
                        let old: Vec<&str> = value.split(',').collect();
                        let values = kept[1..].iter().map(|&i| old.get(i - 1).copied());
                        let values: Option<Vec<&str>> = values.collect();
                        let short = || Failure::malformed(format!("{key} has too few values"));
                        values.ok_or_else(short)?.join(",")
                    }
                };
                info.set(original, value);
            }
            if let Some(value) = info.get("AN").map(str::to_owned) {
                info.set("AN_Orig", value);
            }
        }
        counts.annotate(info, false);
        if self.keep_dp
            && let Some(value) = info.get("DP").map(str::to_owned)
        {
            info.set("DP_Orig", value);
        }
        if let Some(depth) = depth {
            info.set("DP", depth.to_string());
        }
        Ok(())
    }
}

/// The number of alleles with this ALT column.
fn allele_count(alternate: &str) -> usize {
    match alternate {
        "." => 1,
        list => 1 + list.split(',').count(),
    }
}

/// The names in a FILTER column.
fn filters(column: &str) -> Vec<&str> {
    match column {
        "." | "PASS" => Vec::new(),
        names => names.split(';').collect(),
    }
}

/// The depth of the samples without a filter.
fn depth(genotypes: &Genotypes) -> Option<i32> {
    (0..genotypes.samples())
        .filter(|&s| genotypes.filters(s).is_none())
        .filter_map(|s| genotypes.depth(s))
        .reduce(i32::wrapping_add)
}

fn is_spanning(allele: &str) -> bool {
    matches!(allele, "*" | "<*:DEL>")
}

/// Remove the bases that all alleles share and return how far the position moves
/// (`GATKVariantContextUtils.trimAlleles`). The end goes first, and one base stays.
fn trim_alleles(alleles: &mut [&str]) -> i32 {
    let fixed = |a: &str| a == "*" || a.starts_with('<');
    if alleles.len() < 2 || alleles.iter().any(|a| a.len() == 1 && !fixed(a)) {
        return 0;
    }
    let sequences: Vec<&[u8]> = (alleles.iter())
        .filter(|a| !fixed(a))
        .map(|a| a.as_bytes())
        .collect();
    let shortest = sequences.iter().map(|s| s.len()).min().unwrap_or(0);
    let same = |base: &dyn Fn(&[u8]) -> u8| {
        let first = base(sequences[0]);
        sequences.iter().all(|s| base(s) == first)
    };
    let mut end = 0;
    while end < shortest && same(&|s| s[s.len() - 1 - end]) {
        end += 1;
    }
    let mut start = 0;
    while start + end < shortest && same(&|s| s[start]) {
        start += 1;
    }
    if start + end == shortest {
        // Nothing would be left of an allele.
        match start {
            0 => end -= 1,
            _ => start -= 1,
        }
    }
    for allele in alleles.iter_mut().filter(|a| !fixed(a)) {
        *allele = &allele[start..allele.len() - end];
    }
    start as i32
}

#[cfg(test)]
mod tests {
    use super::trim_alleles;

    #[test]
    fn trimming() {
        for (alleles, trimmed, shift) in [
            (vec!["ATG", "AG"], vec!["AT", "A"], 0),
            (vec!["ATG", "ACG"], vec!["T", "C"], 1),
            (vec!["AT", "AAT"], vec!["A", "AA"], 0),
            (vec!["CAAA", "CAAAA", "*"], vec!["C", "CA", "*"], 0),
            (vec!["ATG", "*"], vec!["A", "*"], 0),
            (vec!["GCAT", "GCGG", "GCA"], vec!["AT", "GG", "A"], 2),
            (vec!["TCAT", "TCATA", "TC"], vec!["CAT", "CATA", "C"], 1),
            (vec!["A", "AT"], vec!["A", "AT"], 0),
            (vec!["AT"], vec!["AT"], 0),
        ] {
            let mut found = alleles.clone();
            assert_eq!(
                (trim_alleles(&mut found), found),
                (shift, trimmed),
                "{alleles:?}"
            );
        }
    }
}
