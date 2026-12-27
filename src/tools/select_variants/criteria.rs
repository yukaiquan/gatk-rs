//! Which records to keep, leaving samples and intervals aside.
use super::ids::IdSet;
use crate::{Failure, vcf::properties::Properties};
use std::collections::HashSet;

pub(super) const TYPES: &[&str] = &["SNP", "INDEL", "MNP", "MIXED", "SYMBOLIC", "NO_VARIATION"];

pub(super) struct Criteria {
    pub kinds: HashSet<String>,
    pub ignore_non_ref: bool,
    /// Bounds of the length change of an indel, inclusive.
    pub indel_size: (i32, i32),
    pub keep_ids: IdSet,
    pub remove_ids: IdSet,
    pub exclude_filtered: bool,
    pub exclude_non_variants: bool,
    /// The argument of `--restrict-alleles-to`.
    pub alleles: Option<String>,
}

impl Criteria {
    pub fn matches(&self, cols: &[&str]) -> Result<bool, Failure> {
        // The type is decided over all alleles; only the type predicate ignores NON_REF.
        // Allele number, indel bounds, annotations and output still use the original site.
        let kind = Properties::from_alleles(cols[3], cols[4])?.kind;
        let selection_kind = if self.ignore_non_ref {
            type_without_non_ref(cols[3], cols[4])?
        } else {
            kind
        };
        let biallelic = cols[4] != "." && !cols[4].contains(',');
        let (min, max) = self.indel_size;
        // The pinned engine installs no type predicate when the final set is empty.
        let chosen = (self.kinds.is_empty() || self.kinds.contains(selection_kind))
            && indel_sizes_match(kind, cols[3], cols[4], min, max)
            && (self.keep_ids.is_empty() || self.keep_ids.matches(cols[2]))
            && !self.remove_ids.matches(cols[2])
            && (!self.exclude_filtered || matches!(cols[6], "PASS" | "."))
            && match self.alleles.as_deref() {
                Some("BIALLELIC") => biallelic,
                Some("MULTIALLELIC") => !biallelic,
                _ => true,
            };
        Ok(chosen && (!self.exclude_non_variants || polymorphic(cols)?))
    }
}

/// HTSJDK getType(true) skips both symbolic non-reference placeholders.
/// Literal spanning deletion `*` and other symbolic alleles remain in the type.
fn type_without_non_ref(reference: &str, alternate: &str) -> Result<&'static str, Failure> {
    let retained = alternate
        .split(',')
        .filter(|allele| !matches!(*allele, "<NON_REF>" | "<*>"))
        .collect::<Vec<_>>()
        .join(",");
    if retained.is_empty() {
        Ok("NO_VARIATION")
    } else {
        Ok(Properties::from_alleles(reference, &retained)?.kind)
    }
}

/// Called alternate alleles among unfiltered genotypes; no allele remapping.
fn polymorphic(cols: &[&str]) -> Result<bool, Failure> {
    if cols[4] == "." {
        return Ok(false);
    }
    let mut alternate = cols.len() == 8;
    if cols.len() > 8 {
        let mut keys = HashSet::new();
        if cols[8].split(':').any(|key| !keys.insert(key)) {
            return Err(Failure::from(
                "duplicate FORMAT keys are unsupported for genotype-based selection",
            ));
        }
        for column in 9..cols.len() {
            // Decode every sample, even if an earlier sample carries an alternate.
            let values = crate::vcf::genotype::genotype_values(cols, column, None)?;
            if !values.contains_key("FT") && keys.contains("GT") {
                let gt = cols[column]
                    .split(':')
                    .next()
                    .expect("nonempty validated field");
                for allele in gt.split(['/', '|']) {
                    if allele != "."
                        && allele
                            .parse::<usize>()
                            .map_err(|_| Failure::malformed("invalid genotype allele"))?
                            > 0
                    {
                        alternate = true;
                    }
                }
            }
        }
    }
    Ok(alternate && !matches!(cols[4], "*" | "<*:DEL>"))
}

/// Pinned HTSJDK getIndelLengths: only INDEL/MIXED, but then every ALT
/// contributes its length delta (including zero SNP delta and zero-length symbolic alleles).
fn indel_sizes_match(kind: &str, reference: &str, alternate: &str, min: i32, max: i32) -> bool {
    if !matches!(kind, "INDEL" | "MIXED") {
        return true;
    }
    alternate.split(',').all(|a| {
        let len = if a.starts_with('<') && a.ends_with('>') {
            0
        } else {
            a.len()
        };
        let difference = len.abs_diff(reference.len()) as i64;
        difference >= i64::from(min) && difference <= i64::from(max)
    })
}
