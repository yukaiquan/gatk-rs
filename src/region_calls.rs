//! Fail-closed ownership/coverage contract for experimental one-SNP-per-region outputs.
use crate::activity_regions::Region;
use std::collections::{BTreeMap, BTreeSet};
/// Merges only complete, uniquely owned SNP records. A mismatch manifest is an
/// audit of admitted reads, not evidence of genome-wide sensitivity or confidence.
pub fn merge_snp_regions(
    regions: &[Region],
    outputs: &[(usize, String)],
    observed: &BTreeMap<u32, (u8, u8)>,
) -> Result<String, &'static str> {
    merge(regions, outputs, observed, false)
}
/// Explicit multi-SNP regions; the same ownership and complete manifest audit applies.
pub fn merge_multi_snp_regions(
    regions: &[Region],
    outputs: &[(usize, String)],
    observed: &BTreeMap<u32, (u8, u8)>,
) -> Result<String, &'static str> {
    merge(regions, outputs, observed, true)
}
fn merge(
    regions: &[Region],
    outputs: &[(usize, String)],
    observed: &BTreeMap<u32, (u8, u8)>,
    multiple: bool,
) -> Result<String, &'static str> {
    if regions.is_empty() || observed.is_empty() {
        return Err("nonempty regions and observed SNP manifest required");
    }
    for (i, r) in regions.iter().enumerate() {
        if r.start == 0
            || r.end < r.start
            || r.padded_start == 0
            || r.padded_start > r.start
            || r.padded_end < r.end
            || (i > 0 && regions[i - 1].end.checked_add(1) != Some(r.start))
        {
            return Err("invalid or noncontiguous region cores");
        }
    }
    let active: BTreeSet<_> = regions
        .iter()
        .enumerate()
        .filter(|(_, r)| r.active)
        .map(|(i, _)| i)
        .collect();
    let mut used = BTreeSet::new();
    let mut calls = BTreeMap::new();
    let mut header = None;
    let mut contig: Option<String> = None;
    for (i, vcf) in outputs {
        if !active.contains(i) || !used.insert(*i) {
            return Err("duplicate or inactive region result");
        }
        let lines: Vec<_> = vcf.lines().collect();
        let records: Vec<_> = lines.iter().filter(|l| !l.starts_with('#')).collect();
        if records.is_empty() || records.len() > 16 || (!multiple && records.len() != 1) {
            return Err("require 1..16 SNP records per active region, exactly one in default mode");
        }
        let h = lines
            .iter()
            .filter(|l| l.starts_with('#'))
            .copied()
            .collect::<Vec<_>>()
            .join("\n");
        if !h.starts_with("##fileformat=VCFv4.2\n") || !h.contains("\n#CHROM\t") {
            return Err("invalid region VCF header");
        }
        if header.as_ref().is_some_and(|old| old != &h) {
            return Err("region sample/contig/header mismatch");
        }
        header = Some(h);
        for record in records {
            let f: Vec<_> = record.split('\t').collect();
            if f.len() != 10 || f[3].len() != 1 || f[4].len() != 1 {
                return Err("only biallelic SNP records supported");
            }
            if f[0].is_empty()
                || contig.as_ref().is_some_and(|c| c != f[0])
                || !b"ACGT".contains(&f[3].as_bytes()[0])
                || !b"ACGT".contains(&f[4].as_bytes()[0])
                || f[3] == f[4]
            {
                return Err("inconsistent contig or invalid SNP alleles");
            }
            contig = Some(f[0].to_owned());
            let pos: u32 = f[1].parse().map_err(|_| "invalid SNP position")?;
            let r = &regions[*i];
            if pos < r.start || pos > r.end {
                return Err("candidate outside owning region core");
            }
            if observed.get(&pos) != Some(&(f[3].as_bytes()[0], f[4].as_bytes()[0])) {
                return Err("candidate does not match admitted-read SNP manifest");
            }
            if calls.insert(pos, record.to_string()).is_some() {
                return Err("duplicate candidate position");
            }
        }
    }
    if used != active || calls.len() != observed.len() {
        return Err("active-region or observed-SNP coverage incomplete");
    }
    let h = header.ok_or("no active region output")?.replacen(
        if multiple {
            "##source=gatk-rust-experimental-regional-snps"
        } else {
            "##source=gatk-rust-experimental-single-site"
        },
        "##source=gatk-rust-experimental-multi-region",
        1,
    );
    Ok(format!(
        "{h}\n{}\n",
        calls.values().cloned().collect::<Vec<_>>().join("\n")
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    fn v(pos: u32) -> String {
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nc\t{pos}\t.\tA\tC\t.\t.\t.\tGT:PL\t0/1:1,0,1\n"
        )
    }
    #[test]
    fn rejects_missing_duplicate_and_padding_owned_calls() {
        let r = vec![
            Region {
                start: 1,
                end: 50,
                padded_start: 1,
                padded_end: 80,
                active: true,
            },
            Region {
                start: 51,
                end: 100,
                padded_start: 20,
                padded_end: 100,
                active: true,
            },
        ];
        let manifest = BTreeMap::from([(25, (b'A', b'C')), (75, (b'A', b'C'))]);
        assert!(merge_snp_regions(&r, &[(0, v(25)), (1, v(75))], &manifest).is_ok());
        for out in [
            vec![(0, v(25))],
            vec![(0, v(25)), (0, v(25))],
            vec![(0, v(75)), (1, v(25))],
        ] {
            assert!(merge_snp_regions(&r, &out, &manifest).is_err());
        }
    }
    #[test]
    fn adjacent_core_endpoints_sort_and_cover_manifest() {
        let r = [
            Region {
                start: 1,
                end: 50,
                padded_start: 1,
                padded_end: 100,
                active: true,
            },
            Region {
                start: 51,
                end: 100,
                padded_start: 1,
                padded_end: 100,
                active: true,
            },
        ];
        let manifest = BTreeMap::from([(50, (b'A', b'C')), (51, (b'A', b'C'))]);
        let outputs = [(1, v(51)), (0, v(50))];
        let merged = merge_snp_regions(&r, &outputs, &manifest).unwrap();
        let rows: Vec<_> = merged.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(rows[0].starts_with("c\t50\t"));
        assert!(rows[1].starts_with("c\t51\t"));
        let mut extra = manifest.clone();
        extra.insert(90, (b'A', b'C'));
        assert!(merge_snp_regions(&r, &outputs, &extra).is_err());
        assert!(
            merge_snp_regions(
                &r,
                &[(0, v(50)), (1, v(51).replace("\nc\t", "\nother\t"))],
                &manifest
            )
            .is_err()
        );
    }
    #[test]
    fn multi_region_boundaries_duplicate_and_default_guards() {
        let r = [
            Region {
                start: 1,
                end: 50,
                padded_start: 1,
                padded_end: 100,
                active: true,
            },
            Region {
                start: 51,
                end: 100,
                padded_start: 1,
                padded_end: 100,
                active: true,
            },
        ];
        let two = |a, b| format!("{}{}\n", v(a), v(b).lines().last().unwrap());
        let m = BTreeMap::from([
            (25, (b'A', b'C')),
            (50, (b'A', b'C')),
            (51, (b'A', b'C')),
            (75, (b'A', b'C')),
        ]);
        let out = [(1, two(75, 51)), (0, two(50, 25))];
        assert!(merge_snp_regions(&r, &out, &m).is_err());
        let merged = merge_multi_snp_regions(&r, &out, &m).unwrap();
        let positions: Vec<_> = merged
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap())
            .collect();
        assert_eq!(positions, vec![25, 50, 51, 75]);
        for bad in [two(25, 25), two(25, 51)] {
            assert!(merge_multi_snp_regions(&r, &[(0, bad), (1, two(51, 75))], &m).is_err());
        }
        assert!(merge_multi_snp_regions(&r, &[(0, v(25)), (1, two(51, 75))], &m).is_err());
    }
}
