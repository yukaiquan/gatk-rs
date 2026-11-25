//! Numerical-only 2/4/6-ploidy Number=G recoding; no caller/CLI admission.
//! Canonical rank follows pinned GATK GenotypeIndexCalculator.
use crate::number_g;
pub const MAX_GENOTYPES: usize = 100_000;
fn shape(ploidy: usize, alleles: usize) -> Result<(), &'static str> {
    if !matches!(ploidy, 2 | 4 | 6) || !(1..=64).contains(&alleles) {
        return Err("numerical ploidy/allele bounds");
    }
    Ok(())
}
fn choose(n: usize, k: usize) -> Result<usize, &'static str> {
    if n < k {
        return Ok(0);
    }
    let k = k.min(n - k);
    let mut result = 1u128;
    for i in 1..=k {
        result = result
            .checked_mul((n - k + i) as u128)
            .ok_or("combination overflow")?
            / i as u128;
    }
    usize::try_from(result).map_err(|_| "combination does not fit usize")
}
pub fn cardinality(ploidy: usize, alleles: usize) -> Result<usize, &'static str> {
    shape(ploidy, alleles)?;
    if ploidy == 2 {
        return number_g::cardinality(alleles);
    }
    choose(
        alleles
            .checked_add(ploidy - 1)
            .ok_or("cardinality overflow")?,
        ploidy,
    )
}
/// Accepts unsorted unphased allele indices, like the original index API.
pub fn index(alleles: &[usize], source_alleles: usize) -> Result<usize, &'static str> {
    shape(alleles.len(), source_alleles)?;
    if alleles.iter().any(|&a| a >= source_alleles) {
        return Err("allele index outside source");
    }
    if alleles.len() == 2 {
        return number_g::index(alleles[0], alleles[1]);
    }
    let mut sorted = [0; 6];
    sorted[..alleles.len()].copy_from_slice(alleles);
    sorted[..alleles.len()].sort_unstable();
    let mut rank = 0usize;
    for (i, &a) in sorted[..alleles.len()].iter().enumerate() {
        rank = rank
            .checked_add(choose(a.checked_add(i).ok_or("index overflow")?, i + 1)?)
            .ok_or("index overflow")?;
    }
    Ok(rank)
}
/// Inverse canonical rank, bounded numerical use only.
pub fn genotype(
    ploidy: usize,
    alleles: usize,
    mut rank: usize,
) -> Result<Vec<usize>, &'static str> {
    let count = cardinality(ploidy, alleles)?;
    if count > MAX_GENOTYPES || rank >= count {
        return Err("genotype rank outside budget");
    }
    let mut gt = vec![0; ploidy];
    let mut upper = alleles - 1;
    for k in (1..=ploidy).rev() {
        let a = (0..=upper)
            .rev()
            .find(|&a| choose(a + k - 1, k).is_ok_and(|v| v <= rank))
            .ok_or("invalid genotype rank")?;
        rank -= choose(a + k - 1, k)?;
        gt[k - 1] = a;
        upper = a;
    }
    Ok(gt)
}
/// Projects integers without normalization/inference. Maximum result storage 400 kB.
/// Both source and output cardinalities must be <=100,000, even when PL is absent.
pub fn project(
    ploidy: usize,
    values: Option<&[u32]>,
    source_alleles: usize,
    map: &[usize],
) -> Result<Option<Vec<u32>>, &'static str> {
    let old = cardinality(ploidy, source_alleles)?;
    let new = cardinality(ploidy, map.len())?;
    if old > MAX_GENOTYPES || new > MAX_GENOTYPES {
        return Err("Number=G genotype budget exceeded");
    }
    if map[0] != 0 || map[1..].contains(&0) || map.iter().any(|&x| x >= source_alleles) {
        return Err("invalid REF-preserving map");
    }
    if let Some(v) = values
        && v.len() != old
    {
        return Err("PL cardinality mismatch");
    }
    if ploidy == 2 {
        return number_g::project(values, source_alleles, map);
    }
    let Some(values) = values else {
        return Ok(None);
    };
    let mut result = Vec::new();
    result
        .try_reserve_exact(new)
        .map_err(|_| "projection allocation failed")?;
    fn visit(
        pos: usize,
        limit: usize,
        gt: &mut [usize],
        map: &[usize],
        source: usize,
        values: &[u32],
        out: &mut Vec<u32>,
    ) -> Result<(), &'static str> {
        for a in 0..limit {
            gt[pos] = map[a];
            if pos == 0 {
                out.push(values[index(gt, source)?]);
            } else {
                visit(pos - 1, a + 1, gt, map, source, values, out)?;
            }
        }
        Ok(())
    }
    let mut gt = [0; 6];
    visit(
        ploidy - 1,
        map.len(),
        &mut gt[..ploidy],
        map,
        source_alleles,
        values,
        &mut result,
    )?;
    Ok(Some(result))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn counts_and_order() {
        assert_eq!(
            [
                cardinality(2, 3).unwrap(),
                cardinality(4, 3).unwrap(),
                cardinality(6, 3).unwrap()
            ],
            [6, 15, 28]
        );
        for p in [2, 4, 6] {
            let n = cardinality(p, 4).unwrap();
            let v: Vec<_> = (0..n as u32).collect();
            assert_eq!(project(p, Some(&v), 4, &[0, 1, 2, 3]).unwrap(), Some(v));
            assert_eq!(index(&vec![3; p], 4).unwrap(), n - 1);
        }
    }
    #[test]
    fn absence_lengths_ref_and_budget() {
        for p in [2, 4, 6] {
            assert_eq!(project(p, None, 3, &[0, 2]).unwrap(), None);
            assert!(project(p, Some(&[0; 3]), 3, &[0, 2]).is_err());
            assert!(project(p, None, 3, &[1, 0]).is_err());
            assert!(project(p, None, 3, &[0, 0]).is_err());
            assert!(project(p, None, 3, &[0, 3]).is_err());
        }
        assert!(project(6, None, 64, &[0]).is_err());
        assert!(project(6, None, 2, &vec![1; 64]).is_err());
        assert!(cardinality(usize::MAX, usize::MAX).is_err());
        assert!(index(&[usize::MAX; 6], 64).is_err());
        assert!(project(4, None, 3, &[]).is_err());
        assert!(choose(usize::MAX, 6).is_err());
    }
    #[test]
    fn inverse_rank_bounds() {
        for p in [4, 6] {
            let n = cardinality(p, 4).unwrap();
            for rank in 0..n {
                let gt = genotype(p, 4, rank).unwrap();
                assert_eq!(index(&gt, 4).unwrap(), rank);
            }
            assert!(genotype(p, 4, n).is_err());
        }
        assert!(genotype(usize::MAX, 4, 0).is_err());
        assert!(genotype(6, 64, 0).is_err());
    }
    #[test]
    fn budget_boundary() {
        let a = (1..=64)
            .filter(|&a| cardinality(6, a).unwrap() <= MAX_GENOTYPES)
            .last()
            .unwrap();
        let v = vec![7; cardinality(6, a).unwrap()];
        assert_eq!(project(6, Some(&v), a, &[0]).unwrap(), Some(vec![7]));
        assert!(project(6, None, a + 1, &[0]).is_err());
    }
}
