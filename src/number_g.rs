//! Checked diploid Number=G recoding. No allele inference or PL normalization.
//! Ordering follows pinned GATK GenotypeIndexCalculator.newToOldGenotypeMap(2,...).
//! REF must remain index zero. Repeated source indices explicitly encode NON_REF
//! expansion; absence is Option::None, never an invented all-zero likelihood.
pub fn cardinality(alleles: usize) -> Result<usize, &'static str> {
    if alleles == 0 {
        return Err("Number=G requires REF");
    }
    let next = alleles
        .checked_add(1)
        .ok_or("Number=G cardinality overflow")?;
    let (a, b) = if alleles.is_multiple_of(2) {
        (alleles / 2, next)
    } else {
        (alleles, next / 2)
    };
    a.checked_mul(b).ok_or("Number=G cardinality overflow")
}
pub fn index(a: usize, b: usize) -> Result<usize, &'static str> {
    let (lo, hi) = (a.min(b), a.max(b));
    let base = if hi == 0 { 0 } else { cardinality(hi)? };
    base.checked_add(lo).ok_or("Number=G index overflow")
}
/// Bounded numerical utility, not a change to any CLI allele limit.
pub fn project<T: Copy>(
    values: Option<&[T]>,
    source_alleles: usize,
    new_to_old: &[usize],
) -> Result<Option<Vec<T>>, &'static str> {
    const MAX_ALLELES: usize = 64;
    if !(1..=MAX_ALLELES).contains(&source_alleles)
        || !(1..=MAX_ALLELES).contains(&new_to_old.len())
    {
        return Err("Number=G allele budget exceeded");
    }
    if new_to_old[0] != 0
        || new_to_old[1..].contains(&0)
        || new_to_old.iter().any(|&i| i >= source_alleles)
    {
        return Err("Number=G invalid REF-preserving mapping");
    }
    let Some(values) = values else {
        return Ok(None);
    };
    if values.len() != cardinality(source_alleles)? {
        return Err("Number=G source cardinality mismatch");
    }
    let mut result = Vec::with_capacity(cardinality(new_to_old.len())?);
    for b in 0..new_to_old.len() {
        for a in 0..=b {
            result.push(values[index(new_to_old[a], new_to_old[b])?]);
        }
    }
    Ok(Some(result))
}
#[cfg(test)]
mod tests {
    use super::*;
    // Actual independent Broad 4.7.0.0 distinct-ALT BAM oracle, diploid.
    // Tests only: no caller/merger code consumes these expected values.
    #[test]
    fn distinct_alt_caller_likelihoods_follow_allele_order() {
        let caller = [581, 0, 581, 626, 626, 1253];
        let own_first = project(Some(&caller[..]), 3, &[0, 1, 2, 2])
            .unwrap()
            .unwrap();
        let own_second = project(Some(&caller[..]), 3, &[0, 2, 1, 2])
            .unwrap()
            .unwrap();
        assert_eq!(
            own_first,
            [581, 0, 581, 626, 626, 1253, 626, 626, 1253, 1253]
        );
        assert_eq!(
            own_second,
            [581, 626, 1253, 0, 626, 581, 626, 1253, 626, 1253]
        );
        assert_eq!(
            project(Some(&own_first[..]), 4, &[0, 1, 2])
                .unwrap()
                .unwrap(),
            [581, 0, 581, 626, 626, 1253]
        );
        assert_eq!(
            project(Some(&own_second[..]), 4, &[0, 1, 2])
                .unwrap()
                .unwrap(),
            [581, 626, 1253, 0, 626, 581]
        );
        assert!(project(Some(&caller[..]), 4, &[0, 1, 2]).is_err());
    }
    #[test]
    fn permutation_and_symbolic_expansion() {
        assert_eq!(
            project(Some(&[0, 1, 2, 3, 4, 5][..]), 3, &[0, 2, 1])
                .unwrap()
                .unwrap(),
            [0, 3, 5, 1, 4, 2]
        );
        assert_eq!(
            project(Some(&[0, 1, 2, 3, 4, 5][..]), 3, &[0, 1, 2, 2])
                .unwrap()
                .unwrap(),
            [0, 1, 2, 3, 4, 5, 3, 4, 5, 5]
        );
        assert_eq!(
            project(Some(&[0, 1, 2, 3, 4, 5][..]), 3, &[0])
                .unwrap()
                .unwrap(),
            [0]
        );
    }
    #[test]
    fn missing_is_not_symbolic_or_empty() {
        assert_eq!(project::<u32>(None, 3, &[0, 1]).unwrap(), None);
        assert_eq!(
            project(Some(&[0; 6][..]), 3, &[0, 1]).unwrap(),
            Some(vec![0; 3])
        );
        assert!(project(Some(&[0; 3][..]), 3, &[0, 1]).is_err());
        assert!(project(Some(&[0; 6][..]), 2, &[0, 1]).is_err());
        assert!(project::<u32>(Some(&[]), 3, &[0, 1]).is_err());
    }
    #[test]
    fn inverse_validation_detects_inconsistent_expansion() {
        for map in [[0, 1, 2, 2], [0, 2, 1, 2]] {
            let source = [0, 17, 93, 41, 82, 109];
            let expanded = project(Some(&source), 3, &map).unwrap().unwrap();
            let allele = if map[1] == 1 { 1 } else { 2 };
            let restored = project(Some(&expanded), 4, &[0, allele, 3])
                .unwrap()
                .unwrap();
            assert_eq!(restored, source);
            let mut corrupt = expanded.clone();
            corrupt[9] += 1;
            let back = project(Some(&corrupt), 4, &[0, allele, 3])
                .unwrap()
                .unwrap();
            assert_ne!(project(Some(&back), 3, &map).unwrap().unwrap(), corrupt);
        }
    }
    #[test]
    fn checked_bounds_even_with_missing_values() {
        for map in [&[][..], &[1, 0], &[0, 0], &[0, 3]] {
            assert!(project::<u32>(None, 3, map).is_err());
        }
        assert!(project::<u32>(None, 65, &[0]).is_err());
        assert!(cardinality(0).is_err());
        assert!(cardinality(usize::MAX).is_err());
        assert!(index(usize::MAX, 0).is_err());
        assert!(index(usize::MAX - 1, usize::MAX - 1).is_err());
        assert_eq!(index(2, 1).unwrap(), 4);
    }
}
