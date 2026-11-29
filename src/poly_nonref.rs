//! Internal nominal-label mapping only: no sequence, file or CLI contract.
use crate::poly_number_g;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Label {
    Ref,
    Alt(u8),
    NonRef,
}
fn validate(a: &[Label]) -> Result<(), &'static str> {
    if !(1..=4).contains(&a.len()) || a[0] != Label::Ref || a[1..].contains(&Label::Ref) {
        return Err("bounded REF-first labels required");
    }
    for (i, x) in a.iter().enumerate() {
        if matches!(x, Label::Alt(n) if !matches!(n, 1 | 2)) {
            return Err("unvalidated nominal ALT label");
        }
        if a[..i].contains(x) {
            return Err("duplicate label");
        }
    }
    Ok(())
}
/// Merge expansion: absent ordinary ALT uses source NON_REF. No normalization.
pub fn merge_map(source: &[Label], target: &[Label]) -> Result<Vec<usize>, &'static str> {
    validate(source)?;
    validate(target)?;
    let nr = source
        .iter()
        .position(|a| *a == Label::NonRef)
        .ok_or("missing NON_REF")?;
    Ok(target
        .iter()
        .map(|a| source.iter().position(|s| s == a).unwrap_or(nr))
        .collect())
}
/// Subsetting after merge is selection, never NON_REF fallback.
pub fn subset_map(source: &[Label], target: &[Label]) -> Result<Vec<usize>, &'static str> {
    validate(source)?;
    validate(target)?;
    target
        .iter()
        .map(|a| source.iter().position(|s| s == a).ok_or("not a subset"))
        .collect()
}
pub fn project(
    ploidy: usize,
    values: Option<&[u32]>,
    source: &[Label],
    target: &[Label],
    merge: bool,
) -> Result<Option<Vec<u32>>, &'static str> {
    if !matches!(ploidy, 2 | 4 | 6) {
        return Err("ploidy must be 2, 4 or 6");
    }
    let map = if merge {
        merge_map(source, target)?
    } else {
        subset_map(source, target)?
    };
    poly_number_g::project(ploidy, values, source.len(), &map)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn expansion_is_not_subsetting() {
        let s = [Label::Ref, Label::Alt(1), Label::NonRef];
        let t = [Label::Ref, Label::Alt(2), Label::Alt(1), Label::NonRef];
        assert_eq!(merge_map(&s, &t).unwrap(), vec![0, 2, 1, 2]);
        assert!(subset_map(&s, &t).is_err());
        assert_eq!(subset_map(&t, &t[..3]).unwrap(), vec![0, 1, 2]);
        for p in [2, 4, 6] {
            assert_eq!(project(p, None, &s, &t, true).unwrap(), None);
            assert!(project(p, Some(&[1, 2, 3]), &s, &t, true).is_err());
        }
    }
    #[test]
    fn expansion_and_true_subset_round_trip_in_all_supported_ploidies() {
        let source = [Label::Ref, Label::NonRef, Label::Alt(1)];
        let expanded = [Label::Ref, Label::Alt(2), Label::Alt(1), Label::NonRef];
        assert_eq!(merge_map(&source, &expanded).unwrap(), [0, 1, 2, 1]);
        assert_eq!(subset_map(&expanded, &source).unwrap(), [0, 3, 2]);
        for p in [2, 4, 6] {
            let n = poly_number_g::cardinality(p, source.len()).unwrap();
            let original: Vec<u32> = (0..n as u32).map(|i| 7 + 13 * i).collect();
            let projected = project(p, Some(&original), &source, &expanded, true)
                .unwrap()
                .unwrap();
            assert_eq!(
                project(p, Some(&projected), &expanded, &source, false).unwrap(),
                Some(original)
            );
        }
        assert!(project(3, None, &source, &expanded, true).is_err());
    }
    #[test]
    fn strict_labels() {
        assert!(merge_map(&[Label::Ref, Label::Alt(1)], &[Label::Ref]).is_err());
        assert!(merge_map(&[Label::Ref, Label::NonRef, Label::NonRef], &[Label::Ref]).is_err());
        assert!(merge_map(&[Label::NonRef, Label::Ref], &[Label::Ref]).is_err());
        assert!(subset_map(&[], &[]).is_err());
    }
}
