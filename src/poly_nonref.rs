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
/// Experimental arithmetic for exactly one remapped shape:
/// [REF, *, *, NON_REF] -> [REF, ordinary ALT, *, NON_REF].
///
/// The two stars correspond to distinct source alleles that were already
/// classified as spanning deletions. This routine does not classify alleles,
/// read records, or admit this shape through any command-line workflow.
/// Consumers must use one returned map for PL and AD, not independently
/// select the star with the largest depth.
pub fn duplicate_spanning_deletion_map(
    ploidy: usize,
    pl: Option<&[u32]>,
) -> Result<[usize; 4], &'static str> {
    const NON_REF: usize = 3;
    const JAVA_MAX_PL: u32 = i32::MAX as u32;
    let count = poly_number_g::cardinality(ploidy, 4)?;
    let Some(pl) = pl else {
        return Ok([0, NON_REF, 1, NON_REF]);
    };
    if pl.len() != count {
        return Err("PL cardinality mismatch");
    }
    if pl.iter().any(|&value| value > JAVA_MAX_PL) {
        return Err("PL exceeds signed Java integer range");
    }
    let mut copies = [0; 6];
    let mut best = JAVA_MAX_PL;
    let mut selected = NON_REF;
    for candidate in [1, 2] {
        copies[..ploidy].fill(candidate);
        let score = pl[poly_number_g::index(&copies[..ploidy], 4)?];
        if score < best {
            best = score;
            selected = candidate;
        }
    }
    Ok([0, NON_REF, selected, NON_REF])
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
    fn spanning_deletion_mapping_matches_broad_probe() {
        let ad = [30, 20, 2, 0];
        for (ploidy, count, first, second) in [(2, 10, 2, 5), (4, 35, 4, 14), (6, 84, 6, 27)] {
            let max = i32::MAX as u32;
            for (profile, first_pl, second_pl, selected) in [
                ("second_wins", 40, 0, 2),
                ("first_wins", 0, 40, 1),
                ("tie", 0, 0, 1),
                ("ad_only", 0, 0, 1),
                ("max_sentinel", max, max, 3),
            ] {
                let mut pl = vec![70; count];
                pl[first] = first_pl;
                pl[second] = second_pl;
                let pl = (profile != "ad_only").then_some(pl.as_slice());
                let map = duplicate_spanning_deletion_map(ploidy, pl).unwrap();
                assert_eq!(map, [0, 3, selected, 3]);
                let projected_ad = map.map(|i| ad[i]);
                assert_eq!(projected_ad, [30, 0, ad[selected], 0]);
                let projected = poly_number_g::project(ploidy, pl, 4, &map).unwrap();
                if let Some(ref projected) = projected {
                    let source_star = poly_number_g::index(&vec![selected; ploidy], 4).unwrap();
                    assert_eq!(projected[second], pl.unwrap()[source_star]);
                }
                let raw = projected.map_or_else(|| "null".into(), |v| format!("{v:?}"));
                println!("broad-span {ploidy} {profile} {map:?} {projected_ad:?} {raw}");
            }

            let mut a: Vec<_> = (70..).take(count).collect();
            let mut b = a.clone();
            let mut raw = a.clone();
            (a[first], a[second]) = (0, 40);
            (b[first], b[second]) = (40, 0);
            raw[1] = 0;
            (raw[first], raw[second]) = (max, max);
            let ad_b = [30, 21, 3, 0];
            for (profile, pl, ad, winner) in [
                ("AB_A", &a, ad, 1),
                ("AB_B", &b, ad_b, 2),
                ("BA_B", &b, ad_b, 2),
                ("BA_A", &a, ad, 1),
                ("discarded_zero", &raw, ad, 3),
            ] {
                let map = duplicate_spanning_deletion_map(ploidy, Some(pl)).unwrap();
                assert_eq!(map, [0, 3, winner, 3]);
                let projected_ad = map.map(|i| ad[i]);
                let projected = poly_number_g::project(ploidy, Some(pl), 4, &map)
                    .unwrap()
                    .unwrap();
                if profile == "discarded_zero" {
                    assert_eq!(projected.iter().copied().min(), Some(70));
                }
                println!("broad-span {ploidy} {profile} {map:?} {projected_ad:?} {projected:?}");
            }
        }
    }
    #[test]
    fn spanning_deletion_mapping_rejects_unverified_inputs() {
        assert!(duplicate_spanning_deletion_map(3, None).is_err());
        assert!(duplicate_spanning_deletion_map(6, Some(&[0; 83])).is_err());
        assert!(duplicate_spanning_deletion_map(2, Some(&[u32::MAX; 10])).is_err());
    }
    #[test]
    fn strict_labels() {
        assert!(merge_map(&[Label::Ref, Label::Alt(1)], &[Label::Ref]).is_err());
        assert!(merge_map(&[Label::Ref, Label::NonRef, Label::NonRef], &[Label::Ref]).is_err());
        assert!(merge_map(&[Label::NonRef, Label::Ref], &[Label::Ref]).is_err());
        assert!(subset_map(&[], &[]).is_err());
    }
}
