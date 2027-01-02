//! Physical phasing: which calls lie on the same haplotypes.
use super::{Phase, VarRecord};
use std::collections::BTreeSet;

/// Haplotype sets of one call, for physical phasing.
pub(super) struct PhaseHaps {
    /// Haplotypes mapped to any output allele of the call.
    pub called: Vec<usize>,
    /// Haplotypes with an event here whose alternate allele reads like the call's one
    /// site-specific alternate allele (empty when the call has none or several). GATK
    /// doesn't look at the reference allele: a deletion of another length counts too.
    pub with_alt: Vec<usize>,
}

/// GATK `AssemblyBasedCallerUtils.phaseCalls`: connect calls whose alternate
/// alleles are always together, or always apart, on the called haplotypes.
pub(super) fn phase_calls(calls: &mut [VarRecord], haps: &[PhaseHaps]) {
    let called: BTreeSet<usize> = haps.iter().flat_map(|x| x.called.iter().copied()).collect();
    let with_alt: Vec<BTreeSet<usize>> = haps
        .iter()
        .map(|x| {
            let all = x.with_alt.iter().copied();
            all.filter(|h| called.contains(h)).collect()
        })
        .collect();
    let groups = phase_groups(&with_alt);
    let count = groups.iter().flatten().map(|m| m.0 + 1).max().unwrap_or(0);
    for g in 0..count {
        let members: Vec<(usize, bool)> = groups
            .iter()
            .enumerate()
            .filter_map(|(k, m)| m.filter(|m| m.0 == g).map(|m| (k, m.1)))
            .collect();
        // The first call of the group names it.
        let first = &calls[members[0].0];
        let ps = first.pos + 1;
        let pid = format!(
            "{ps}_{}_{}",
            String::from_utf8_lossy(&first.ref_allele),
            String::from_utf8_lossy(&first.alts[0])
        );
        for (k, second) in members {
            set_phase(&mut calls[k], second, &pid, ps);
        }
    }
}

/// The phase group of each call and whether its alternate allele is on the
/// second haplotype. `with_alt` holds the haplotypes with that allele.
fn phase_groups(with_alt: &[BTreeSet<usize>]) -> Vec<Option<(usize, bool)>> {
    let total = with_alt.iter().flatten().collect::<BTreeSet<_>>().len();
    let n = with_alt.len();
    let mut groups: Vec<Option<(usize, bool)>> = vec![None; n];
    let mut count = 0;
    for i in 0..n {
        let hc = &with_alt[i];
        if hc.is_empty() {
            continue;
        }
        let mut avail = hc.clone();
        for j in i + 1..n {
            let hp = &with_alt[j];
            if hp.is_empty() {
                continue;
            }
            let together =
                hc == hp || (hc.len() == total && avail.is_superset(hp)) || hp.len() == total;
            let apart = hc.len() + hp.len() == total && hc.is_disjoint(hp);
            if !together && !apart {
                continue;
            }
            match (groups[i], groups[j]) {
                // GATK gives up on the whole region.
                (None, Some(_)) => return vec![None; n],
                (None, None) => {
                    groups[i] = Some((count, true));
                    groups[j] = Some((count, together));
                    if together {
                        avail.retain(|h| hp.contains(h));
                    }
                    count += 1;
                }
                (Some((g, second)), None) => groups[j] = Some((g, second == together)),
                (Some(_), Some(_)) => {}
            }
        }
    }
    groups
}

fn set_phase(call: &mut VarRecord, second: bool, pid: &str, ps: i64) {
    // The phased alt sits at genotype index 1 for 0|1, 0 for 1|0;
    // a het genotype is reversed when that slot is not a
    // site-specific alternate allele.
    let alt = call.gt.get(usize::from(second)).copied();
    let is_site_alt =
        alt.is_some_and(|a| a != 0 && a <= call.alts.len() && call.alts[a - 1] != b"*");
    let het = call.gt.iter().any(|&a| a != call.gt[0]);
    if het && !is_site_alt {
        call.gt.reverse();
    }
    call.phase = Some(Phase {
        pgt: if second { "0|1" } else { "1|0" },
        pid: pid.to_owned(),
        ps,
    });
}
