//! Restricted counterpart of GATK 4.7.0.0 AbstractReadThreadingGraph tail recovery.
//! Apache-2.0 upstream provenance: see docs/DANGLING-TAIL-RECOVERY.md.
//! Unique reference kmers, nonbranching tails and ungapped SW alignment only.
use crate::read_threading::{ThreadEdge, ThreadGraph};
use std::collections::BTreeMap;
pub(crate) fn recover(g: &mut ThreadGraph, k: usize, prune: u32) -> Result<(), &'static str> {
    let reference: Vec<Vec<u8>> = g.reference_bases.windows(k).map(<[u8]>::to_vec).collect();
    let mut incoming: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
    let mut outgoing: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
    for (i, e) in g.edges.iter().enumerate() {
        incoming.entry(e.target.clone()).or_default().push(i);
        outgoing.entry(e.source.clone()).or_default().push(i);
    }
    let mut work = 0usize;
    let mut cells = 0usize;
    let tails: Vec<_> = g
        .vertices
        .iter()
        .filter(|v| *v != reference.last().unwrap() && !outgoing.contains_key(*v))
        .cloned()
        .collect();
    for tail in tails {
        let mut path = vec![tail];
        loop {
            let current = path.last().unwrap();
            work += 1;
            if work > 1_000_000 {
                return Err("tail traversal budget");
            }
            let ins = incoming.get(current).map(Vec::as_slice).unwrap_or(&[]);
            let outs = outgoing.get(current).map_or(0, Vec::len);
            if ins.len() != 1 || outs >= 2 {
                break;
            }
            if g.edges[ins[0]].multiplicity < prune {
                path.clear();
                break;
            }
            path.push(g.edges[ins[0]].source.clone());
            if path.len() > g.vertices.len() {
                return Err("tail cycle");
            }
        }
        if path.len() < 5 {
            continue;
        } // minDanglingBranchLength=4 plus LCA
        path.reverse();
        let Some(anchor) = reference.iter().position(|v| *v == path[0]) else {
            return Err("nonreference tail branch unsupported");
        };
        if anchor == 0 || outgoing.get(&path[0]).map_or(0, Vec::len) < 2 {
            continue;
        }
        let refpath = &reference[anchor..];
        let refbases: Vec<_> = refpath.iter().map(|v| v[k - 1]).collect();
        let altbases: Vec<_> = path.iter().map(|v| v[k - 1]).collect();
        cells += refbases.len() * altbases.len();
        if cells > 2_000_000 {
            return Err("tail alignment cell budget");
        }
        let alignment = crate::haplotype_alignment::align_dangling(&refbases, &altbases)?;
        // Restrict to substitution-only alignment; no guessed indel recovery.
        if alignment.cigar != [(altbases.len(), 'M')] {
            return Err("gapped dangling tail alignment unsupported");
        }
        let suffix = altbases
            .iter()
            .zip(&refbases)
            .rev()
            .take_while(|(a, b)| a == b)
            .count();
        if suffix == 0 {
            continue;
        }
        let alt_index = (altbases.len() - suffix).saturating_sub(1);
        let ref_index = altbases.len() - suffix;
        if ref_index == 0 || ref_index >= refpath.len() {
            continue;
        }
        let edge = ThreadEdge {
            source: path[alt_index].clone(),
            target: refpath[ref_index].clone(),
            multiplicity: 1,
            reference: false,
        };
        if !g
            .edges
            .iter()
            .any(|e| e.source == edge.source && e.target == edge.target)
        {
            let id = g.edges.len();
            incoming.entry(edge.target.clone()).or_default().push(id);
            outgoing.entry(edge.source.clone()).or_default().push(id);
            g.edges.push(edge);
        }
    }
    g.edges
        .sort_by(|a, b| (&a.source, &a.target).cmp(&(&b.source, &b.target)));
    Ok(())
}
