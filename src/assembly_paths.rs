//! Fixed-threshold chain pruning and bounded complete DAG path extraction.
//! Single anonymous sample only; not adaptive pruning or a complete assembler.
use crate::read_threading::{ThreadGraph, thread_sequences};
use std::collections::{BTreeMap, VecDeque};
#[derive(Debug)]
pub struct CandidatePath {
    pub bases: Vec<u8>,
    pub score: f64,
}
#[derive(Debug)]
pub struct AssemblyPaths {
    pub graph: ThreadGraph,
    pub candidates: Vec<CandidatePath>,
}
struct Indexed {
    outgoing: Vec<Vec<(usize, usize)>>,
    incoming: Vec<usize>,
    order: Vec<usize>,
}
fn index(g: &ThreadGraph) -> Result<Indexed, &'static str> {
    let ids: BTreeMap<_, _> = g
        .vertices
        .iter()
        .enumerate()
        .map(|(i, v)| (v.as_slice(), i))
        .collect();
    let mut outgoing = vec![vec![]; g.vertices.len()];
    let mut incoming = vec![0; g.vertices.len()];
    for (i, e) in g.edges.iter().enumerate() {
        let a = ids[e.source.as_slice()];
        let b = ids[e.target.as_slice()];
        outgoing[a].push((b, i));
        incoming[b] += 1;
    }
    let mut degree = incoming.clone();
    let mut ready: VecDeque<_> = degree
        .iter()
        .enumerate()
        .filter_map(|(i, &n)| (n == 0).then_some(i))
        .collect();
    let mut order = vec![];
    while let Some(v) = ready.pop_front() {
        order.push(v);
        for &(to, _) in &outgoing[v] {
            degree[to] -= 1;
            if degree[to] == 0 {
                ready.push_back(to);
            }
        }
    }
    if order.len() != g.vertices.len() {
        return Err("cyclic graph unsupported");
    }
    Ok(Indexed {
        outgoing,
        incoming,
        order,
    })
}
/// Threads the bounded unique-kmer domain, removes whole chains only when ALL
/// edges are non-reference and below threshold, then returns every reference
/// source-to-sink path. At most 256 paths; over-budget graphs fail, never truncate.
pub fn prune_and_extract(
    k: usize,
    reference: &[u8],
    reads: &[Vec<u8>],
    threshold: u32,
) -> Result<AssemblyPaths, &'static str> {
    extract(k, reference, reads, threshold, false)
}
/// Diagnostic-only, unique-kmer nonbranching tail recovery. Other entrypoints
/// deliberately retain their previous assembly behavior.
pub fn prune_recover_tails_and_extract(
    k: usize,
    reference: &[u8],
    reads: &[Vec<u8>],
    threshold: u32,
) -> Result<AssemblyPaths, &'static str> {
    if threshold != 0 {
        return Err("tail diagnostic requires zero pruning threshold");
    }
    extract(k, reference, reads, threshold, true)
}
fn extract(
    k: usize,
    reference: &[u8],
    reads: &[Vec<u8>],
    threshold: u32,
    recover: bool,
) -> Result<AssemblyPaths, &'static str> {
    if threshold > 1_000_000 {
        return Err("pruning threshold must be <=1000000");
    }
    let mut graph = thread_sequences(k, reference, reads)?;
    let indexed = index(&graph)?;
    let mut remove = vec![false; graph.edges.len()];
    for v in 0..graph.vertices.len() {
        if indexed.incoming[v] == 1 && indexed.outgoing[v].len() == 1 {
            continue;
        }
        for &(mut target, first) in &indexed.outgoing[v] {
            let mut chain = vec![first];
            while indexed.incoming[target] == 1 && indexed.outgoing[target].len() == 1 {
                let (next, e) = indexed.outgoing[target][0];
                chain.push(e);
                target = next;
            }
            if chain
                .iter()
                .all(|&i| !graph.edges[i].reference && graph.edges[i].multiplicity < threshold)
            {
                for i in chain {
                    remove[i] = true;
                }
            }
        }
    }
    graph.edges = graph
        .edges
        .into_iter()
        .enumerate()
        .filter_map(|(i, e)| (!remove[i]).then_some(e))
        .collect();
    if recover {
        crate::dangling_tail::recover(&mut graph, k, threshold)?;
    }
    let retained: std::collections::BTreeSet<_> = graph
        .edges
        .iter()
        .flat_map(|e| [e.source.clone(), e.target.clone()])
        .collect();
    graph.vertices.retain(|v| retained.contains(v));
    let indexed = index(&graph)?;
    let source = graph
        .vertices
        .binary_search(&reference[..k].to_vec())
        .map_err(|_| "reference source lost")?;
    let sink = graph
        .vertices
        .binary_search(&reference[reference.len() - k..].to_vec())
        .map_err(|_| "reference sink lost")?;
    let mut counts = vec![0usize; graph.vertices.len()];
    counts[sink] = 1;
    for &v in indexed.order.iter().rev() {
        if v != sink {
            counts[v] = indexed.outgoing[v]
                .iter()
                .fold(0, |sum, (to, _)| (sum + counts[*to]).min(257));
        }
    }
    if counts[source] == 0 || counts[source] > 256 {
        return Err("require 1..256 reference-endpoint paths");
    }
    let totals: Vec<u32> = indexed
        .outgoing
        .iter()
        .map(|es| es.iter().map(|(_, i)| graph.edges[*i].multiplicity).sum())
        .collect();
    // Iterative DFS keeps one sequence and frame stack, avoiding recursive depth
    // and cloning every prefix. Edges to dead ends still enter score denominators.
    let mut frames = vec![(source, 0usize, 0.0f64)];
    let mut bases = graph.vertices[source].clone();
    let mut candidates = vec![];
    let mut work = 0usize;
    let mut output_bases = 0usize;
    while let Some(&(v, next, score)) = frames.last() {
        work += 1;
        if work > 1_000_000 {
            return Err("path traversal work budget");
        }
        if v == sink {
            output_bases += bases.len();
            if output_bases > 2_000_000 {
                return Err("candidate base budget");
            }
            candidates.push(CandidatePath {
                bases: bases.clone(),
                score,
            });
            frames.pop();
            bases.pop();
            continue;
        }
        if next == indexed.outgoing[v].len() {
            frames.pop();
            bases.pop();
            continue;
        }
        frames.last_mut().unwrap().1 += 1;
        let (to, e) = indexed.outgoing[v][next];
        if counts[to] == 0 {
            continue;
        }
        if bases.len() >= 10000 {
            return Err("candidate length budget");
        }
        let score =
            score + (f64::from(graph.edges[e].multiplicity).log10() - f64::from(totals[v]).log10());
        bases.push(graph.vertices[to][k - 1]);
        frames.push((to, 0, score));
    }
    candidates.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| b.bases.cmp(&a.bases))
    });
    if !candidates.iter().any(|c| c.bases == reference) {
        return Err("reference candidate lost");
    }
    Ok(AssemblyPaths { graph, candidates })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reference_survives_large_threshold() {
        let r = prune_and_extract(3, b"ACGTAC", &[], 1000000).unwrap();
        assert_eq!(r.candidates.len(), 1);
        assert_eq!(r.candidates[0].bases, b"ACGTAC");
        assert_eq!(r.candidates[0].score, 0.0);
    }
    #[test]
    fn disconnected_chain_pruned() {
        let r = prune_and_extract(3, b"AACGT", &[b"TTGC".to_vec()], 2).unwrap();
        assert!(r.graph.vertices.iter().all(|v| v != b"TTG"));
        assert_eq!(r.candidates.len(), 1);
        assert!(prune_and_extract(3, b"AACGT", &[], 1000001).is_err());
    }
}

/// Diagnostic only: locate the first within-sequence repeat in the same traversal
/// order as threading. No sequence bytes or read identities escape in the result.
pub(crate) fn repeated_kmer_location(
    k: usize,
    reference: &[u8],
    reads: &[Vec<u8>],
) -> Option<(usize, usize, usize)> {
    if k == 0 {
        return None;
    }
    for (sequence, bases) in std::iter::once(reference)
        .chain(reads.iter().map(Vec::as_slice))
        .enumerate()
    {
        let mut seen = BTreeMap::new();
        for (offset, word) in bases.windows(k).enumerate() {
            if let Some(first) = seen.insert(word, offset) {
                return Some((sequence, first, offset));
            }
        }
    }
    None
}
#[cfg(test)]
mod repeat_location_tests {
    use super::*;
    #[test]
    fn reference_first_then_read_offsets_without_changing_rejection() {
        assert_eq!(repeated_kmer_location(3, b"ACGTACG", &[]), Some((0, 0, 4)));
        assert_eq!(
            repeated_kmer_location(3, b"AACGT", &[b"TTTT".to_vec()]),
            Some((1, 0, 1))
        );
        assert_eq!(repeated_kmer_location(3, b"AACGT", &[]), None);
        assert_eq!(repeated_kmer_location(0, b"AACGT", &[]), None);
        assert!(prune_and_extract(3, b"ACGTACG", &[], 0).is_err());
    }
}
