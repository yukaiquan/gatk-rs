//! Bounded, unique-kmer, single-sample unpruned sequence threading.
//! Input sequences must already be selected/quality-trimmed; not a caller.
use std::collections::{BTreeMap, BTreeSet, VecDeque};
#[derive(Debug)]
pub struct ThreadEdge {
    pub source: Vec<u8>,
    pub target: Vec<u8>,
    pub multiplicity: u32,
    pub reference: bool,
}
#[derive(Debug)]
pub struct ThreadGraph {
    pub vertices: Vec<Vec<u8>>,
    pub edges: Vec<ThreadEdge>,
    pub reference_bases: Vec<u8>,
}
struct Builder {
    kmers: Vec<Vec<u8>>,
    index: BTreeMap<Vec<u8>, usize>,
    outgoing: Vec<BTreeMap<usize, (u32, bool)>>,
    incoming: Vec<BTreeSet<usize>>,
}
impl Builder {
    fn vertex(&mut self, kmer: &[u8]) -> usize {
        if let Some(&id) = self.index.get(kmer) {
            return id;
        }
        let id = self.kmers.len();
        self.kmers.push(kmer.to_vec());
        self.index.insert(kmer.to_vec(), id);
        self.outgoing.push(BTreeMap::new());
        self.incoming.push(BTreeSet::new());
        id
    }
    fn backwards(&mut self, start: usize, k: usize) {
        let mut current = start;
        for offset in (0..k - 1).rev() {
            if self.incoming[current].len() != 1 {
                break;
            }
            let prev = *self.incoming[current].first().unwrap();
            if self.kmers[prev][k - 1] != self.kmers[start][offset] {
                break;
            }
            self.outgoing[prev].get_mut(&current).unwrap().0 += 1;
            current = prev;
        }
    }
    fn acyclic(&self) -> bool {
        let mut degree: Vec<_> = self.incoming.iter().map(BTreeSet::len).collect();
        let mut ready: VecDeque<_> = degree
            .iter()
            .enumerate()
            .filter_map(|(i, &n)| (n == 0).then_some(i))
            .collect();
        let mut visited = 0;
        while let Some(v) = ready.pop_front() {
            visited += 1;
            for &to in self.outgoing[v].keys() {
                degree[to] -= 1;
                if degree[to] == 0 {
                    ready.push_back(to);
                }
            }
        }
        visited == degree.len()
    }
}
/// Matches ReadThreadingGraph.addSequence reference-first, count=1, one anonymous
/// sample, default starting policy/backward counts. Rejects nonunique kmers,
/// internal reference-source reuse and cycles, rather than duplicating vertices.
pub fn thread_sequences(
    k: usize,
    reference: &[u8],
    reads: &[Vec<u8>],
) -> Result<ThreadGraph, &'static str> {
    if !(2..=31).contains(&k)
        || reference.len() <= k
        || reference.len() > 4096
        || reads.len() > 1000
    {
        return Err("require k 2..31, k < reference length <=4096, reads <=1000");
    }
    let mut total = 0usize;
    for sequence in std::iter::once(reference).chain(reads.iter().map(Vec::as_slice)) {
        total = total.saturating_add(sequence.len());
        if sequence.len() > 4096 || total > 100000 || sequence.iter().any(|b| !b"ACGT".contains(b))
        {
            return Err("ACGT only; sequence <=4096 and total bases <=100000");
        }
        let mut seen = BTreeSet::new();
        if sequence.len() >= k {
            for window in sequence.windows(k) {
                if !seen.insert(window) {
                    return Err("repeated kmer within a sequence unsupported");
                }
            }
        }
    }
    let source = &reference[..k];
    for read in reads {
        if read.len() > k && read.windows(k).skip(1).any(|w| w == source) {
            return Err("internal reference-source reuse unsupported");
        }
    }
    let mut b = Builder {
        kmers: vec![],
        index: BTreeMap::new(),
        outgoing: vec![],
        incoming: vec![],
    };
    let mut ref_path = vec![];
    for (i, sequence) in std::iter::once(reference)
        .chain(reads.iter().map(Vec::as_slice))
        .enumerate()
    {
        // Original findStart uses strict i < length-k for nonreference reads.
        if sequence.len() <= k {
            continue;
        }
        let is_ref = i == 0;
        let mut current = b.vertex(&sequence[..k]);
        b.backwards(current, k);
        if is_ref {
            ref_path.push(current);
        }
        for window in sequence.windows(k).skip(1) {
            let next = b.vertex(window);
            let edge = b.outgoing[current].entry(next).or_insert((0, is_ref));
            edge.0 += 1;
            b.incoming[next].insert(current);
            current = next;
            if is_ref {
                ref_path.push(current);
            }
        }
    }
    if !b.acyclic() {
        return Err("cyclic graph unsupported");
    }
    // Recover by reference edge traversal, independently of the supplied string.
    let mut current = ref_path[0];
    let sink = *ref_path.last().unwrap();
    let mut recovered = b.kmers[current].clone();
    while current != sink {
        let mut next = b.outgoing[current]
            .iter()
            .filter(|(_, e)| e.1)
            .map(|(&v, _)| v);
        let v = next.next().ok_or("missing reference edge")?;
        if next.next().is_some() {
            return Err("ambiguous reference path");
        }
        recovered.push(b.kmers[v][k - 1]);
        current = v;
    }
    if recovered != reference {
        return Err("reference recovery mismatch");
    }
    let mut edges = Vec::new();
    for (from, out) in b.outgoing.iter().enumerate() {
        for (&to, &(multiplicity, reference)) in out {
            edges.push(ThreadEdge {
                source: b.kmers[from].clone(),
                target: b.kmers[to].clone(),
                multiplicity,
                reference,
            });
        }
    }
    edges.sort_by(|a, b| (&a.source, &a.target).cmp(&(&b.source, &b.target)));
    b.kmers.sort();
    Ok(ThreadGraph {
        vertices: b.kmers,
        edges,
        reference_bases: recovered,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn backward_counts_and_exact_k_read_skip() {
        let g = thread_sequences(3, b"ACGTAC", &[b"GTA".to_vec(), b"GTAC".to_vec()]).unwrap();
        assert_eq!(g.reference_bases, b"ACGTAC");
        assert!(g.edges.iter().all(|e| e.multiplicity == 2 && e.reference));
        assert_eq!(g.vertices.len(), 4);
    }
    #[test]
    fn repeated_source_and_cycle_rejected() {
        assert!(thread_sequences(2, b"ACACA", &[]).is_err());
        assert!(thread_sequences(2, b"ACGT", &[b"TACG".to_vec()]).is_err());
        assert!(thread_sequences(2, b"AACG", &[b"CGTC".to_vec(), b"GTCG".to_vec()]).is_err());
        assert!(thread_sequences(3, b"ACNT", &[]).is_err());
    }
}
