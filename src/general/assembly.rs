//! Local de Bruijn (read-threading) assembly of an active region.
//!
//! Modelled on GATK's ReadThreadingAssembler: the reference is threaded first,
//! then each read segment of usable bases (not N, quality >= 10). Kmers that
//! occur more than once within any single sequence are never merged. Kmer
//! sizes 10 and 25 are tried; if both fail (cycles, non-unique reference
//! kmers or a low-complexity graph) the size grows by 10, up to six times.
//! Chains whose edges all have multiplicity below the prune factor and carry
//! no reference edge are removed. Haplotypes are the best-scoring paths from
//! the reference source to the reference sink, up to 128 for each kmer size
//! that succeeds; as in GATK the union over kmer sizes is not cut back, so a
//! dense region can carry more than 128 haplotypes.
use super::jmath;
use std::collections::{BinaryHeap, HashMap, HashSet};

#[derive(Clone, Copy)]
pub struct Params {
    pub kmer_sizes: [usize; 2],
    pub max_attempts: usize,
    pub prune_factor: u32,
    pub min_base_quality: u8,
    pub max_haplotypes: usize,
}
impl Default for Params {
    fn default() -> Self {
        Self {
            kmer_sizes: [10, 25],
            max_attempts: 6,
            prune_factor: 2,
            min_base_quality: 10,
            max_haplotypes: 128,
        }
    }
}

struct Edge {
    from: usize,
    to: usize,
    mult: u32,
    is_ref: bool,
    alive: bool,
}

struct Graph {
    k: usize,
    kmers: Vec<Vec<u8>>,
    out: Vec<Vec<usize>>,
    inn: Vec<Vec<usize>>,
    edges: Vec<Edge>,
    unique: HashMap<Vec<u8>, usize>,
    non_unique: HashSet<Vec<u8>>,
}

impl Graph {
    fn create_vertex(&mut self, kmer: &[u8]) -> usize {
        let v = self.kmers.len();
        self.kmers.push(kmer.to_vec());
        self.out.push(Vec::new());
        self.inn.push(Vec::new());
        if !self.non_unique.contains(kmer) {
            self.unique.insert(kmer.to_vec(), v);
        }
        v
    }
    fn add_edge(&mut self, from: usize, to: usize, is_ref: bool, mult: u32) {
        let e = self.edges.len();
        self.edges.push(Edge {
            from,
            to,
            mult,
            is_ref,
            alive: true,
        });
        self.out[from].push(e);
        self.inn[to].push(e);
    }
    fn extend(&mut self, prev: usize, seq: &[u8], start: usize, is_ref: bool) -> Result<usize, ()> {
        let next_base = seq[start + self.k - 1];
        for &e in &self.out[prev] {
            let t = self.edges[e].to;
            if *self.kmers[t].last().unwrap() == next_base {
                self.edges[e].mult += 1;
                return Ok(t);
            }
        }
        let kmer = &seq[start..start + self.k];
        let merge = if self.non_unique.contains(kmer) {
            None
        } else {
            self.unique.get(kmer).copied()
        };
        if is_ref && merge.is_some() {
            return Err(());
        }
        let next = match merge {
            Some(v) => v,
            None => self.create_vertex(kmer),
        };
        self.add_edge(prev, next, is_ref, 1);
        Ok(next)
    }
    fn has_cycle(&self) -> bool {
        // Iterative three-colour DFS.
        let n = self.kmers.len();
        let mut colour = vec![0u8; n];
        for s in 0..n {
            if colour[s] != 0 {
                continue;
            }
            let mut stack: Vec<(usize, usize)> = vec![(s, 0)];
            colour[s] = 1;
            while let Some(&mut (v, ref mut i)) = stack.last_mut() {
                if *i < self.out[v].len() {
                    let e = self.out[v][*i];
                    *i += 1;
                    if !self.edges[e].alive {
                        continue;
                    }
                    let t = self.edges[e].to;
                    match colour[t] {
                        0 => {
                            colour[t] = 1;
                            stack.push((t, 0));
                        }
                        1 => return true,
                        _ => {}
                    }
                } else {
                    colour[v] = 2;
                    stack.pop();
                }
            }
        }
        false
    }
    fn alive_out(&self, v: usize) -> impl Iterator<Item = usize> + '_ {
        self.out[v].iter().copied().filter(|&e| self.edges[e].alive)
    }
    fn alive_in(&self, v: usize) -> impl Iterator<Item = usize> + '_ {
        self.inn[v].iter().copied().filter(|&e| self.edges[e].alive)
    }
    /// Remove linear chains that carry no reference edge and whose every edge
    /// has multiplicity below `factor`.
    fn prune_chains(&mut self, factor: u32) {
        let n = self.kmers.len();
        let internal =
            |g: &Graph, v: usize| g.alive_in(v).count() == 1 && g.alive_out(v).count() == 1;
        let mut to_remove = Vec::new();
        let mut seen_edges = vec![false; self.edges.len()];
        for v in 0..n {
            if internal(self, v) {
                continue;
            }
            let outs: Vec<usize> = self.alive_out(v).collect();
            for e0 in outs {
                if seen_edges[e0] {
                    continue;
                }
                let mut chain = vec![e0];
                seen_edges[e0] = true;
                let mut t = self.edges[e0].to;
                while internal(self, t) && t != v {
                    let e = self.alive_out(t).next().unwrap();
                    if seen_edges[e] {
                        break;
                    }
                    seen_edges[e] = true;
                    chain.push(e);
                    t = self.edges[e].to;
                }
                if chain
                    .iter()
                    .all(|&e| !self.edges[e].is_ref && self.edges[e].mult < factor)
                {
                    to_remove.extend(chain);
                }
            }
        }
        // Isolated cycles of internal vertices are left alone (graphs with cycles
        // are rejected before pruning).
        for e in to_remove {
            self.edges[e].alive = false;
        }
    }
}

fn non_unique_kmers(seq: &[u8], k: usize, into: &mut HashSet<Vec<u8>>) -> bool {
    let mut seen: HashSet<&[u8]> = HashSet::new();
    let mut any = false;
    if seq.len() < k {
        return false;
    }
    for i in 0..=seq.len() - k {
        let kmer = &seq[i..i + k];
        if !seen.insert(kmer) {
            into.insert(kmer.to_vec());
            any = true;
        }
    }
    any
}

/// Read segments of usable bases at least `k` long.
fn segments<'a>(bases: &'a [u8], quals: &[u8], min_q: u8, k: usize) -> Vec<&'a [u8]> {
    let mut out = Vec::new();
    let mut start: Option<usize> = None;
    for i in 0..=bases.len() {
        let good = i < bases.len() && bases[i] != b'N' && quals[i] >= min_q;
        if good {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(s) = start.take()
            && i - s >= k
        {
            out.push(&bases[s..i]);
        }
    }
    out
}

/// Outcome of one kmer size: None on failure; Some(haplotypes) otherwise.
fn assemble_k(
    reference: &[u8],
    reads: &[(&[u8], &[u8])],
    k: usize,
    p: &Params,
) -> Option<Vec<Vec<u8>>> {
    if reference.len() < k + 1 {
        return None;
    }
    let mut ref_nu = HashSet::new();
    if non_unique_kmers(reference, k, &mut ref_nu) {
        return None;
    }
    let segs: Vec<&[u8]> = reads
        .iter()
        .flat_map(|(b, q)| segments(b, q, p.min_base_quality, k))
        .collect();
    let mut non_unique = HashSet::new();
    for s in &segs {
        non_unique_kmers(s, k, &mut non_unique);
    }
    let mut g = Graph {
        k,
        kmers: Vec::new(),
        out: Vec::new(),
        inn: Vec::new(),
        edges: Vec::new(),
        unique: HashMap::new(),
        non_unique,
    };
    // Reference.
    let source = g.create_vertex(&reference[..k]);
    let mut prev = source;
    for i in 1..=reference.len() - k {
        prev = g.extend(prev, reference, i, true).ok()?;
    }
    let sink = prev;
    // Reads.
    for s in &segs {
        let Some(start) = (0..=s.len() - k).find(|&i| !g.non_unique.contains(&s[i..i + k])) else {
            continue;
        };
        let kmer = &s[start..start + k];
        let mut v = match g.unique.get(kmer) {
            Some(&v) => v,
            None => g.create_vertex(kmer),
        };
        for i in start + 1..=s.len() - k {
            v = g.extend(v, s, i, false).ok()?;
        }
    }
    if g.has_cycle() {
        return None;
    }
    if g.non_unique.len() * 4 > g.unique.len() {
        return None;
    }
    g.prune_chains(p.prune_factor);
    Some(best_paths(&g, source, sink, p.max_haplotypes))
}

#[derive(PartialEq)]
struct Cand {
    score: f64,
    node: usize,
}
impl Eq for Cand {}
impl PartialOrd for Cand {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Cand {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        self.score
            .partial_cmp(&o.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| o.node.cmp(&self.node))
    }
}

fn best_paths(g: &Graph, source: usize, sink: usize, max: usize) -> Vec<Vec<u8>> {
    // Vertices that can reach the sink.
    let n = g.kmers.len();
    let mut reach = vec![false; n];
    reach[sink] = true;
    let mut stack = vec![sink];
    while let Some(v) = stack.pop() {
        for e in g.alive_in(v) {
            let f = g.edges[e].from;
            if !reach[f] {
                reach[f] = true;
                stack.push(f);
            }
        }
    }
    if !reach[source] {
        return Vec::new();
    }
    // Edge log-scores relative to the total outgoing multiplicity of usable edges.
    let score = |e: usize| -> f64 {
        let from = g.edges[e].from;
        let total: u32 = g
            .alive_out(from)
            .filter(|&x| reach[g.edges[x].to])
            .map(|x| g.edges[x].mult)
            .sum();
        jmath::log10(f64::from(g.edges[e].mult.max(1)) / f64::from(total.max(1)))
    };
    // Arena of partial paths: (vertex, parent).
    let mut arena: Vec<(usize, usize)> = vec![(source, usize::MAX)];
    let mut heap = BinaryHeap::new();
    heap.push(Cand {
        score: 0.0,
        node: 0,
    });
    let mut out = Vec::new();
    let mut pops = 0usize;
    while let Some(Cand { score: s, node }) = heap.pop() {
        pops += 1;
        if pops > 200_000 {
            break;
        }
        let v = arena[node].0;
        if v == sink {
            let mut path = Vec::new();
            let mut i = node;
            while i != usize::MAX {
                path.push(arena[i].0);
                i = arena[i].1;
            }
            path.reverse();
            let mut seq = g.kmers[path[0]].clone();
            for &u in &path[1..] {
                seq.push(*g.kmers[u].last().unwrap());
            }
            out.push(seq);
            if out.len() >= max {
                break;
            }
            continue;
        }
        for e in g.alive_out(v) {
            let t = g.edges[e].to;
            if !reach[t] {
                continue;
            }
            arena.push((t, node));
            heap.push(Cand {
                score: s + score(e),
                node: arena.len() - 1,
            });
        }
    }
    out
}

/// Assemble haplotypes for `reference` (the padded window). Returns unique
/// haplotype sequences; the reference is always first.
pub fn assemble(reference: &[u8], reads: &[(&[u8], &[u8])], p: &Params) -> Vec<Vec<u8>> {
    let mut results: Vec<Vec<Vec<u8>>> = Vec::new();
    for &k in &p.kmer_sizes {
        if let Some(h) = assemble_k(reference, reads, k, p) {
            results.push(h);
        }
    }
    if results.is_empty() {
        let mut k = *p.kmer_sizes.iter().max().unwrap();
        for _ in 0..p.max_attempts {
            k += 10;
            if let Some(h) = assemble_k(reference, reads, k, p) {
                results.push(h);
                break;
            }
        }
    }
    let mut seen = HashSet::new();
    let mut haps = vec![reference.to_vec()];
    seen.insert(reference.to_vec());
    for r in results {
        for h in r {
            if seen.insert(h.clone()) {
                haps.push(h);
            }
        }
    }
    haps
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn finds_snp_haplotype() {
        let reference: Vec<u8> =
            b"ACGTTGCATGCATCGATCGGATCCGATGCTAGCTAGGCTAGCATCGACTGACTAGCATCGATCGACGTAGCTAGCATGCATCGATGACG".to_vec();
        let mut alt = reference.clone();
        alt[45] = if alt[45] == b'A' { b'C' } else { b'A' };
        let q = vec![30u8; reference.len()];
        let mut reads: Vec<(&[u8], &[u8])> = Vec::new();
        for _ in 0..5 {
            reads.push((&alt[..], &q[..]));
            reads.push((&reference[..], &q[..]));
        }
        let haps = assemble(&reference, &reads, &Params::default());
        assert!(haps.contains(&alt));
        assert_eq!(haps[0], reference);
    }
}
