//! Port of GATK 4.7's ReadThreadingAssembler with the default HaplotypeCaller
//! settings: read-threading de Bruijn graphs for kmer sizes 10 and 25 (larger
//! sizes when both fail), low-weight chain pruning, dangling tail and head
//! recovery, conversion to a sequence graph, graph simplification and the
//! k-best path search. Graph containers keep JGraphT's insertion order
//! (vertices, edges, and each vertex's incoming and outgoing edge lists), so
//! traversals and tie-breaks visit elements in the same order as GATK.
//!
//! Modified translation of GATK 4.7.0.0, Copyright 2021 Broad Institute, Inc.,
//! under the Apache License 2.0; see NOTICE.
use super::jmath;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

/// A fast hasher for k-mer keys (the multiply-rotate hash of rustc's
/// FxHasher). These maps and sets are only looked up, never iterated, so
/// the hash cannot change any result.
#[derive(Default)]
struct KmerHasher(u64);

impl Hasher for KmerHasher {
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut add = |w: u64| self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(K);
        let (words, r) = bytes.as_chunks::<8>();
        for w in words {
            add(u64::from_le_bytes(*w));
        }
        if !r.is_empty() {
            let mut b = [0u8; 8];
            b[..r.len()].copy_from_slice(r);
            add(u64::from_le_bytes(b) ^ ((r.len() as u64) << 59));
        }
    }
    fn write_u128(&mut self, n: u128) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        self.0 = (self.0.rotate_left(5) ^ n as u64).wrapping_mul(K);
        self.0 = (self.0.rotate_left(5) ^ (n >> 64) as u64).wrapping_mul(K);
    }
    fn write_usize(&mut self, n: usize) {
        self.0 = (self.0.rotate_left(5) ^ n as u64).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

type KmerBuild = BuildHasherDefault<KmerHasher>;
/// Sets and maps of vertices and edges, which are only looked up too.
type Indices = HashSet<usize, KmerBuild>;
type ByIndex = HashMap<usize, usize, KmerBuild>;

/// A k-mer as a map key: up to 42 bases of A, C, G, T and N packed 3 bits a
/// base, else the bytes. A k-mer always maps to the same key, and two keys
/// are equal exactly when the k-mers are (all k-mers of one graph have the
/// same length).
#[derive(Clone, PartialEq, Eq, Hash)]
enum Kmer {
    Packed(u128),
    Bytes(Box<[u8]>),
}

/// Three bits for each of A, C, G, T and N; 0 for any other byte.
const CODE: [u8; 256] = {
    let mut t = [0; 256];
    t[b'A' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'G' as usize] = 3;
    t[b'T' as usize] = 4;
    t[b'N' as usize] = 5;
    t
};

fn kmer_key(kmer: &[u8]) -> Kmer {
    if kmer.len() > 42 {
        return Kmer::Bytes(kmer.into());
    }
    // Up to 21 bases fit in one word.
    let mut known = true;
    let mut pack = |bases: &[u8]| {
        bases.iter().fold(0u64, |x, &b| {
            let c = CODE[usize::from(b)];
            known &= c != 0;
            (x << 3) | u64::from(c)
        })
    };
    let (high, low) = kmer.split_at(kmer.len().saturating_sub(21));
    let x = (u128::from(pack(high)) << 63) | u128::from(pack(low));
    if known {
        Kmer::Packed(x)
    } else {
        Kmer::Bytes(kmer.into())
    }
}

use super::align::Cigar;
use super::few::Few;
use super::gsw::{self, Overhang};
use super::read::Op;

const KMER_SIZE_ITERATION_INCREASE: usize = 10;
const MAX_KMER_ITERATIONS_TO_ATTEMPT: usize = 6;
const MIN_HAPLOTYPE_REFERENCE_LENGTH: usize = 30;

/// The options of GATK's assembler, with its defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct AssemblyArgs {
    /// `--kmer-size`, in increasing order.
    pub kmer_sizes: Vec<usize>,
    /// `--dont-increase-kmer-sizes-for-cycles`.
    pub dont_increase_kmers: bool,
    /// `--allow-non-unique-kmers-in-ref`.
    pub allow_non_unique_ref: bool,
    /// `--min-pruning`.
    pub prune_factor: i32,
    /// `--min-dangling-branch-length`.
    pub min_dangling: usize,
    /// `--max-num-haplotypes-in-population`.
    pub max_paths: usize,
    /// `--num-pruning-samples`.
    pub pruning_samples: usize,
    /// `--min-base-quality-score`: bases below it are left out.
    pub min_bq: u8,
    /// `--smith-waterman-haplotype-to-reference-*`.
    pub hap_to_ref: gsw::SwParams,
    /// `--smith-waterman-dangling-end-*`.
    pub dangling_end: gsw::SwParams,
}

impl Default for AssemblyArgs {
    fn default() -> Self {
        Self {
            kmer_sizes: vec![10, 25],
            dont_increase_kmers: false,
            allow_non_unique_ref: false,
            prune_factor: 2,
            min_dangling: 4,
            max_paths: 128,
            pruning_samples: 1,
            min_bq: 10,
            hap_to_ref: gsw::HAP_TO_REF,
            dangling_end: gsw::STANDARD_NGS,
        }
    }
}
const MAX_CIGAR_COMPLEXITY: usize = 3;
const MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES: usize = 10;

#[derive(Clone, Debug)]
struct Edge {
    src: usize,
    tgt: usize,
    mult: i32,
    is_ref: bool,
    /// GATK `MultiSampleEdge.getPruningMultiplicity`: of the multiplicity it
    /// was made with and that of each sample, the `--num-pruning-samples`-th
    /// largest (or the smallest, when there are fewer).
    prune_q: i32,
    /// Multiplicity added in the current sample.
    cur: i32,
    /// The multiplicities kept so far: the one it was made with, and that of
    /// the first sample once it is flushed (`i32::MIN` before).
    made: i32,
    first: i32,
    alive: bool,
}

impl Edge {
    fn new(src: usize, tgt: usize, is_ref: bool, mult: i32) -> Self {
        Self {
            src,
            tgt,
            mult,
            is_ref,
            prune_q: mult,
            cur: mult,
            made: mult,
            first: i32::MIN,
            alive: true,
        }
    }
    fn inc(&mut self, n: i32) {
        self.mult += n;
        self.cur += n;
    }
    fn flush(&mut self, samples: usize) {
        if samples == 1 {
            self.prune_q = self.prune_q.max(self.cur);
        } else {
            let mut kept = [self.made, self.first, self.cur];
            let n = if self.first == i32::MIN {
                kept[1] = self.cur;
                self.first = self.cur;
                2
            } else {
                3
            };
            let kept = &mut kept[..n];
            kept.sort_unstable_by(|a, b| b.cmp(a));
            self.prune_q = kept[samples.min(n) - 1];
        }
        self.cur = 0;
    }
}

/// Bases of a vertex; k-mers of the usual sizes (10 and 25) are held in place.
type Bases = Few<u8, 32>;

#[derive(Clone, Debug)]
struct Vertex {
    seq: Bases,
    alive: bool,
    /// Edges, in the order they were added.
    out: Few<usize, 4>,
    inn: Few<usize, 4>,
}

/// Vertices split at their shared prefix and suffix, as a graph of its own.
struct Split {
    graph: Graph,
    /// The vertices of the prefix and of the suffix.
    first: usize,
    last: usize,
    /// What is left of each vertex in between.
    middles: Vec<usize>,
    /// Edges of the original graph that this one replaces.
    replaced: Vec<usize>,
}

/// JGraphT-style directed graph: no parallel edges, insertion-ordered sets.
#[derive(Clone, Default)]
struct Graph {
    v: Vec<Vertex>,
    e: Vec<Edge>,
    /// Vertices that are alive.
    n: usize,
}

impl Graph {
    fn with_capacity(n: usize) -> Self {
        Self {
            v: Vec::with_capacity(n),
            e: Vec::with_capacity(n),
            n: 0,
        }
    }
    fn add_vertex(&mut self, seq: &[u8]) -> usize {
        self.v.push(Vertex {
            seq: seq.into(),
            alive: true,
            out: Few::new(),
            inn: Few::new(),
        });
        self.n += 1;
        self.v.len() - 1
    }
    fn vertices(&self) -> Vec<usize> {
        let mut out = Vec::with_capacity(self.n);
        out.extend(self.alive());
        out
    }
    fn alive(&self) -> impl Iterator<Item = usize> {
        (0..self.v.len()).filter(|&i| self.v[i].alive)
    }
    fn n_vertices(&self) -> usize {
        self.n
    }
    fn edges(&self) -> Vec<usize> {
        (0..self.e.len()).filter(|&i| self.e[i].alive).collect()
    }
    fn get_edge(&self, s: usize, t: usize) -> Option<usize> {
        self.v[s].out.iter().copied().find(|&e| self.e[e].tgt == t)
    }
    /// JGraphT addEdge: refused when an edge s->t already exists.
    fn add_edge(&mut self, s: usize, t: usize, is_ref: bool, mult: i32) -> Option<usize> {
        self.add_edge_obj(Edge::new(s, t, is_ref, mult))
    }
    fn add_edge_obj(&mut self, mut e: Edge) -> Option<usize> {
        let (s, t) = (e.src, e.tgt);
        debug_assert!(self.v[s].alive && self.v[t].alive);
        if self.get_edge(s, t).is_some() {
            return None;
        }
        e.alive = true;
        self.e.push(e);
        let id = self.e.len() - 1;
        self.v[s].out.push(id);
        self.v[t].inn.push(id);
        Some(id)
    }
    fn remove_edge(&mut self, id: usize) {
        if !self.e[id].alive {
            return;
        }
        self.e[id].alive = false;
        let (s, t) = (self.e[id].src, self.e[id].tgt);
        self.v[s].out.retain(|&x| x != id);
        self.v[t].inn.retain(|&x| x != id);
    }
    fn remove_vertex(&mut self, v: usize) {
        if !self.v[v].alive {
            return;
        }
        for &e in &std::mem::take(&mut self.v[v].inn) {
            self.e[e].alive = false;
            let s = self.e[e].src;
            self.v[s].out.retain(|&x| x != e);
        }
        for &e in &std::mem::take(&mut self.v[v].out) {
            self.e[e].alive = false;
            let t = self.e[e].tgt;
            self.v[t].inn.retain(|&x| x != e);
        }
        self.v[v].alive = false;
        self.n -= 1;
    }
    fn in_deg(&self, v: usize) -> usize {
        self.v[v].inn.len()
    }
    fn out_deg(&self, v: usize) -> usize {
        self.v[v].out.len()
    }
    fn outgoing_vertices(&self, v: usize) -> Vec<usize> {
        let mut r = Vec::new();
        for &e in &self.v[v].out {
            let t = self.e[e].tgt;
            if !r.contains(&t) {
                r.push(t);
            }
        }
        r
    }
    fn incoming_vertices(&self, v: usize) -> Vec<usize> {
        let mut r = Vec::new();
        for &e in &self.v[v].inn {
            let s = self.e[e].src;
            if !r.contains(&s) {
                r.push(s);
            }
        }
        r
    }
    fn is_reference_node(&self, v: usize) -> bool {
        self.v[v]
            .inn
            .iter()
            .chain(self.v[v].out.iter())
            .any(|&e| self.e[e].is_ref)
            || self.n_vertices() == 1
    }
    fn is_ref_source(&self, v: usize) -> bool {
        if self.v[v].inn.iter().any(|&e| self.e[e].is_ref) {
            return false;
        }
        if self.v[v].out.iter().any(|&e| self.e[e].is_ref) {
            return true;
        }
        self.n_vertices() == 1
    }
    fn is_ref_sink(&self, v: usize) -> bool {
        if self.v[v].out.iter().any(|&e| self.e[e].is_ref) {
            return false;
        }
        if self.v[v].inn.iter().any(|&e| self.e[e].is_ref) {
            return true;
        }
        self.n_vertices() == 1
    }
    fn ref_source(&self) -> Option<usize> {
        self.alive().find(|&v| self.is_ref_source(v))
    }
    fn ref_sink(&self) -> Option<usize> {
        self.alive().find(|&v| self.is_ref_sink(v))
    }
    fn sources(&self) -> Vec<usize> {
        self.alive().filter(|&v| self.in_deg(v) == 0).collect()
    }
    fn next_reference_vertex(
        &self,
        v: usize,
        allow_non_ref: bool,
        blacklisted: Option<usize>,
    ) -> Option<usize> {
        let outs = &self.v[v].out;
        if outs.is_empty() {
            return None;
        }
        for &e in outs {
            if self.e[e].is_ref {
                return Some(self.e[e].tgt);
            }
        }
        if !allow_non_ref {
            return None;
        }
        let edges: Vec<usize> = outs
            .iter()
            .copied()
            .filter(|&e| Some(e) != blacklisted)
            .take(2)
            .collect();
        if edges.len() == 1 {
            Some(self.e[edges[0]].tgt)
        } else {
            None
        }
    }
    fn prev_reference_vertex(&self, v: usize) -> Option<usize> {
        self.v[v]
            .inn
            .iter()
            .map(|&e| self.e[e].src)
            .find(|&s| self.is_reference_node(s))
    }
    fn has_cycles(&self) -> bool {
        // Iterative three-colour DFS over all vertices.
        let n = self.v.len();
        let mut color = vec![0u8; n];
        for s in self.alive() {
            if color[s] != 0 {
                continue;
            }
            let mut stack: Vec<(usize, usize)> = vec![(s, 0)];
            color[s] = 1;
            while let Some(&mut (v, ref mut i)) = stack.last_mut() {
                if *i < self.v[v].out.len() {
                    let t = self.e[self.v[v].out[*i]].tgt;
                    *i += 1;
                    if color[t] == 1 {
                        return true;
                    }
                    if color[t] == 0 {
                        color[t] = 1;
                        stack.push((t, 0));
                    }
                } else {
                    color[v] = 2;
                    stack.pop();
                }
            }
        }
        false
    }
    /// Which vertices can be reached from `start` over `incoming` edges (back to
    /// their source), `outgoing` ones or both. GATK's BaseGraphIterator, of
    /// which only the set matters, not the order.
    fn reachable(&self, start: usize, incoming: bool, outgoing: bool) -> Vec<bool> {
        let mut visited = vec![false; self.v.len()];
        visited[start] = true;
        let mut to_visit = vec![start];
        while let Some(v) = to_visit.pop() {
            let mut visit = |next: usize| {
                if !std::mem::replace(&mut visited[next], true) {
                    to_visit.push(next);
                }
            };
            if incoming {
                self.v[v].inn.iter().for_each(|&e| visit(self.e[e].src));
            }
            if outgoing {
                self.v[v].out.iter().for_each(|&e| visit(self.e[e].tgt));
            }
        }
        visited
    }
    /// The graph without what was removed, in the same order. After chains of
    /// k-mers became single vertices, that is most of it.
    fn compact(&self) -> Self {
        let mut out = Self::with_capacity(self.n);
        let mut place = vec![usize::MAX; self.v.len()];
        for v in self.alive() {
            place[v] = out.add_vertex(&self.v[v].seq);
        }
        for e in self.e.iter().filter(|e| e.alive) {
            let (src, tgt) = (place[e.src], place[e.tgt]);
            out.add_edge_obj(Edge {
                src,
                tgt,
                ..e.clone()
            });
        }
        out
    }
    fn remove_paths_not_connected_to_ref(&mut self) {
        let (Some(src), Some(snk)) = (self.ref_source(), self.ref_sink()) else {
            return;
        };
        let from_src = self.reachable(src, false, true);
        let from_snk = self.reachable(snk, true, false);
        for v in self.vertices() {
            if !(from_src[v] && from_snk[v]) {
                self.remove_vertex(v);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Read-threading graph

struct SeqForKmers<'a> {
    seq: &'a [u8],
    start: usize,
    stop: usize,
    is_ref: bool,
}

struct RtGraph<'a> {
    g: Graph,
    k: usize,
    args: &'a AssemblyArgs,
    kmer_to_vertex: HashMap<Kmer, usize, KmerBuild>,
    non_unique: HashSet<Kmer, KmerBuild>,
    ref_source: Option<Kmer>,
    /// The reference haplotype.
    reference: &'a [u8],
    /// The number of its k-mers, when vertex i and the edge from it are the
    /// i-th k-mer and the step to the next one; else 0.
    in_order: usize,
    /// How many more reads take each of these edges than the edge before, not
    /// yet in the edges themselves.
    taken: Vec<i32>,
}

/// Which sequences repeat a k-mer. One that repeats none repeats no longer one
/// either, so that it is not looked at again for a larger k.
struct Repeated {
    /// For each sequence a k of which it has no k-mer twice.
    distinct: Vec<usize>,
    seen: Repeats,
}

impl Repeated {
    fn new(sequences: usize) -> Self {
        Self {
            distinct: vec![usize::MAX; sequences],
            seen: Repeats::default(),
        }
    }
    /// The repeats of `s`, the `i`-th sequence.
    fn of(&mut self, i: usize, s: &SeqForKmers, k: usize) -> Vec<Vec<u8>> {
        if self.distinct[i] <= k {
            return Vec::new();
        }
        let found = non_unique_kmers_with(s, k, &mut self.seen);
        if found.is_empty() {
            self.distinct[i] = k;
        }
        found
    }
}

/// `determine_non_unique_kmers` with a table to reuse between sequences.
fn non_unique_kmers_with(s: &SeqForKmers, k: usize, all: &mut Repeats) -> Vec<Vec<u8>> {
    let mut nu = Vec::new();
    if s.stop < k {
        return nu;
    }
    // Fast path: k-mers of A, C, G, T and N, 3 bits a base, rolled into one
    // integer key (the same k-mers compare equal as with byte slices).
    let span = &s.seq[..s.stop];
    if k > 42 || span.iter().any(|&b| CODE[usize::from(b)] == 0) {
        return non_unique_slices(span, k);
    }
    all.clear(span.len());
    if k <= Repeats::SHORT {
        let mask: u64 = (1u64 << (3 * k)) - 1;
        let mut key: u64 = 0;
        for (i, &b) in span.iter().enumerate() {
            key = ((key << 3) | u64::from(CODE[usize::from(b)])) & mask;
            if i + 1 >= k && !all.insert_short(key) {
                nu.push(span[i + 1 - k..=i].to_vec());
            }
        }
        return nu;
    }
    let mask: u128 = (1u128 << (3 * k)) - 1;
    let mut key: u128 = 0;
    for (i, &b) in span.iter().enumerate() {
        key = ((key << 3) | u128::from(CODE[usize::from(b)])) & mask;
        if i + 1 >= k && !all.insert(key) {
            nu.push(span[i + 1 - k..=i].to_vec());
        }
    }
    nu
}

/// A set of k-mer keys that is emptied at no cost: a slot counts only when it was
/// filled in the current round.
#[derive(Default)]
struct Repeats {
    /// Key and round of each slot; the number of slots is a power of 2.
    slots: Vec<(u128, u32)>,
    /// The same for keys of up to `SHORT` bases, with the round above the key.
    short: Vec<u64>,
    round: u32,
}

impl Repeats {
    const SHORT: usize = 13;

    /// Empty the set and make room for `n` keys.
    fn clear(&mut self, n: usize) {
        let size = (2 * n).next_power_of_two();
        self.round += 1;
        if self.slots.len() < size || self.round >> (64 - 3 * Self::SHORT) != 0 {
            let size = size.max(self.slots.len());
            (self.slots, self.short) = (vec![(0, 0); size], vec![0; size]);
            self.round = 1;
        }
    }

    /// `insert` for a key of up to `SHORT` bases. One round has keys of one length.
    fn insert_short(&mut self, key: u64) -> bool {
        let slot = u64::from(self.round) << (3 * Self::SHORT) | key;
        let last = self.short.len() - 1;
        let mut i = (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 40) as usize & last;
        while self.short[i] != slot {
            if self.short[i] >> (3 * Self::SHORT) != u64::from(self.round) {
                self.short[i] = slot;
                return true;
            }
            i = (i + 1) & last;
        }
        false
    }

    /// Returns whether the key is new.
    fn insert(&mut self, key: u128) -> bool {
        const K: u64 = 0x9e37_79b9_7f4a_7c15;
        let mixed = (key as u64 ^ ((key >> 64) as u64).rotate_left(29)).wrapping_mul(K);
        let last = self.slots.len() - 1;
        let mut i = (mixed >> 32) as usize & last;
        loop {
            let slot = &mut self.slots[i];
            if slot.1 != self.round {
                *slot = (key, self.round);
                return true;
            }
            if slot.0 == key {
                return false;
            }
            i = (i + 1) & last;
        }
    }
}

/// Every repeat of a k-mer of `span`, compared as byte slices.
fn non_unique_slices(span: &[u8], k: usize) -> Vec<Vec<u8>> {
    let mut nu = Vec::new();
    let mut all: HashSet<&[u8], KmerBuild> = HashSet::default();
    for km in span.windows(k) {
        if !all.insert(km) {
            nu.push(km.to_vec());
        }
    }
    nu
}

/// How many bases are the same from the start on.
fn common_length(a: &[u8], b: &[u8]) -> usize {
    let mut n = 0;
    for (x, y) in a.as_chunks::<32>().0.iter().zip(b.as_chunks::<32>().0) {
        if x != y {
            break;
        }
        n += 32;
    }
    let rest = a[n..].iter().zip(&b[n..]);
    n + rest.take_while(|(x, y)| x == y).count()
}

impl RtGraph<'_> {
    fn suffix(&self, v: usize) -> u8 {
        *self.g.v[v].seq.last().unwrap()
    }
    fn create_vertex(&mut self, kmer: &[u8], key: Kmer) -> usize {
        let v = self.g.add_vertex(kmer);
        if !self.non_unique.contains(&key) {
            self.kmer_to_vertex.entry(key).or_insert(v);
        }
        v
    }
    fn remove_vertex(&mut self, v: usize) {
        if !self.g.v[v].alive {
            return;
        }
        self.g.remove_vertex(v);
        let key = kmer_key(&self.g.v[v].seq);
        self.kmer_to_vertex.remove(&key);
    }
    fn increase_counts_backwards(&mut self, v: usize, kmer: &[u8], offset: isize) {
        if offset == -1 {
            return;
        }
        // The loop changes edge counts only, not the incoming lists.
        for i in 0..self.g.v[v].inn.len() {
            let e = self.g.v[v].inn[i];
            let prev = self.g.e[e].src;
            if self.suffix(prev) == kmer[offset as usize] && self.g.in_deg(v) == 1 {
                self.g.e[e].inc(1);
                self.increase_counts_backwards(prev, kmer, offset - 1);
            }
        }
    }
    fn extend_chain_by_one(
        &mut self,
        prev: usize,
        seq: &[u8],
        kstart: usize,
        is_ref: bool,
    ) -> usize {
        let next_pos = kstart + self.k - 1;
        for i in 0..self.g.v[prev].out.len() {
            let e = self.g.v[prev].out[i];
            let t = self.g.e[e].tgt;
            if self.suffix(t) == seq[next_pos] {
                self.g.e[e].inc(1);
                return t;
            }
        }
        let kmer = &seq[kstart..kstart + self.k];
        let key = kmer_key(kmer);
        let merge = if self.ref_source.as_ref() == Some(&key) {
            None
        } else {
            self.kmer_to_vertex.get(&key).copied()
        };
        let next = match merge {
            Some(v) => v,
            None => self.create_vertex(kmer, key),
        };
        self.g.add_edge(prev, next, is_ref, 1);
        next
    }
    fn thread(&mut self, s: &SeqForKmers) {
        let k = self.k;
        let start = if s.is_ref {
            Some(0)
        } else {
            (s.start..s.stop.saturating_sub(k))
                .find(|&i| !self.non_unique.contains(&kmer_key(&s.seq[i..i + k])))
        };
        let Some(start) = start else {
            return;
        };
        let kmer = &s.seq[start..start + k];
        let key = kmer_key(kmer);
        let sv = match self.kmer_to_vertex.get(&key) {
            Some(&v) => v,
            None => self.create_vertex(kmer, key),
        };
        let skmer = self.g.v[sv].seq.clone();
        self.increase_counts_backwards(sv, &skmer, k as isize - 2);
        if s.is_ref {
            self.ref_source = Some(kmer_key(&s.seq[s.start..s.start + k]));
        }
        let mut v = sv;
        let mut i = start + 1;
        while i + k <= s.stop {
            if v < self.in_order {
                // The edge along the reference is the first one of its vertex.
                let n = common_length(&s.seq[i + k - 1..s.stop], &self.reference[v + k..]);
                if n > 0 {
                    self.taken[v] += 1;
                    self.taken[v + n] -= 1;
                    (v, i) = (v + n, i + n);
                    continue;
                }
            }
            v = self.extend_chain_by_one(v, s.seq, i, s.is_ref);
            i += 1;
        }
    }
    /// Thread the reference, which is the first sequence.
    fn thread_reference(&mut self, s: &SeqForKmers) {
        self.thread(s);
        let n = s.seq.len() + 1 - self.k;
        let step = |(i, e): (usize, &Edge)| (e.src, e.tgt) == (i, i + 1);
        if (self.g.v.len(), self.g.e.len()) == (n, n - 1) && self.g.e.iter().enumerate().all(step) {
            self.in_order = n;
            self.taken = vec![0; n];
        }
    }
    /// End a sample: what its reads took counts in the edges.
    fn flush(&mut self) {
        let mut reads = 0;
        for (e, n) in self.g.e.iter_mut().zip(&mut self.taken) {
            reads += std::mem::take(n);
            e.inc(reads);
        }
        for e in self.g.e.iter_mut().filter(|e| e.alive) {
            e.flush(self.args.pruning_samples);
        }
    }
    fn is_low_quality(&self) -> bool {
        self.non_unique.len() * 4 > self.kmer_to_vertex.len()
    }
    /// ChainPruner with LowWeightChainPruner(2).
    fn prune_low_weight_chains(&mut self) {
        let chains = find_all_chains(&self.g);
        for chain in chains {
            if chain
                .iter()
                .all(|&e| self.g.e[e].prune_q < self.args.prune_factor && !self.g.e[e].is_ref)
            {
                for e in chain {
                    self.g.remove_edge(e);
                }
            }
        }
        for v in self.g.vertices() {
            if self.g.in_deg(v) == 0 && self.g.out_deg(v) == 0 {
                self.remove_vertex(v);
            }
        }
    }
}

fn find_all_chains(g: &Graph) -> Vec<Vec<usize>> {
    let mut starts: std::collections::VecDeque<usize> = g.sources().into();
    let mut seen: Indices = starts.iter().copied().collect();
    let mut chains = Vec::new();
    while let Some(cs) = starts.pop_front() {
        for &oe in &g.v[cs].out {
            let mut edges = vec![oe];
            let first = g.e[oe].src;
            let mut last = g.e[oe].tgt;
            loop {
                let outs = &g.v[last].out;
                if outs.len() != 1 || g.in_deg(last) > 1 || last == first {
                    break;
                }
                let ne = outs[0];
                edges.push(ne);
                last = g.e[ne].tgt;
            }
            chains.push(edges);
            if seen.insert(last) {
                starts.push_back(last);
            }
        }
    }
    chains
}

// --- Dangling end recovery -------------------------------------------------

struct DanglingMerge {
    dangling_path: Vec<usize>,
    reference_path: Vec<usize>,
    dangling_str: Vec<u8>,
    reference_str: Vec<u8>,
    cigar: Cigar,
}

fn cigar_ok_to_merge(c: &Cigar, first_m: bool, last_m: bool) -> bool {
    let n = c.len();
    if n == 0 || n > MAX_CIGAR_COMPLEXITY {
        return false;
    }
    if first_m && c[0].0 != Op::M {
        return false;
    }
    if last_m && c[n - 1].0 != Op::M {
        return false;
    }
    true
}

fn longest_suffix_match(seq: &[u8], kmer: &[u8], seq_start: isize) -> usize {
    for len in 1..=kmer.len() {
        let si = seq_start - len as isize + 1;
        let ki = kmer.len() - len;
        if si < 0 || seq[si as usize] != kmer[ki] {
            return len - 1;
        }
    }
    kmer.len()
}

impl RtGraph<'_> {
    fn heaviest_incoming(&self, v: usize) -> Option<usize> {
        let inn = &self.g.v[v].inn;
        if inn.len() == 1 {
            return Some(inn[0]);
        }
        // Stream.max (BinaryOperator.maxBy) keeps the first of equal maxima.
        let mut best: Option<usize> = None;
        for &e in inn {
            if best.is_none_or(|b| self.g.e[e].mult > self.g.e[b].mult) {
                best = Some(e);
            }
        }
        best
    }
    fn heaviest_outgoing(&self, v: usize) -> Option<usize> {
        let out = &self.g.v[v].out;
        if out.len() == 1 {
            return Some(out[0]);
        }
        let mut best: Option<usize> = None;
        for &e in out {
            if best.is_none_or(|b| self.g.e[e].mult > self.g.e[b].mult) {
                best = Some(e);
            }
        }
        best
    }
    /// AbstractReadThreadingGraph.findPath with giveUpAtBranch = true.
    fn find_path(&self, vertex: usize, up: bool) -> Option<Vec<usize>> {
        let g = &self.g;
        let done = |v: usize| {
            if up {
                g.in_deg(v) != 1 || g.out_deg(v) >= 2
            } else {
                g.is_reference_node(v) || g.out_deg(v) != 1
            }
        };
        let ret = |v: usize| {
            if up {
                g.out_deg(v) > 1
            } else {
                g.is_reference_node(v)
            }
        };
        let mut path: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
        let mut visited: Indices = Indices::default();
        let mut v = vertex;
        while !done(v) {
            let e = if up { g.v[v].inn[0] } else { g.v[v].out[0] };
            if g.e[e].prune_q < self.args.prune_factor {
                visited.extend(path.iter().copied());
                path.clear();
            } else {
                path.push_front(v);
            }
            v = if up { g.e[e].src } else { g.e[e].tgt };
            if path.contains(&v) || visited.contains(&v) {
                return None;
            }
        }
        path.push_front(v);
        if ret(v) {
            Some(path.into_iter().collect())
        } else {
            None
        }
    }
    fn reference_path(&self, start: usize, down: bool, blacklisted: Option<usize>) -> Vec<usize> {
        let mut path = Vec::new();
        let mut v = Some(start);
        while let Some(x) = v {
            path.push(x);
            v = if down {
                self.g.next_reference_vertex(x, true, blacklisted)
            } else {
                self.g.prev_reference_vertex(x)
            };
        }
        path
    }
    fn bases_for_path(&self, path: &[usize], expand_source: bool) -> Vec<u8> {
        let mut out = Vec::new();
        for &v in path {
            if expand_source && self.g.in_deg(v) == 0 {
                out.extend(self.g.v[v].seq.iter().rev());
            } else {
                out.push(self.suffix(v));
            }
        }
        out
    }
    fn recover_dangling_tails(&mut self) {
        for v in self.g.vertices() {
            if self.g.out_deg(v) == 0 && !self.g.is_ref_sink(v) {
                self.recover_dangling_tail(v);
            }
        }
    }
    fn recover_dangling_heads(&mut self) {
        let heads: Vec<usize> = self
            .g
            .alive()
            .filter(|&v| self.g.in_deg(v) == 0 && !self.g.is_ref_source(v))
            .collect();
        for v in heads {
            if self.g.v[v].alive {
                self.recover_dangling_head(v);
            }
        }
    }
    fn recover_dangling_tail(&mut self, v: usize) {
        let min_tail = self.args.min_dangling.max(1);
        let Some(alt_path) = self.find_path(v, true) else {
            return;
        };
        if self.g.is_ref_source(alt_path[0]) || alt_path.len() < min_tail + 1 {
            return;
        }
        let blk = self.heaviest_incoming(alt_path[1]);
        let ref_path = self.reference_path(alt_path[0], true, blk);
        let ref_bases = self.bases_for_path(&ref_path, false);
        let alt_bases = self.bases_for_path(&alt_path, false);
        let (c, _) = gsw::sw_align(
            &ref_bases,
            &alt_bases,
            self.args.dangling_end,
            Overhang::LeadingIndel,
        );
        let m = DanglingMerge {
            dangling_path: alt_path,
            reference_path: ref_path,
            dangling_str: alt_bases,
            reference_str: ref_bases,
            cigar: gsw::remove_trailing_deletions(&c),
        };
        if !cigar_ok_to_merge(&m.cigar, false, true) {
            return;
        }
        // mergeDanglingTail with minMatchingBasesToDanglingEndRecovery = -1.
        let elems = &m.cigar;
        let last = elems[elems.len() - 1];
        let last_ref_index = elems
            .iter()
            .map(|&(o, n)| if o.consumes_ref() { n as isize } else { 0 })
            .sum::<isize>()
            - 1;
        let matching_suffix =
            longest_suffix_match(&m.reference_str, &m.dangling_str, last_ref_index)
                .min(last.1 as usize);
        if matching_suffix == 0 {
            return;
        }
        let read_len: usize = elems
            .iter()
            .map(|&(o, n)| if o.consumes_read() { n as usize } else { 0 })
            .sum();
        let alt_index = (read_len as isize - matching_suffix as isize - 1).max(0) as usize;
        let first_del = elems[0].0 == Op::D;
        let leading_del_case =
            first_del && (elems[0].1 as isize + matching_suffix as isize == last_ref_index + 1);
        let ref_index =
            last_ref_index - matching_suffix as isize + 1 + isize::from(leading_del_case);
        if ref_index == 0 {
            return;
        }
        let (a, b) = (
            m.dangling_path[alt_index],
            m.reference_path[ref_index as usize],
        );
        self.g.add_edge(a, b, false, 1);
    }
    fn recover_dangling_head(&mut self, v: usize) {
        let Some(alt_path) = self.find_path(v, false) else {
            return;
        };
        if self.g.is_ref_sink(alt_path[0]) || alt_path.len() < self.args.min_dangling + 1 {
            return;
        }
        let ref_path = self.reference_path(alt_path[0], false, None);
        let ref_bases = self.bases_for_path(&ref_path, true);
        let alt_bases = self.bases_for_path(&alt_path, true);
        let (c, _) = gsw::sw_align(
            &ref_bases,
            &alt_bases,
            self.args.dangling_end,
            Overhang::LeadingIndel,
        );
        let mut m = DanglingMerge {
            dangling_path: alt_path,
            reference_path: ref_path,
            dangling_str: alt_bases,
            reference_str: ref_bases,
            cigar: gsw::remove_trailing_deletions(&c),
        };
        if !cigar_ok_to_merge(&m.cigar, true, false) {
            return;
        }
        // mergeDanglingHeadLegacy.
        let first_len = m.cigar[0].1 as usize;
        let max_mm = 1usize.max(first_len / self.k);
        let mut mismatches = 0;
        let mut last_good: isize = -1;
        for i in 0..first_len {
            if m.reference_str[i] != m.dangling_str[i] {
                mismatches += 1;
                if mismatches > max_mm {
                    return;
                }
                last_good = i as isize;
            }
        }
        let idx = last_good;
        if idx <= 0 {
            return;
        }
        let idx = idx as usize;
        if idx >= m.reference_path.len() - 1 {
            return;
        }
        if idx >= m.dangling_path.len() {
            let n_ext = idx - m.dangling_path.len() + 2;
            if !self.extend_dangling_path(&mut m, n_ext) {
                return;
            }
        }
        let (a, b) = (m.reference_path[idx + 1], m.dangling_path[idx]);
        self.g.add_edge(a, b, false, 1);
    }
    fn extend_dangling_path(&mut self, m: &mut DanglingMerge, n_ext: usize) -> bool {
        let last_dangling = m.dangling_path.len() - 1;
        let offset: isize = m
            .cigar
            .iter()
            .map(|&(o, n)| {
                (if o.consumes_ref() { n as isize } else { 0 })
                    - (if o.consumes_read() { n as isize } else { 0 })
            })
            .sum();
        let ref_node = last_dangling as isize + offset + n_ext as isize;
        if ref_node < 0 || ref_node as usize >= m.reference_path.len() {
            return false;
        }
        let dangling_source = m.dangling_path.remove(last_dangling);
        let ref_source = m.reference_path[ref_node as usize];
        let mut seq: Vec<u8> = self.g.v[ref_source].seq[..n_ext].to_vec();
        seq.extend_from_slice(&self.g.v[dangling_source].seq);
        let Some(source_edge) = self.heaviest_outgoing(dangling_source) else {
            return false;
        };
        let source_mult = self.g.e[source_edge].mult;
        let mut prev = self.g.e[source_edge].tgt;
        if let Some(e) = self.g.get_edge(dangling_source, prev) {
            self.g.remove_edge(e);
        }
        for i in (1..=n_ext).rev() {
            let nv = self.g.add_vertex(&seq[i..i + self.k]);
            if let Some(ne) = self.g.add_edge(nv, prev, false, 1) {
                self.g.e[ne].mult = source_mult;
            }
            m.dangling_path.push(nv);
            prev = nv;
        }
        true
    }
    fn to_seq_graph(&self) -> Graph {
        let mut sg = Graph::with_capacity(self.g.v.len());
        let mut map = vec![usize::MAX; self.g.v.len()];
        for v in self.g.alive() {
            map[v] = if self.g.in_deg(v) == 0 {
                sg.add_vertex(&self.g.v[v].seq)
            } else {
                sg.add_vertex(&[self.suffix(v)])
            };
        }
        for ed in self.g.e.iter().filter(|e| e.alive) {
            sg.add_edge(map[ed.src], map[ed.tgt], ed.is_ref, ed.mult);
        }
        sg
    }
}

// ---------------------------------------------------------------------------
// Sequence graph simplification

fn common_prefix_len(seqs: &[&[u8]]) -> usize {
    let min = seqs.iter().map(|s| s.len()).min().unwrap_or(0);
    for i in 0..min {
        let b = seqs[0][i];
        if seqs[1..].iter().any(|s| s[i] != b) {
            return i;
        }
    }
    min
}

fn common_suffix_len(seqs: &[&[u8]], min: usize) -> usize {
    for l in 0..min {
        let b = seqs[0][seqs[0].len() - l - 1];
        if seqs[1..].iter().any(|s| s[s.len() - l - 1] != b) {
            return l;
        }
    }
    min
}

impl Graph {
    fn copy_edge(&self, e: usize, src: usize, tgt: usize) -> Edge {
        Edge::new(src, tgt, self.e[e].is_ref, self.e[e].mult)
    }
    fn remove_singleton_orphans(&mut self) {
        for v in self.vertices() {
            if self.in_deg(v) == 0 && self.out_deg(v) == 0 && !self.is_ref_source(v) {
                self.remove_vertex(v);
            }
        }
    }
    fn remove_not_connected_to_ref_any_direction(&mut self) {
        let keep = match self.ref_source() {
            Some(r) => self.reachable(r, true, true),
            None => vec![false; self.v.len()],
        };
        for v in self.vertices() {
            if !keep[v] {
                self.remove_vertex(v);
            }
        }
    }
    fn clean_non_ref_paths(&mut self) {
        let (Some(src), Some(snk)) = (self.ref_source(), self.ref_sink()) else {
            return;
        };
        // Order does not change which edges are removed.
        let mut stack: Vec<usize> = self.v[src].inn.to_vec();
        let mut seen = Indices::default();
        while let Some(e) = stack.pop() {
            if !self.e[e].alive || !seen.insert(e) {
                continue;
            }
            if !self.e[e].is_ref {
                let s = self.e[e].src;
                stack.extend(self.v[s].inn.iter().copied());
                self.remove_edge(e);
            }
        }
        let mut stack: Vec<usize> = self.v[snk].out.to_vec();
        let mut seen = Indices::default();
        while let Some(e) = stack.pop() {
            if !self.e[e].alive || !seen.insert(e) {
                continue;
            }
            if !self.e[e].is_ref {
                let t = self.e[e].tgt;
                stack.extend(self.v[t].out.iter().copied());
                self.remove_edge(e);
            }
        }
        self.remove_singleton_orphans();
    }
    fn is_linear_chain_start(&self, v: usize) -> bool {
        self.out_deg(v) == 1
            && (self.in_deg(v) != 1 || self.out_deg(self.e[self.v[v].inn[0]].src) > 1)
    }
    fn zip_linear_chains(&mut self) -> bool {
        let starts: Vec<usize> = self
            .alive()
            .filter(|&v| self.is_linear_chain_start(v))
            .collect();
        if starts.is_empty() {
            return false;
        }
        let mut merged = false;
        let mut seq = Vec::new();
        for zs in starts {
            let mut chain = vec![zs];
            let mut last_ref = self.is_reference_node(zs);
            let mut last = zs;
            loop {
                if self.out_deg(last) != 1 {
                    break;
                }
                let t = self.e[self.v[last].out[0]].tgt;
                if self.in_deg(t) != 1 || last == t {
                    break;
                }
                let t_ref = self.is_reference_node(t);
                if last_ref != t_ref {
                    break;
                }
                chain.push(t);
                last = t;
                last_ref = t_ref;
            }
            if chain.len() == 1 {
                continue;
            }
            let first = chain[0];
            let lastv = *chain.last().unwrap();
            seq.clear();
            for &v in &chain {
                seq.extend_from_slice(&self.v[v].seq);
            }
            let nv = self.add_vertex(&seq);
            // Nothing but the chain itself has edges to what is in between.
            for &v in &chain[..chain.len() - 1] {
                let e = self.v[v].out[0];
                self.e[e].alive = false;
            }
            for &v in &chain[1..chain.len() - 1] {
                (self.v[v].inn, self.v[v].out) = (Few::new(), Few::new());
                self.v[v].alive = false;
            }
            self.n -= chain.len() - 2;
            self.v[first].out = Few::new();
            self.v[lastv].inn = Few::new();
            for &e in &self.v[lastv].out.clone() {
                let t = self.e[e].tgt;
                let ne = self.copy_edge(e, nv, t);
                self.add_edge_obj(ne);
            }
            for &e in &self.v[first].inn.clone() {
                let s = self.e[e].src;
                let ne = self.copy_edge(e, s, nv);
                self.add_edge_obj(ne);
            }
            self.remove_vertex(first);
            self.remove_vertex(lastv);
            merged = true;
        }
        merged
    }

    /// SharedVertexSequenceSplitter.split: the graph that is to take the place of
    /// the vertices `to_splits`, which share `prefix` and `suffix`.
    fn split(&self, to_splits: &[usize], prefix: &[u8], suffix: &[u8]) -> Split {
        let mut graph = Graph::default();
        let first = graph.add_vertex(prefix);
        let last = graph.add_vertex(suffix);
        let mut split = Split {
            graph,
            first,
            last,
            middles: Vec::new(),
            replaced: Vec::new(),
        };
        for &mid in to_splits {
            let mut edge = |edges: &[usize]| match edges.first() {
                Some(&e) => {
                    split.replaced.push(e);
                    (self.e[e].is_ref, self.e[e].mult)
                }
                None => (self.is_reference_node(mid), 0),
            };
            let (in_ref, in_mult) = edge(&self.v[mid].inn);
            let (out_ref, out_mult) = edge(&self.v[mid].out);
            let seq = &self.v[mid].seq;
            let graph = &mut split.graph;
            if seq.len() > prefix.len() + suffix.len() {
                let rest = &seq[prefix.len()..seq.len() - suffix.len()];
                let r = graph.add_vertex(rest);
                split.middles.push(r);
                graph.add_edge(first, r, in_ref, in_mult);
                graph.add_edge(r, last, out_ref, out_mult);
            } else if let Some(e) = graph.get_edge(first, last) {
                graph.e[e].mult += in_mult + out_mult;
                graph.e[e].is_ref |= in_ref || out_ref;
            } else {
                graph.add_edge(first, last, in_ref || out_ref, in_mult + out_mult);
            }
        }
        split
    }

    /// SharedVertexSequenceSplitter.updateGraph: put the split vertices between
    /// `top` and `bot`.
    fn split_shared(
        &mut self,
        to_splits: &[usize],
        top: Option<usize>,
        bot: Option<usize>,
        prefix: Vec<u8>,
        suffix: Vec<u8>,
    ) {
        let split = self.split(to_splits, &prefix, &suffix);
        let (sg, first, last) = (&split.graph, split.first, split.last);
        for &v in to_splits {
            self.remove_vertex(v);
        }
        for &e in &split.replaced {
            self.remove_edge(e);
        }
        // Where each vertex of the split graph is in this one.
        let mut place: ByIndex = ByIndex::default();
        for &r in &split.middles {
            place.insert(r, self.add_vertex(&sg.v[r].seq));
        }
        let joined = sg.get_edge(first, last).is_some() && sg.out_deg(first) == 1;
        let any_ref = |edges: &[usize]| edges.iter().any(|&e| sg.e[e].is_ref);
        let mut above = top;
        if !prefix.is_empty() || (top.is_none() && !joined) {
            let p = self.add_vertex(&prefix);
            place.insert(first, p);
            if let Some(t) = top {
                self.add_edge(t, p, any_ref(&sg.v[first].out), 1);
            }
            above = Some(p);
        }
        let mut below = bot;
        if !suffix.is_empty() || (bot.is_none() && !joined) {
            let s = self.add_vertex(&suffix);
            place.insert(last, s);
            if let Some(b) = bot {
                self.add_edge(s, b, any_ref(&sg.v[last].inn), 1);
            }
            below = Some(s);
        }
        // Each edge of the split graph can be added to this one once.
        let mut used: Indices = Indices::default();
        if let Some(above) = above {
            for &e in &sg.v[first].out {
                let x = &sg.e[e];
                let to = if x.tgt == last {
                    below
                } else {
                    Some(place[&x.tgt])
                };
                if let Some(to) = to
                    && self.add_edge(above, to, x.is_ref, x.mult).is_some()
                {
                    used.insert(e);
                }
            }
        }
        if let Some(below) = below {
            for &e in sg.v[last].inn.iter().filter(|e| !used.contains(e)) {
                let x = &sg.e[e];
                // A source that is not in this graph (JGraphT would throw) is
                // never reached in GATK.
                if let Some(&from) = place.get(&x.src) {
                    self.add_edge(from, below, x.is_ref, x.mult);
                }
            }
        }
    }

    fn try_merge_diamond(&mut self, top: usize) -> bool {
        let middles = self.outgoing_vertices(top);
        if middles.len() <= 1 {
            return false;
        }
        let mut bottom: Option<usize> = None;
        for &mi in &middles {
            if self.out_deg(mi) < 1 || self.in_deg(mi) != 1 {
                return false;
            }
            for mt in self.outgoing_vertices(mi) {
                match bottom {
                    None => bottom = Some(mt),
                    Some(b) if b != mt => return false,
                    _ => {}
                }
            }
        }
        let bottom = bottom.unwrap();
        if self.in_deg(bottom) != middles.len() {
            return false;
        }
        let (prefix, suffix) = self.common_prefix_and_suffix(&middles);
        if prefix.is_empty() && suffix.is_empty() {
            return false;
        }
        self.split_shared(&middles, Some(top), Some(bottom), prefix, suffix);
        true
    }
    fn common_prefix_and_suffix(&self, vs: &[usize]) -> (Vec<u8>, Vec<u8>) {
        let seqs: Vec<&[u8]> = vs.iter().map(|&v| &self.v[v].seq[..]).collect();
        let min = seqs.iter().map(|s| s.len()).min().unwrap();
        let pl = common_prefix_len(&seqs);
        let sl = common_suffix_len(&seqs, min - pl);
        let k = seqs[0];
        (k[..pl].to_vec(), k[k.len() - sl..].to_vec())
    }
    fn try_merge_tails(&mut self, top: usize) -> bool {
        let tails = self.outgoing_vertices(top);
        if tails.len() <= 1 {
            return false;
        }
        for &t in &tails {
            if self.out_deg(t) != 0 || self.in_deg(t) > 1 {
                return false;
            }
        }
        let (prefix, suffix) = self.common_prefix_and_suffix(&tails);
        if suffix.len() < MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES {
            return false;
        }
        self.split_shared(&tails, Some(top), None, prefix, suffix);
        true
    }
    /// CommonSuffixSplitter.split.
    fn try_split_common_suffix(&mut self, v: usize) -> bool {
        let to_split = self.incoming_vertices(v);
        if to_split.len() < 2 {
            return false;
        }
        // safeToSplit
        let out_of_bot: Indices = self.outgoing_vertices(v).into_iter().collect();
        for &m in &to_split {
            if m == v || self.out_deg(m) != 1 || !self.outgoing_vertices(m).contains(&v) {
                return false;
            }
            if out_of_bot.contains(&m) {
                return false;
            }
        }
        let seqs: Vec<&[u8]> = to_split.iter().map(|&x| &self.v[x].seq[..]).collect();
        let min = seqs.iter().map(|s| s.len()).min().unwrap();
        let sl = common_suffix_len(&seqs, min);
        if sl == 0 {
            return false;
        }
        let suffix = seqs[0][seqs[0].len() - sl..].to_vec();
        for &m in &to_split {
            if self.is_ref_source(m) {
                if self.v[m].seq.len() == sl {
                    return false;
                }
                break;
            }
        }
        if to_split.iter().all(|&m| self.v[m].seq.len() == sl) {
            return false;
        }
        let mut edges_to_remove = Vec::new();
        for &mid in &to_split {
            let sv = self.add_vertex(&suffix);
            let out = self.v[mid].out[0];
            let prefix_len = self.v[mid].seq.len() - sl;
            let incoming_target = if prefix_len == 0 {
                sv
            } else {
                let seq = self.v[mid].seq.clone();
                let pv = self.add_vertex(&seq[..prefix_len]);
                self.add_edge(pv, sv, self.e[out].is_ref, 1);
                edges_to_remove.push(out);
                pv
            };
            let ot = self.e[out].tgt;
            let ne = self.copy_edge(out, sv, ot);
            self.add_edge_obj(ne);
            for &e in &self.v[mid].inn.clone() {
                let s = self.e[e].src;
                let ne = self.copy_edge(e, s, incoming_target);
                self.add_edge_obj(ne);
                edges_to_remove.push(e);
            }
        }
        for m in to_split {
            self.remove_vertex(m);
        }
        for e in edges_to_remove {
            self.remove_edge(e);
        }
        true
    }
    /// SharedSequenceMerger.merge.
    fn try_merge_common_suffix(&mut self, v: usize) -> bool {
        let prevs = self.incoming_vertices(v);
        if prevs.is_empty() {
            return false;
        }
        let first = prevs[0];
        for &p in &prevs {
            if self.v[p].seq[..] != self.v[first].seq[..] {
                return false;
            }
            let outs = self.outgoing_vertices(p);
            if outs.len() != 1 || outs[0] != v {
                return false;
            }
            if self.in_deg(p) == 0 {
                return false;
            }
        }
        let seq = [&self.v[first].seq[..], &self.v[v].seq[..]].concat();
        let nv = self.add_vertex(&seq);
        let mut edges_to_remove = Vec::new();
        for &p in &prevs {
            for &e in &self.v[p].inn.clone() {
                let s = self.e[e].src;
                let ne = self.copy_edge(e, s, nv);
                self.add_edge_obj(ne);
                edges_to_remove.push(e);
            }
        }
        for &e in &self.v[v].out.clone() {
            let t = self.e[e].tgt;
            let ne = self.copy_edge(e, nv, t);
            self.add_edge_obj(ne);
        }
        for p in prevs {
            self.remove_vertex(p);
        }
        self.remove_vertex(v);
        for e in edges_to_remove {
            self.remove_edge(e);
        }
        true
    }
    fn transform_until_complete(&mut self, kind: u8) -> bool {
        let mut did = false;
        let mut already_split: Indices = Indices::default();
        loop {
            let mut found = false;
            // Every change starts over, so none is made under the loop.
            for v in 0..self.v.len() {
                if !self.v[v].alive {
                    continue;
                }
                let r = match kind {
                    0 => self.try_merge_diamond(v),
                    1 => self.try_merge_tails(v),
                    2 => {
                        if already_split.insert(v) {
                            self.try_split_common_suffix(v)
                        } else {
                            false
                        }
                    }
                    _ => self.try_merge_common_suffix(v),
                };
                if r {
                    found = true;
                    did = true;
                    break;
                }
            }
            if !found {
                break;
            }
        }
        did
    }
    fn simplify(&mut self) {
        self.zip_linear_chains();
        let mut prev: Option<Graph> = None;
        for i in 0..=100 {
            let mut did = false;
            did |= self.transform_until_complete(0);
            did |= self.transform_until_complete(1);
            did |= self.transform_until_complete(2);
            did |= self.transform_until_complete(3);
            did |= self.zip_linear_chains();
            if !did {
                break;
            }
            if i > 5 {
                if let Some(p) = &prev
                    && graph_equals(p, self)
                {
                    break;
                }
                prev = Some(self.clone());
            }
        }
    }
}

fn graph_equals(a: &Graph, b: &Graph) -> bool {
    let (va, vb) = (a.vertices(), b.vertices());
    let (ea, eb) = (a.edges(), b.edges());
    if va.len() != vb.len() || ea.len() != eb.len() {
        return false;
    }
    let sb: HashSet<&[u8]> = vb.iter().map(|&v| &b.v[v].seq[..]).collect();
    if !va.iter().all(|&v| sb.contains(&a.v[v].seq[..])) {
        return false;
    }
    let key = |g: &Graph, e: usize| (g.v[g.e[e].src].seq.to_vec(), g.v[g.e[e].tgt].seq.to_vec());
    let kb: HashSet<_> = eb.iter().map(|&e| key(b, e)).collect();
    let ka: HashSet<_> = ea.iter().map(|&e| key(a, e)).collect();
    ea.iter().all(|&e| kb.contains(&key(a, e))) && eb.iter().all(|&e| ka.contains(&key(b, e)))
}

// ---------------------------------------------------------------------------
// K-best paths

struct PathState {
    score: f64,
    bases: Vec<u8>,
    last: usize,
}

impl PathState {
    /// GATK `K_BEST_HAPLOTYPE_COMPARATOR`: the higher score first, then the
    /// bases that are greatest by `BASES_COMPARATOR`.
    fn order(&self, o: &Self) -> Ordering {
        jmath::compare(o.score, self.score).then_with(|| o.bases.cmp(&self.bases))
    }
}

/// Java's `PriorityQueue`. Paths can be equal to the comparator and still end on
/// different vertices; which of those comes first depends on how the heap is kept.
struct PathQueue(Vec<PathState>);

impl PathQueue {
    fn push(&mut self, path: PathState) {
        let mut k = self.0.len();
        self.0.push(path);
        while k > 0 {
            let parent = (k - 1) / 2;
            if self.0[k].order(&self.0[parent]).is_ge() {
                break;
            }
            self.0.swap(k, parent);
            k = parent;
        }
    }

    fn pop(&mut self) -> Option<PathState> {
        if self.0.is_empty() {
            return None;
        }
        let first = self.0.swap_remove(0);
        let n = self.0.len();
        let mut k = 0;
        while k < n / 2 {
            let (left, right) = (2 * k + 1, 2 * k + 2);
            let smaller = right < n && self.0[left].order(&self.0[right]).is_gt();
            let child = if smaller { right } else { left };
            if self.0[k].order(&self.0[child]).is_le() {
                break;
            }
            self.0.swap(k, child);
            k = child;
        }
        Some(first)
    }
}

fn k_best_paths(g: &Graph, source: usize, sink: usize, max: usize) -> Vec<(Vec<u8>, f64)> {
    let mut result = Vec::new();
    let mut heap = PathQueue(Vec::new());
    heap.push(PathState {
        score: 0.0,
        bases: g.v[source].seq.to_vec(),
        last: source,
    });
    let mut counts: ByIndex = ByIndex::default();
    while let Some(p) = heap.pop() {
        if result.len() >= max {
            break;
        }
        if p.last == sink {
            result.push((p.bases, p.score));
            continue;
        }
        let c = counts.entry(p.last).or_insert(0);
        let prev = *c;
        *c += 1;
        if prev >= max {
            continue;
        }
        let outs = &g.v[p.last].out;
        let total: i32 = outs.iter().map(|&e| g.e[e].mult).sum();
        for &e in outs {
            let t = g.e[e].tgt;
            let mut b = p.bases.clone();
            b.extend_from_slice(&g.v[t].seq);
            // KBestHaplotype.computeLogPenaltyScore, with Java's Math.log10.
            let score = p.score + (jmath::log10(g.e[e].mult as f64) - jmath::log10(total as f64));
            heap.push(PathState {
                score,
                bases: b,
                last: t,
            });
        }
    }
    result
}

// ---------------------------------------------------------------------------
// Assembler

/// One assembled haplotype with its CIGAR against the reference haplotype.
pub struct AsmHap {
    pub seq: Vec<u8>,
    pub cigar: Cigar,
    /// Log10 path score in the graph it was first found in; NaN for a
    /// reference haplotype that is no path of the first usable graph.
    pub score: f64,
}

/// The parts of the reads that are usable: no N, base quality `min_bq` or more.
fn usable_segments<'a>(reads: &[(&'a [u8], &[u8])], min_bq: u8) -> Vec<SeqForKmers<'a>> {
    let mut segments = Vec::with_capacity(reads.len());
    for &(seq, qual) in reads {
        let bad = |(&b, &q): (&u8, &u8)| b == b'N' || q < min_bq;
        let mut start = 0;
        while start < seq.len() {
            let rest = seq[start..].iter().zip(&qual[start..]);
            let n = rest.clone().position(bad).unwrap_or(seq.len() - start);
            if n > 0 {
                segments.push(SeqForKmers {
                    seq,
                    start,
                    stop: start + n,
                    is_ref: false,
                });
            }
            start += n + 1;
        }
    }
    segments
}

/// Seq graph for one kmer size, or `None` when that size is rejected.
fn create_graph(
    refh: &[u8],
    segments: &[SeqForKmers],
    k: usize,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
    args: &AssemblyArgs,
    repeated: &mut Repeated,
) -> Option<Option<Graph>> {
    if refh.len() < k {
        return Some(None);
    }
    let ref_seq = SeqForKmers {
        seq: refh,
        start: 0,
        stop: refh.len(),
        is_ref: true,
    };
    // Of the reference (0) and of each segment.
    let of_reference = repeated.of(0, &ref_seq, k);
    if !allow_non_unique_ref && !of_reference.is_empty() {
        return None;
    }
    let segs = || (1..).zip(segments).filter(|(_, s)| s.stop - s.start >= k);
    let mut rt = RtGraph {
        g: Graph::with_capacity(2 * refh.len()),
        k,
        args,
        kmer_to_vertex: HashMap::with_capacity_and_hasher(2 * refh.len(), KmerBuild::default()),
        non_unique: of_reference.iter().map(|m| kmer_key(m)).collect(),
        ref_source: None,
        reference: refh,
        in_order: 0,
        taken: Vec::new(),
    };
    for (i, s) in segs() {
        let found = repeated.of(i, s, k);
        rt.non_unique.extend(found.iter().map(|m| kmer_key(m)));
    }
    // Sample "XXX_UNNAMED_XXX" (the reference), then the read sample.
    rt.thread_reference(&ref_seq);
    rt.flush();
    for (_, s) in segs() {
        rt.thread(s);
    }
    rt.flush();
    rt.prune_low_weight_chains();
    if rt.g.has_cycles() {
        return None;
    }
    if !allow_low_complexity && rt.is_low_quality() {
        return None;
    }
    rt.recover_dangling_tails();
    rt.recover_dangling_heads();
    rt.g.remove_paths_not_connected_to_ref();
    let mut sg = rt.to_seq_graph();
    sg.clean_non_ref_paths();
    sg.zip_linear_chains();
    let mut sg = sg.compact();
    sg.remove_singleton_orphans();
    sg.remove_not_connected_to_ref_any_direction();
    sg.simplify();
    if sg.ref_source().is_none() || sg.ref_sink().is_none() {
        return Some(None);
    }
    sg.remove_paths_not_connected_to_ref();
    sg.simplify();
    if sg.n_vertices() == 1 {
        let c = sg.vertices()[0];
        let d = sg.add_vertex(&[]);
        sg.add_edge(c, d, true, 0);
    }
    Some(Some(sg))
}

/// Assemble `reads` (bases, qualities, in GATK's read order) against the
/// reference haplotype `refh`. Returns the haplotypes in GATK's order; the
/// reference haplotype is included (last, as GATK re-adds it).
pub fn assemble(refh: &[u8], reads: &[(&[u8], &[u8])], args: &AssemblyArgs) -> Vec<AsmHap> {
    let kmer_sizes = &args.kmer_sizes;
    let segments = usable_segments(reads, args.min_bq);
    let mut graphs: Vec<Graph> = Vec::new();
    let mut any = false;
    let (fixed, non_unique) = (args.dont_increase_kmers, args.allow_non_unique_ref);
    let mut repeated = Repeated::new(1 + segments.len());
    for &k in kmer_sizes {
        if let Some(r) = create_graph(refh, &segments, k, fixed, non_unique, args, &mut repeated) {
            any = true;
            if let Some(g) = r {
                graphs.push(g);
            }
        }
    }
    if !any && !fixed {
        let mut k = kmer_sizes.iter().max().copied().unwrap_or(0) + KMER_SIZE_ITERATION_INCREASE;
        for it in 1..=MAX_KMER_ITERATIONS_TO_ATTEMPT {
            let last = it == MAX_KMER_ITERATIONS_TO_ATTEMPT;
            if let Some(r) = create_graph(refh, &segments, k, last, last, args, &mut repeated) {
                if let Some(g) = r {
                    graphs.push(g);
                }
                break;
            }
            k += KMER_SIZE_ITERATION_INCREASE;
        }
    }
    // findBestPaths
    let ref_cigar_len = refh.len();
    let mut ret: Vec<AsmHap> = Vec::new();
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    let mut have_ref = false;
    let mut ref_score = f64::NAN;
    let mut calc = gsw::CigarCalculator::new(refh, args.hap_to_ref, Overhang::SoftClip);
    for g in &graphs {
        let (Some(src), Some(snk)) = (g.ref_source(), g.ref_sink()) else {
            continue;
        };
        let paths = k_best_paths(g, src, snk, args.max_paths);
        // Each CIGAR depends only on its path, so they are computed in sorted
        // order, where neighbours share long prefixes, and used in path order.
        let mut order: Vec<usize> = (0..paths.len())
            .filter(|&i| !seen.contains(&paths[i].0))
            .collect();
        order.sort_by(|&a, &b| paths[a].0.cmp(&paths[b].0));
        let mut cigars: Vec<Option<Cigar>> = vec![None; paths.len()];
        for &i in &order {
            cigars[i] = calc.cigar(&paths[i].0);
        }
        for ((bases, score), c) in paths.into_iter().zip(cigars) {
            if seen.contains(&bases) {
                continue;
            }
            let Some(c) = c else {
                continue;
            };
            let rl: usize = c
                .iter()
                .map(|&(o, n)| if o.consumes_ref() { n as usize } else { 0 })
                .sum();
            if c.iter().any(|&(o, _)| o == Op::N) || rl < MIN_HAPLOTYPE_REFERENCE_LENGTH {
                continue;
            }
            if rl != ref_cigar_len {
                continue;
            }
            if !have_ref && bases == refh {
                ref_score = score;
            }
            seen.insert(bases.clone());
            ret.push(AsmHap {
                seq: bases,
                cigar: c,
                score,
            });
        }
        if !ret.is_empty() {
            // Remove the reference bases and re-add the reference haplotype
            // at the end.
            ret.retain(|h| h.seq != refh);
            ret.push(AsmHap {
                seq: refh.to_vec(),
                cigar: vec![(Op::M, refh.len() as u32)],
                score: ref_score,
            });
            have_ref = true;
        }
    }
    if !have_ref {
        // The result set always holds the reference haplotype.
        ret.push(AsmHap {
            seq: refh.to_vec(),
            cigar: vec![(Op::M, refh.len() as u32)],
            score: ref_score,
        });
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keys are equal exactly when the k-mers are, on both sides of one word
    /// (21 bases) and of the longest packed k-mer (42).
    #[test]
    fn kmer_keys_tell_kmers_apart() {
        let all = b"ACGTNacgtXR";
        for k in [1usize, 10, 20, 21, 22, 25, 41, 42, 43] {
            let base: Vec<u8> = (0..k).map(|i| b"ACGTN"[(i * 7 + i / 3) % 5]).collect();
            let mut kmers = vec![base.clone()];
            for i in 0..k {
                for &b in all.iter().filter(|&&b| b != base[i]) {
                    kmers.push(base.clone());
                    kmers.last_mut().unwrap()[i] = b;
                }
            }
            let keys: HashSet<Kmer> = kmers.iter().map(|m| kmer_key(m)).collect();
            assert_eq!(keys.len(), kmers.len());
            assert!(kmer_key(&base) == kmer_key(&base.clone()));
        }
    }

    /// The integer-key path finds the same repeated k-mers, in the same
    /// order, as comparing byte slices.
    #[test]
    fn non_unique_kmers_fast_path() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        let mut seen = Repeats::default();
        for _ in 0..2000 {
            let len = 1 + rnd(300) as usize;
            let alphabet: &[u8] = if rnd(4) == 0 { b"ACGTN" } else { b"AC" };
            let seq: Vec<u8> = (0..len)
                .map(|_| alphabet[rnd(alphabet.len() as u64) as usize])
                .collect();
            for k in [1usize, 2, 5, 10, 25, 42, 43] {
                let s = SeqForKmers {
                    seq: &seq,
                    start: 0,
                    stop: len,
                    is_ref: false,
                };
                let want = if len < k {
                    Vec::new()
                } else {
                    non_unique_slices(&seq, k)
                };
                assert_eq!(non_unique_kmers_with(&s, k, &mut seen), want);
            }
        }
    }

    /// Reads that follow the reference count in the same edges as when they are
    /// taken k-mer by k-mer.
    #[test]
    fn threading_along_the_reference() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        for _ in 0..200 {
            let refh: Vec<u8> = (0..60 + rnd(200)).map(|_| b"ACGT"[rnd(4)]).collect();
            let k = [4, 10, 25][rnd(3)];
            let reads: Vec<Vec<u8>> = (0..20)
                .map(|_| {
                    let from = rnd(refh.len() - k);
                    let to = (from + k + rnd(100)).min(refh.len());
                    let mut read = refh[from..to].to_vec();
                    for _ in 0..rnd(3) {
                        let at = rnd(read.len());
                        read[at] = b"ACGT"[rnd(4)];
                    }
                    read
                })
                .collect();
            let args = AssemblyArgs::default();
            let of = |seq, is_ref| {
                let stop = <[u8]>::len(seq);
                SeqForKmers {
                    seq,
                    start: 0,
                    stop,
                    is_ref,
                }
            };
            let graph = |along: bool| {
                let mut rt = RtGraph {
                    g: Graph::default(),
                    k,
                    args: &args,
                    kmer_to_vertex: HashMap::default(),
                    non_unique: HashSet::default(),
                    ref_source: None,
                    reference: &refh,
                    in_order: 0,
                    taken: Vec::new(),
                };
                rt.thread_reference(&of(&refh, true));
                if !along {
                    rt.in_order = 0;
                }
                rt.flush();
                reads.iter().for_each(|x| rt.thread(&of(x, false)));
                rt.flush();
                let edges = rt.g.e.iter().map(|e| (e.src, e.tgt, e.mult, e.prune_q));
                edges.collect::<Vec<_>>()
            };
            assert_eq!(graph(true), graph(false));
        }
    }

    #[test]
    fn equal_paths_leave_the_queue_in_the_order_of_java() {
        let mut queue = PathQueue(Vec::new());
        let mut order = Vec::new();
        let worse = [1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0];
        for (last, worse) in worse.into_iter().enumerate() {
            queue.push(PathState {
                score: -f64::from(worse),
                bases: Vec::new(),
                last,
            });
            if last == 6 || last == 8 {
                order.push(queue.pop().unwrap().last);
            }
        }
        order.extend(std::iter::from_fn(|| queue.pop()).map(|x| x.last));
        // What java.util.PriorityQueue gives for the same calls.
        assert_eq!(order, [1, 3, 8, 10, 11, 6, 7, 5, 4, 0, 9, 2]);
    }

    #[test]
    fn a_chain_becomes_one_vertex() {
        let mut g = Graph::default();
        // a -> b -> c -> d, with a second way from a to d.
        let v: Vec<usize> = [&b"AC"[..], b"G", b"T", b"A", b"CC"]
            .iter()
            .map(|x| g.add_vertex(x))
            .collect();
        for (from, to) in [(0, 1), (1, 2), (2, 3), (0, 4), (4, 3)] {
            g.add_edge(v[from], v[to], false, 7);
        }
        assert!(g.zip_linear_chains());
        let seqs: Vec<&[u8]> = g.alive().map(|v| &g.v[v].seq[..]).collect();
        assert_eq!(seqs, [&b"AC"[..], b"A", b"CC", b"GT"]);
        assert_eq!((g.n_vertices(), g.edges().len()), (4, 4));
        assert_eq!((g.in_deg(v[3]), g.out_deg(v[0])), (2, 2));
        assert!(!g.zip_linear_chains());
    }
}
