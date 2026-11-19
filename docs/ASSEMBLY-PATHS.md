# Fixed-chain pruning and bounded candidate paths (milestone 69)

`assembly_paths::prune_and_extract` connects the existing unique-kmer threading graph to fixed-threshold chain pruning and complete, bounded reference-endpoint candidate extraction. It returns the pruned graph and candidate base strings with graph support scores. These are unaligned graph paths, not called variants, assembled/realigned haplotypes or a complete HaplotypeCaller implementation.

## Pruning contract

The input domain remains READ-THREADING.md: reference first, one anonymous sample, unit-count usable ACGT sequence segments, unique k-mers within each sequence and no cycles or internal reference-source reuse. The API constructs its own validated graph; it does not accept arbitrary unvalidated graph structures. K is 2..31, reference k+1..4096 bases, each read at most 4096 bases, at most 1000 reads and 100000 total bases. Reads <=k are ignored as before.

Chains end at branches, joins or terminal vertices. A chain is removed only if every edge is non-reference and every edge's support is strictly below the supplied threshold (0..1000000). One reference edge or one sufficiently supported edge protects the whole chain, including weaker edges. Decisions use the original pre-removal topology, then isolated vertices are removed. In the supported single-anonymous-sample configuration, original pruning multiplicity equals total multiplicity after the sample is flushed; this does not generalize to multiple samples. Threshold zero preserves all edges. This is LowWeightChainPruner semantics, not adaptive pruning or a claim about the caller's complete default assembly configuration.

## Candidate path contract

Every path from the first reference k-mer to the last reference k-mer is returned, including recombinant combinations supported by graph connectivity even if no single input read contains the whole combination. Traversal stops at the reference endpoint even if non-reference extensions remain beyond it. The complete reference sequence must remain among the candidates. No requirement is imposed that the reference rank first.

Each path score is the sum of log10(edge multiplicity) minus log10(total outgoing multiplicity) at each traversed edge, with the original per-edge subtraction followed by path accumulation order. All outgoing edges contribute to the denominator, including dead ends that cannot reach the chosen endpoint. Scores are graph support scores, not read likelihoods or genotype probabilities. The graph's reference-edge flags remain exposed; no claim is made that the original KBestHaplotype.isReference flag is replicated in candidate records.

Candidate collection is deliberately complete within a bound: if more than 256 reference-endpoint paths exist, the operation fails instead of silently selecting a top subset. Original GATK can return a requested top K; that mode is not implemented here. Saturating path counts are computed before enumeration. Iterative DFS avoids recursive stack depth and skips paths that cannot reach the endpoint, while retaining their denominator contributions. Candidate length is at most 10000 bases, total candidate bases at most two million and traversal work at most one million iterations. These stricter budgets produce errors, not truncated results.

Candidates are sorted by decreasing native f64 score and reverse lexicographic bases for exact score ties. **Near-tie ordering is not fully compatible with Java:** platform log10 rounding can exchange paths whose scores differ only at floating-point noise scale. Two of 425 tested profiles exhibit this difference, with maximum score error 8.881784197001252e-16. Tests require exact candidate sets, per-sequence score error <1e-12 and no order inversion beyond that tolerance. They do not waive candidate loss or a material ranking error. Downstream code must not treat the first path as a proven original-identical choice in a near tie. No score quantization or unreported ordering correction is applied.

## Developer interface and evidence

`cargo run --release --example assembly_paths` reads TSV fields k/reference/comma-separated-reads/fixed-threshold; dot denotes no reads. Each output row contains sorted vertices, sorted edges (source,target,multiplicity,reference-flag) and ranked candidates (bases,score), separated by tabs. This developer interface is not a GATK command. Maximum batch input is 8 MiB, 1000 profiles and one million input bases, with a 32 MiB output budget. Output is published only after the entire batch succeeds; unsupported or malformed input exits 2 without partial stdout.

Run `python3 scripts/assembly_paths_differential.py`. The independently authored adapter uses original ReadThreadingGraph, LowWeightChainPruner and GraphBasedKBestHaplotypeFinder directly from the pinned/hash-verified GATK 4.7.0.0 JAR. It compares the pruned graph exactly and matches candidates by base sequence for numeric comparison, recording the near-tie difference above. All input data are synthetic, not patient/pathogenic datasets.

425 profiles match pruned vertices/edges and 1829 candidate sequences, with 266 multi-candidate profiles. Cases include threshold equality, zero/high thresholds, partial support within a chain, reference protection including a weak terminal extension, disconnected paths, dead-end score denominators, exact ties, unequal support, seeded SNP bubbles, 256 complete paths and simple raw insertion/deletion paths. Indel examples test only sequence graph behavior, not alignment or complex indel reconstruction. An overflowing graph is rejected; the original oracle confirms at least 257 paths. Nine malformed/resource/unsupported cases preserve stdout. The existing 250-profile threading differential suite is rerun. All 66 unit tests, format, strict Clippy and release build pass. Evidence/hashes are in assembly-paths-results.json and assembly-paths-verification.json; this is targeted regression, not complete assembly validation.

## Remaining gaps and provenance

Adaptive and multi-sample pruning, repeated k-mers/cycles, dangling-end recovery, graph simplification, k-mer retries, complex indel reconstruction, top-K selection at scale, exact Java near-tie ordering, read/reference attachment from active regions, candidate alignment/scoring against reads and genotyping remain unsupported. Existing BAI/CSI and activity-region code are unchanged. This stage does not expose HaplotypeCaller or output variants.

Pinned Apache-2.0 source hashes are in graph-pruning-source.json. Existing upstream LICENSE/NOTICE and component-specific obligations remain retained. Rust, synthetic fixtures and the original-JAR adapter are independently authored. No runtime dependency or external genomic dataset was added, and original sources/JAR/generated classes remain ignored. The source fetch initially returned a transient HTTP 503; retry completed and every stored source hash was verified before publication.


## Later likelihood integration

Milestone 70 connects these bounded candidates to raw exact-log PairHMM matrices for explicitly prepared reads; see CANDIDATE-LIKELIHOODS.md. Graph ranking differences and broader assembly/caller limitations above remain.
