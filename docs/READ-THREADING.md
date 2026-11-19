# Bounded unpruned read-threading graph (milestone 68)

`read_threading::thread_sequences` is an independent assembly foundation: it threads a reference sequence followed by already-selected usable read sequences, returns canonical k-mer vertices and directed edges with multiplicities/reference flags, and recovers reference bases by following the graph's reference edges. It is not local haplotype assembly, variant calling or a HaplotypeCaller command. Activity-region read selection is not yet connected to this API.

## Supported domain

The reference is added first with count one, followed by read sequences in supplied order with count one, in a single anonymous sample. The original ReadThreadingGraph default start policy permits any unique starting k-mer. Each sequence must contain no repeated k-mer internally; sharing a k-mer between different sequences, including identical reads, is allowed. Only uppercase ACGT is accepted. K is 2..31, reference length is k+1..4096, each read is at most 4096 bases, at most 1000 reads are allowed, and combined reference/read bases are at most 100000. Reads of length <=k are skipped, reproducing the original strict start-position bound, including the surprising exactly-k case. Empty read sequences are skipped.

This implementation has one vertex per distinct k-mer. It explicitly rejects repeated k-mers within any input sequence, an internal occurrence of the reference-source k-mer in a read, and cycles in the constructed graph. Original GATK can duplicate vertices or retain graphs in parts of those domains; the Rust rejection is an intentional scope limit, not error parity. A bounded topological check runs before any graph result is returned. These restrictions exclude repeat-resolution behavior and reference-source duplication rather than silently merging them incorrectly.

Edge support includes the original backward-counting step from a read's first k-mer, up to k-1 predecessor edges, stopping at an incoming branch or suffix mismatch. Forward threading then increments existing edges or creates new edges. Reference edges retain their reference flags. Consequently multiplicities are not merely counts of full read k-mer transitions, and read encounter order can affect backward support at merges. The output preserves these semantics. Disconnected unique read paths remain in the graph under the default starting policy.

Only total multiplicity and reference flags are exposed. There are no per-sample pruning statistics, quality-based read segmentation, strand/alignment handling, clipping or activity-region read attachment. Input sequences must already be appropriate for assembly. The graph does not interpret indels or produce alignments: simple SNP bubbles are tested, while complex indel reconstruction, dangling-end recovery, graph simplification/pruning, repeat resolution, k-mer retries, candidate haplotype enumeration and scoring are not implemented. No result should be interpreted as a called haplotype or variant.

## Developer interface

`cargo run --release --example read_threading` reads TSV profiles with three fields: k, reference sequence, comma-separated usable read sequences (`.` means no reads). It writes the recovered reference, sorted comma-separated vertex labels, and semicolon-separated edges (source,target,multiplicity,reference-flag). The protocol is a developer probe, not a supported GATK CLI. The entire batch is validated and buffered before stdout is published; malformed/unsupported inputs exit 2 without partial stdout. Limits are 8 MiB input, 1000 profiles, one million combined bases per batch and 32 MiB output.

## Original comparison and regression

Run `python3 scripts/threading_differential.py`. The adapter invokes the hash-pinned GATK 4.7.0.0 ReadThreadingGraph.addSequence/buildGraphIfNecessary and BaseGraph.getReferenceBytes directly. It sorts original vertex/edge labels for comparison; no graph algorithm is reimplemented in the adapter. 250 synthetic profiles match exactly, including 32324 vertices, 32443 directed edges, edge support/flags and full recovered references. Inputs include reference-only and duplicate support, exact-k/short reads, internal starts/backward support, SNP forks and rejoins, changed encounter order, disconnected paths, k=2 and k=31, 4096-base reference and 1000 reads. Seeded SNP fixtures enforce positional k-mer uniqueness so their graph is acyclic by construction.

Fifteen invalid/resource cases verify explicit rejection and no partial stdout, including repeats, internal reference-source reuse, a cycle assembled across individually nonrepeating reads, alphabet, size and batch limits. This tests the bounded contract, not original error-message parity. All data are independently generated synthetic strings; no patient/pathogenic data are included.

All 64 unit tests, formatting, strict Clippy and release build pass. The existing posterior-to-region differential workflow is rerun, including its SNP evidence/BAM fixtures. Results and frozen hashes are in threading-results.json and threading-verification.json. This is targeted regression, not a full command or complete assembly validation audit.

## Provenance and next integration gaps

Pinned Apache-2.0 sources/hashes are recorded in threading-source.json. Existing upstream LICENSE/NOTICE and dependency-specific obligations remain intact. Rust, synthetic fixtures and original-JAR adapter are independently authored. No runtime dependency, original source/JAR or external genomic dataset is added to the repository. Oracle classes and original sources remain ignored.

The next integration work includes attaching trimmed/oriented reads and padded reference bases to active regions, then validating assembly preprocessing and graph transformations. Existing BAI/CSI support and SNP activity-region pipeline remain unchanged. This milestone is a graph-building substage, not an end-to-end BAM-to-haplotype assembler.


## Later graph processing

Milestone 69 adds fixed-threshold chain pruning and bounded complete reference-endpoint candidate extraction in ASSEMBLY-PATHS.md. The threading module itself retains the unpruned contract and repeat/cycle restrictions above; complete assembly remains absent.
