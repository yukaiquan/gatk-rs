# Assembly candidate/read raw likelihood matrices (milestone 70)

`candidate_likelihoods::assemble_and_score` connects the validated fixed-pruning/complete-candidate stage to the existing GATK 4.7.0.0 EXACT Log10PairHMM(true) reference implementation. It returns the assembly result and candidate-major raw log10 P(read | candidate) matrix. Candidate/read base strings can be scored directly by PairHMM; candidate-to-reference Smith-Waterman alignment is not required for this numerical substage. It remains required in later caller/event workflows, which are not implemented here.

This is a developer/library bridge, not a HaplotypeCaller command or full PairHMMLikelihoodCalculationEngine output. The original high-level engine additionally prepares reads, normalizes likelihoods and filters poorly modeled reads. This API intentionally requires explicit prepared inputs and returns the raw matrix before those operations. It does not silently replace or approximate those missing steps.

## Input and result contract

The assembly inputs retain all ASSEMBLY-PATHS.md restrictions: one anonymous sample, usable uppercase ACGT sequence segments, unique per-sequence k-mers, no cycles/source reuse, fixed-threshold pruning and at most 256 complete candidates. Assembly segments and scoring reads are separate explicit inputs; the library does not infer which reads belong to an active region or whether an assembly segment matches a particular scoring record.

Each PreparedRead supplies oriented bases and four raw integer Phred arrays after any required clipping/PCR/quality processing: base quality, insertion-open, deletion-open and gap-continuation. Nothing is imputed. Read bases are uppercase ACGTN, length 1..4096; base qualities are 0..254, gap qualities 0..127 and all four arrays must match read length. Missing quality 255 is rejected. The pre-existing clipping/capping helpers may be used by a caller within their documented domains, but this bridge does not automatically apply them or supply PCR/DRAGstr correction.

The returned log10_likelihoods[candidate_index][read_index] corresponds to the returned candidate vector and original prepared-read order. Duplicate reads remain separate columns. The reference candidate remains included through the assembly contract. Graph support scores remain separate metadata: they are not added to PairHMM likelihoods or used as genotype priors. There is no normalization, minimum floor, poorly-modeled read removal, allele marginalization, genotype calculation or variant output. Negative infinity remains a valid zero-probability entry.

The known near-tie graph-score ordering difference documented in ASSEMBLY-PATHS.md persists. The 63 new matrix profiles happen to have no candidate-order differences; this does not fix the two differences reproduced by the broader assembly regression. Matrix tests match rows by candidate bases, never assume the original and Rust near-tie rank is identical.

## Preflight bounds and failure behavior

Require 1..128 scoring reads and at most 4096 candidate/read pairs. Each candidate must fit the existing PairHMM 4096-base limit, even though the graph-path module permits longer candidates. Each pair is limited to four million cells, and the whole matrix to twenty million cells. All prepared reads, candidate lengths, pair dimensions and aggregate work are checked before the first PairHMM evaluation. No candidates, reads or entries are silently dropped to fit budgets. Existing graph path/repeat/cycle/work failures propagate before a result is returned. The computation is serial, reusing the rolling-row PairHMM implementation without a cross-pair cache.

## Developer interface

`cargo run --release --example candidate_likelihoods` reads one region per invocation. The first TSV line contains k/reference/comma-separated-assembly-segments/fixed-pruning-threshold (`.` means no assembly segments). Following lines contain scoring-read-bases/base-qualities/insertion-qualities/deletion-qualities/continuation-qualities, with comma-separated integer arrays.

Output begins with reads/count/cells/count TSV metadata. Each remaining line contains candidate bases, graph score and comma-separated raw likelihoods in input read order. Input is limited to 8 MiB; all output is buffered until the complete matrix succeeds. Invalid/incomplete input or exceeded limits exits 2 without partial stdout. This protocol is not an upstream CLI contract and writes no files.

## Differential evidence

Run `python3 scripts/candidate_likelihoods_differential.py`. The hash-verified original JAR independently generates graph candidates using the existing original AssemblyPathsProbe, then original PairHMMProbe evaluates every candidate/read pair. The Rust bridge independently generates and scores its candidates. Tests require exact candidate sets/dimensions/cell counts, graph-score tolerance 1e-12, raw likelihood tolerance 1e-10 and exact zero-probability agreement. All fixtures are independently generated synthetic sequences; no original biological or pathogenic dataset is accessed by this runner.

63 matrix profiles cover 5318 entries and 2731152 DP cells. Maximum observed absolute log10 error is 1.7763568394002505e-15; all 14 negative-infinity entries agree. Cases include SNP candidates, simple raw insertion/deletion strings, N wildcard/zero quality, variable per-position qualities, high quality, changed graph support, permuted and duplicate scoring reads, 128 reads and the exact 4096-pair boundary (256 candidates by 16 reads). Tests independently check that graph-support changes do not alter the same candidate/read likelihood.

Sixteen invalid/resource cases preserve stdout, including missing scoring input, late malformed qualities, invalid alphabet, read/pair limits, a pair exceeding four million cells, aggregate work exceeding twenty million, a recombinant graph candidate longer than 4096, path overflow and repeated k-mers. Resource fixtures additionally assert the specific intended rejection reason. All 68 unit tests, formatting, strict Clippy and release build pass. Existing 425-profile assembly regression is rerun, retaining its two known near-tie order differences. Results and frozen hashes are in candidate-likelihoods-results.json and candidate-likelihoods-verification.json. This is affected-path regression, not a full caller audit or default AVX-engine equivalence claim.

## Remaining workflow and licensing

Active-region read/reference attachment, general read preparation/PCR models, reference alignment and event extraction, adaptive/multi-sample assembly, repeat/cycle/complex-indel recovery, likelihood normalization/filtering, allele marginalization, genotype priors/calling and gVCF/reference-confidence output remain incomplete. Candidate graph strings and their likelihoods are not called variants. Native BAI/CSI behavior is unchanged and not newly connected to a calling command.

Pinned Apache-2.0 source records are consolidated in candidate-likelihoods-source.json from the existing graph and PairHMM provenance. Source hashes were reverified. Upstream LICENSE/NOTICE and component-specific notices remain retained. New Rust integration, fixture runner and prior test adapters are independently authored; no runtime dependency, original implementation or external genomic data is added to the distributed repository. Original source/JAR and test-generated artifacts remain ignored.


## Later opt-in postprocessing

Milestone 71 adds `--fixed-postprocess CAP INCLUDE_REFERENCE ERROR_RATE` to the developer example and a reusable likelihood_postprocess module. The default raw matrix contract remains unchanged. See LIKELIHOOD-POSTPROCESS.md for precise flooring/filtering behavior and retained/rejected column indices; broader caller limitations above remain.
