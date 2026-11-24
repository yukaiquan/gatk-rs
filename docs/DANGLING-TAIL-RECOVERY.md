# Restricted dangling-tail recovery

Based on private main `22802a8`. This is an algorithm repair in the paired diagnostic, not paired caller admission or a full HaplotypeCaller implementation. No input sequence, FLAG, quality, mate metadata or candidate position is rewritten. Two-site joint integration and other repositories are untouched.

## First divergence and repair

The original graph class recovers dangling tails after threading; the previous Rust graph discarded those dead-end paths during reference-endpoint extraction. In the left-mate baselines a SNP has only10 downstream reference bases, insufficient for k=15 reconnection. The original assembly-debug VCF independently confirms the missing SNP. The previous +4/+5 synthetic tail controls establish the downstream k-mer boundary.

The new `prune_recover_tails_and_extract` follows a nonbranching path back to its reference divergence point, aligns path-suffix strings with pinned STANDARD_NGS 25/-50/-110/-6 and LEADING_INDEL, then adds a nonreference edge of multiplicity1 at the matching suffix boundary. It does not invent extension sequence or change the reads. Both full-region and trimmed scoring graphs use the same recovery in `diagnose_paired_assembly`. Candidate extraction still verifies acyclicity, reference preservation and complete bounded paths.

This implementation admits only ungapped path alignments and a reference-anchored nonbranching tail, minimum four edges, unique-kmer DAG and zero pruning threshold. Nonreference branching and gapped alignments explicitly fail. No head recovery, general indel recovery, adaptive pruning or repeat resolution is claimed. Existing reference-source, graph, path and PairHMM budgets remain; tail traversal is capped at1,000,000 steps and aggregate alignment work at2,000,000 cells, with the alignment's existing individual dimensions/cell limit. Ordinary unpaired callers and the default graph API still use the previous assembly behavior.

## Independent evidence

[Results and reproducible inputs](dangling-tail-results.json) contain128 original-JAR graph comparisons:108 deterministic random substitution/end-length profiles across k7/11/15, plus20 full/trimmed graphs reconstructed from the eight paired baselines and two tail controls. Vertices, edges and candidate base sequences match exactly.58 profiles add recovery edges. Candidate log scores have maximum absolute difference2.220446049250313e-16 (existing1e-12 score-comparison threshold); this is not a bit-exact score claim. Graphs with no recovery are also compared, not assumed equivalent.

Three additional original-observed shapes—short insertion, deletion and nonreference fork—are explicitly rejected by Rust, individually and after a valid batch prefix, with empty stdout. Nonzero pruning, repeated-kmer and malformed batches also reject. The full original/actual graph serializations remain in `tests/work/dangling-tail-graph3/results.json`; the checked-in evidence stores hashes, losslessly counted read sequences, candidates and added edges to avoid duplicating megabytes of unchanged graph edges.

All eight original variant-bearing paired BAMs are unchanged and now reach matrix computation. Their six PLs, AD, capped GQ, heterozygous GT and actual covered DP match pinned original gVCF FORMAT. The +4 and +5 tail controls also match those fields. Read identities, clipping slices and coverage are checked independently using pysam. Java is an oracle only; Rust diagnostic runs with an empty PATH. Seven invalid-pair cases and eight default caller absent/existing-output checks remain failures without partial output or overwrites.

This does not validate complete paired sample gVCF rows. QUAL/INFO/SB and variant-flanking reference blocks have not been integrated with the paired matrix identity. `isolated_snp_annotations` still keys metadata by bare QNAME and requires all reads to span the site. Those assumptions must be replaced and independently checked before opening a paired gVCF producer. Consequently no Rust paired merge/final VCF equivalence is claimed in this round. Overlapping, orphan and malformed pairs remain rejected; paired indexed access is not newly enabled.

## Reproduce and regressions

```sh
cargo build --locked --examples
upstream/csi-oracle-venv/bin/python scripts/paired_assembly_audit.py \
  --recovered --prepared tests/work/paired-single-snp-v1 \
  --cohort tests/work/rust-cohort-v1 --out tests/work/tail-paired-new
python3 scripts/dangling_tail_audit.py \
  --paired tests/work/tail-paired-new --out tests/work/tail-graph-new
```

Use the synthetic fixture preparation in [the paired baseline](PAIRED-SINGLE-SNP-BOUNDARY.md). Output directories must be new. The previous audit without `--recovered` documents pre-repair behavior and is expected to fail its historical failure assertions on the new implementation; use the explicit flag for the repaired diagnostic.

487 Rust tests pass, six remain ignored; strict Clippy and formatting pass. Existing regression: four uniform joint comparisons/56 guards; eight ordinary caller outputs,24 byte-identical reference outputs,266 NON_REF component comparisons/28 guards; paired foundation55 checks/18 guards. Only ordinary abstract synthetic inputs were used. No new dependencies or Java/Python runtime fallback.

## Provenance

Pinned upstream commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, GATK4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. Source hashes and Apache-2.0 attribution remain in [threading-source.json](threading-source.json) and [haplotype-alignment-source.json](haplotype-alignment-source.json). Consulted `AbstractReadThreadingGraph.generateCigarAgainstDownwardsReferencePath/mergeDanglingTail`, `SmithWatermanJavaAligner` and `AssemblyBasedCallerArgumentCollection` default STANDARD_NGS parameters (verified from the pinned JAR). Rust changes and oracle adapter are independently authored; LICENSE/NOTICE and retained upstream notices apply.
