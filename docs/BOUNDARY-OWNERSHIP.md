# Boundary clipping and normalized ownership — milestone 98

The explicit library function `hard_clip_disjoint_indel_region` removes a whole short gap strictly outside the retained window. Only `GATK_RS_OWNERSHIP_DISJOINT_CLIP=1` in the ignored BAM audit uses it. Historical clipping APIs, default admissions, public commands and BAI/CSI behavior remain unchanged.

Validated `H?-M-(I/D<=32)-M-H?` reads either retain the whole gap with aligned flanks or retain a strict interior segment of one M flank. Bases and BQ/IQ/DQ are sliced in query coordinates; hard clips count removed query bases, not deleted reference positions. Touching-anchor/gap cuts and unsupported/no-overlap cases fail. This function clips reads; it does not re-anchor VCF alleles.

Three independent synthetic nonpathogen BAM/FASTA cases cover insertion/right-core SNP, deletion/right-core SNP and insertion/left-core SNP. Long indel-bearing reads span both overlapping padded regions. Their owning core retains the indel; the neighboring core removes the entire gap away from its boundary. Default and controlled GATK 4.7.0.0 complete commands compare cores, windows, candidate sets, prepared reads and CHROM/POS/REF/ALT/GT/PL/GQ/AD. Two candidates remain two per region. Existing candidate projection identity, observed-event completeness and unique-output guards remain active. Rust receives no original intermediate data or site hints.

## Original touching-boundary observations

For a read starting at 100:

| Input CIGAR | Window | Original start / CIGAR |
|---|---|---|
| 10M2I12M | 109–115 | 109 / 9H1M2I6M6H |
| 10M2I12M | 110–115 | 110 / 10H2I6M6H |
| 10M2D12M | 110–115 | 112 / 10H4M8H |
| 10M2D12M | 108–110 | 108 / 8H2M12H |

Original clipping may retain a leading insertion or advance past a deletion; it is not a universal variant re-anchoring rule. All these touching cases remain native refusals. The component report separately checks 24 admitted cases and eight refusals, including qualities, existing hard clips and both strands. Original no-overlap produces an empty read; this bounded API errors and expects overlap selection upstream.

## Normalization changes ownership

The recorded repeat insertion's raw anchor 449 normalizes to chr1:399 T→TA in native and original event-extraction components. The actual complete original active core is 407–492, with no final record in either configuration. A direct original AssemblyRegionTrimmer probe returns `NO_VARIATION` for that canonical event against this core.

Pinned source selects core-overlapping events before trimming; HaplotypeCallerEngine takes its no-variation branch when none remain under default optimizations. Genotyping also checks event starts against its active interval. This explains the observed no-call but does not prove automatic transfer to another region.

A counterfactual component core 350–406 retains position 399. It is not an observed complete-command region and is never supplied to Rust. Native owner changes remain errors without partial output. Original empty VCF is not counted as native support. Foreign indel candidates, candidate merging, touching cuts and ambiguous normalization remain unsupported.

## Evidence and reproduction

`boundary-ownership-results.json` records complete comparisons/refusals; `boundary-ownership-clipping-results.json` records original two-stage read and activity checks; `boundary-ownership-call-matrix.json` records exact fields; `boundary-ownership-normalization.json` separates actual and counterfactual core probes. `disjoint-clipping-results.json` records read-level fields. `boundary-ownership-regression.json` and `boundary-ownership-verification.json` record the rerun gates and hashes.

```sh
python scripts/disjoint_clipping_differential.py
python scripts/boundary_ownership_audit.py
python scripts/boundary_ownership_clipping.py
python scripts/boundary_ownership_evidence.py
python scripts/boundary_ownership_normalization.py
python scripts/boundary_ownership_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/boundary_ownership_verify.py
```

[Release gates](CALLER-RELEASE-GATES.md) map current test paths to public-command criteria. No HaplotypeCaller is released. Source/license provenance is in `boundary-ownership-source.json` and NOTICE; no new runtime dependency or redistributed upstream JAR/data.

## Recovery provenance

The first stage-98 workspace and logs disappeared during an environment disconnect. All 757 published files were restored through the authorized private GitHub connection, with individual blob checks and exact baseline tree `932be22abf7bb95195d1811b78b0bf50c2629df0` (remote `cebe764`). The uncommitted changes were reconstructed from the retained work record. This delivery requires fresh tests in the recovered environment; the interrupted run is not counted as completion. Recovery uses isolated Rust 1.90.0 and the same hash-pinned original JAR.
