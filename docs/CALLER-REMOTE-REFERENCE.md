# Installed Caller: one SNP and one distant reference cluster

Follow-up: [the separately verified Genotype and cold three-step acceptance](GENOTYPE-REMOTE-REFERENCE.md) now consumes this narrow source. The stage-specific limits and results below describe the earlier increment.

Base: `f00167d573c7d692d116a40c8b45565339823cbf`. This is a Caller-only extension under the existing explicit experimental switch. No Combine, Genotype, compressed output, default behavior or sample-count contract changes.

## Root cause and bounded correction

The [previous differential](MULTISAMPLE-SEPARATED-DIFFERENTIAL.md) independently discovered one SNP in each of A and B, but also retained a distant exact-reference read cluster. Their local assembly likelihood matrices contained the correct local reads. The isolated-SNP all-read-count guard incorrectly required that matrix to include the distant reference-only reads too.

The new branch does not remove that guard generally. Before using a local evidence count it verifies:

- Exactly one discovered biallelic SNP, one active assembly region and one trimmed window, with the SNP inside the window and the window inside padding.
- Unique original read identities: trace membership, allele-evidence membership and actual reads spanning the SNP agree exactly.
- Every additional read is wholly outside active padding. Its bases have already passed the whole-BAM reference/mismatch check; all additional reads form exactly one connected cluster.
- Existing bounded unpaired single-M input and full-read/interval checks remain. This profile requires MAPQ60 and per-read uniform Q39 or Q40. No extra mismatches, indels, near-padding extra reads, or third reference cluster.

The existing assembly and PairHMM values, genotype calculation and annotation formulas are unchanged. All original reads still enter the existing whole-request reference-confidence calculation and one reference-block aggregation. Nothing is joined from separate requests. Actual coordinates, discovered windows and identities determine classification; no sample-name or fixture-coordinate conditions are used.

A distinct `gatk-rust-snp-remote-reference-development-v1` producer identifies the newly validated plain output. Existing downstream source validation is unchanged and does not enable this new producer. The installed help describes this boundary.

## Independent actual acceptance

The fixed entirely artificial non-pathogen BAMs and reference are those from the previous differential. Broad 4.7.0.0 reran from those BAMs, including debug assembly-region output. Rust independently consumed the same BAMs, with empty PATH, and used no Broad intermediate or final values as inference input.

| Sample | Broad active interval | Broad padded interval | Trimmed window | Complete matching rows |
| --- | --- | --- | --- | --- |
| A: left SNP, right reference | 638–712 | 538–812 | 655–695 | 31 |
| B: left reference, right SNP | 1438–1512 | 1338–1612 | 1455–1495 | 31 |
| C: left reference, right uncovered | none | none | none | 15 |

Both active assemblies use 24 reads. A's distant covered block includes 1414–1505; B's includes 614–706. Both retain the zero-depth 713–1406 gap. C retains zero depth from 713 through the request end 1750. Zero-depth gVCF blocks retain Broad's reference-block GT with DP/GQ/MIN_DP zero and flat PL; this is not a claim of a final called-reference genotype. Final joint calling is outside this change.

[Final installed evidence](remote-reference-caller-v2.json) includes all data rows, full FORMAT/INFO, exact commands and original source hashes. Equality is exact over every data line, not just variant fields; no INFO normalization or tolerance. HTSlib independently reads each generated file. Runtime/header metadata and truthful producer headers are not compared as scientific data.

Raw-read negative controls reject a cluster entering active padding, an extra remote mismatch, an insertion, a third disjoint reference cluster and a truncated BAM without any result. Existing-output attempts preserve bytes, and the default command remains disabled. The earlier unsuccessful differential and all old artifacts are preserved.

## Reproduce

From the source checkout, use a new output directory:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_caller.py \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-remote-reference-v2/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/remote-reference-rerun
```

The driver verifies existing fixture and jar hashes, runs actual installed commands, and fails on missing inputs or any field mismatch. Raw fixtures remain local and are not included in the patch. Evidence uses `$ROOT` for the local parent directory.

Regression evidence: [ordinary single SNP, 22 rows](remote-reference-old-single.json), [separated two-SNP three-stage chain](remote-reference-old-separated.json), and [both overlapping-pair cold chains](remote-reference-old-overlap.json). These use fresh Broad and installed Rust executions; no scientific results were substituted. `cargo test --offline --locked`: 421 passed, 0 failed, 8 existing ignored. `cargo clippy --offline --locked --all-targets -- -D warnings`: passed.

Still unsupported: arbitrary reference clusters, near/overlapping additional evidence, mixed events, wider qualities or mappings, new paired shapes, arbitrary multiple active regions, and downstream multi-sample/multi-site consumption of this source. The next independent step is checked Combine admission and per-site contributor switching; this acceptance does not establish it. No real data, species-specific tuning, remote write or deployment.
