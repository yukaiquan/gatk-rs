# Formal exact-reference block Caller: reverse strand

Base: `12f1f12fa3a7bf9bcbe74b9fb25524f01e03afa8`.
This addresses a reproducible admission gap, not a new likelihood model.

## Before, calculation proof, after

The unchanged artificial D2 BAM has 30 MQ60 full-M exact-reference reads: 16 flags
0 and 14 flags16. Its SHA-256 is
`39679a5f3f65c34b4dfd6bfb4ffd4f443b4338194f128534d5d6cc06d88034a9`.
Fresh Broad4.7.0.0 Caller at artificialHigh:900-1400 produces 20 reference rows.
The previous installed Rust formal Caller rejects the original BAM with
`sorted unique forward unpaired MAPQ60 single-M declared reads required`, no output.
Before changing that guard, the already-existing strand-aware replay calculation
was run from the same raw BAM and reference; its 20 data rows equal fresh Broad.
The earlier rejection is preserved in the result JSON and local logs.

BAM bases and qualities are supplied in alignment orientation. The shared kernel
validates the **whole** read sequence against reference, uses the actual reference
start and aligned qualities, and computes informative depth, PL, GQ and blocks.
It does not reverse-complement an already aligned record a second time. No strand
flag enters the reference likelihood formula, and no oracle fields are inputs.

The formal `HaplotypeCaller --rust-experimental true --rust-reference-only true`
block path now reuses that existing flag16 handling, while keeping its original
MQ60, BQ20..60, full single-M, exact-reference, unpaired, sorted/unique and resource
contracts. Only flags0 and16 are admissible; exhaustive testing covers all65536
flag values for both policies. BasePairs and the separate joint-reference entry
retain their prior forward-only scope. Default SNP calling is unchanged. Help
now states forward/reverse rather than forward only. No new CLI flag is added.

## Actual installed command validation

Freshly installed Rust and independently rerun Broad, same raw inputs/reference,
Caller `-L artificialHigh:900-1400 -ERC GVCF`, diploid default, plain output/index
disabled. Rust alone uses its existing opt-in/native producer switches.
Both A→D2 and D2→A orderings run all three formal commands, each downstream step
reading its own implementation's persisted output, never Broad input for Rust:

| Stage | Exact ordered scientific data rows |
| --- | --- |
| SNP Caller A | 22 |
| Reference Caller D2 | 20 |
| Combine, either input order | 22 |
| Genotype, either input order | 1 |

POS/REF/ALT, GT/DP/AD/GQ/PL, reference END/MIN_DP, QUAL and every INFO field
match. Only INFO key order is normalized, with no numeric tolerance. Sample name
binding and contig lengths are checked. Source headers, dates and command metadata
are implementation-specific and not claimed byte-identical. New whole-chain run
including Java and negatives took 10.35 seconds, not a performance benchmark.

Old A/FWD forward-reference three-command chain is freshly rerun in both orders:
all scientific rows match Broad and each Rust whole-file hash equals its previous
result. That regression took 9.98 seconds. Strict all-target Clippy and formatting
pass. The exhaustive flag test passes. Full fields, hashes, timings and before
errors: [public-reference-strands-results.json](public-reference-strands-results.json).

Negative requests mutate only task-owned artificial copies: late pairing(1),
secondary(256), QC failure(512), duplicate(1024), supplementary(2048) flags reject;
a mismatch on a reverse read, MQ59 and BQ19 also reject without output. Truncated
late gVCF records reject in both downstream tools, and all three existing-output
checks preserve bytes. Exact-reference validation is not replaced by trusting
source labels or read strand.

## Reproduce

Use fresh install/output directories, the locked existing artificial fixtures and
local pinned Broad jar; no downloads, raw fixture packaging or real data.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --debug \
  --root ../install-reference-strands-NEW --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/reference-contributor-v1 \
  --binary ../install-reference-strands-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --flag-negative-source ../evidence/reference-contributor-v1/D2.bam \
  --output ../evidence/reference-strands-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/public-forward-reference-v1 \
  --binary ../install-reference-strands-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/reference-forward-regression-NEW
../tools/cargo/bin/cargo test --offline --locked --lib strand_tests
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --check
```

Exact command arrays and logs are retained locally in
`../evidence/public-reference-strand-before-v1/` and
`../evidence/public-reference-strands-complete-v2/`. Rust runs with empty PATH.
The installed CLI example uses the same arguments documented in
[the formal SNP comparison](PUBLIC-SNP-CHAIN-COMPARISON.md), now with D2.bam and
its genuine newly emitted gVCF. No unsupported input is silently filtered.

Remaining unverified/general unsupported scope includes arbitrary CIGAR,
paired/secondary/supplementary/duplicate/QC-failed records, non-reference bases in
this reference-only mode, high-coordinate or polyploid public Caller, and general
cohorts. The bounded synthetic result is not a claim of full GATK compatibility.
