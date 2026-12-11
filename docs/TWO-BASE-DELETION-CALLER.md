# Bounded high-coordinate six-ploid 2 bp deletion Caller

Base: `214632d418a62d912c6ec4d1fcdfa09a87f7c50e`. This stage changes only the
isolated, audited single-deletion Caller. No public CLI, Combine, Genotype or
compressed-output contract is extended.

## Independent input and first stop

The preserved seeded, entirely artificial nonpathogenic migration reference is
hash-checked. A new deterministic BAM (seed 819273) contains 30 unpaired reads at
15 staggered starts: 15 full reference reads and 15 internal M2DM reads, MQ60/BQ40.
Its aligned reference span is 110 bases; deletion reads contain 108 query bases.
The anchor is selected from reference content with four distinct flanking bases,
not from an expected variant answer. In this case the actual event is CAT→C at
syntheticMigration:536872648, removing 536872649–536872650, within the original
536872376–536872876 request. The existing reference seed and contig are not changed.

Pinned Broad GATK 4.7.0.0 runs independently from this original FASTA/BAM/CSI and
emits 36 data rows. The unchanged Rust executable rejects `only full M or internal
M1DM accepted` after its reference audit and leaves no output. All commands, original
hashes and logs are retained locally. Broad data is a comparison oracle only;
it never supplies Rust input, expected fields or likelihoods.

## Implementation

The existing audited deletion adapter carries `(anchor, deletion length)` from
actual CIGAR geometry. It accepts only one consistent length of 1 or 2, validates
M sequence against the bounded reference, requires reads to cover both flanks,
and requires independent assembly to recover exactly the same normalized event.
The PairHMM, AF, genotype, rank-sum and annotation formulas are unchanged.

Event padding uses the actual end and still requires full audited context. REF,
anchor ALT and nonrepeat flank checks remain mandatory. Prepared reference reads
contain one gap placeholder per deleted reference base with no base quality.
The existing reference-confidence kernel excludes the entire called anchor/REF
span. Its shift scoring and query-length tail mask are reused; a checked subtraction
rejects insufficient ungapped context. No deleted position is counted as an M base
or covered by a fabricated reference block. The legacy one-base reference API
remains a wrapper with length 1; it still rejects a two-base gap.

Unit tests cover 2D span/padding, partial gap and 3D rejection, short ungapped
context, and preservation of the legacy one-base contract. A wider 3D, complex
CIGAR, repeats, inconsistent events, missing flanks and out-of-window evidence
remain unsupported. Balanced six-ploid 3/6 dosage is still required. This one
case is not evidence for arbitrary two-base deletions or general Caller support.

## Reproduce locally

Use new output directories. The existing artificial reference and pinned jar are
external local prerequisites, not packaged raw input files:

```sh
# Use the base executable here to reproduce the original guard rejection.
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_two_base_deletion.py \
  --fixture ../evidence/insertion-portability-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --binary target/debug/examples/check_absolute_six_deletion_gvcf_dev \
  --output ../evidence/two-base-deletion-NEW

export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_deletion.py \
  --fixture ../evidence/insertion-portability-v1 \
  --baseline ../evidence/two-base-deletion-v1 \
  --bin-dir target/debug/examples --output ../evidence/two-base-deletion-acceptance-NEW
../tools/cargo/bin/cargo test --offline --locked --lib deletion_tests
../tools/cargo/bin/cargo test --offline --locked --lib bounded_caller::absolute_window::tests
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --all -- --check
```

The checker first requests data rows only and compares every row before calling
the file publisher. It then checks the complete gVCF, HTSlib readability, 28 variant
PLs, seven block PLs, continuous reference-coordinate coverage, deletion span,
corruption/invalid CSI/3D rejection, and no overwrite. Rust runs with empty PATH.
Running the builder on a later executable records that actual behavior; it does
not pretend to recreate the base rejection.

## Measured outcome

All 36 Caller data rows match Broad byte-for-byte: one variant and 35 reference
blocks, with seven PLs in every reference block. The preceding reference block
ends at 536872647; CAT→C occupies the anchor and both deleted bases through
536872650; the next block starts at 536872651 and ends at 536872677. Sequential
HTSlib decoding confirms each coordinate is covered once. This is not a new CSI
random-access test or a claim of downstream 2D support.

At the anchor, QUAL=579.04; GT=0/0/0/1/1/1, AD=15,15,0, DP=30, GQ=8,
SB=0,15,15,0. INFO matches in full: BaseQRankSum=0.000, DP=30,
MLEAC=3,0, MLEAF=0.500,0.00, MQRankSum=0.000,
RAW_MQandDP=108000,30, ReadPosRankSum=-0.810. The complete NON_REF PL is:

```text
585,38,8,0,8,38,585,597,53,26,26,53,597,611,72,53,72,611,630,98,98,630,656,143,656,701,701,1260
```

Broad took 3.47 s; the original Rust guard took 40.60 s. New Rust rows took
40.73 s, complete publication 45.85 s; the final rebuilt executable reproduces
identical full-file bytes in 42.37 s. These include complete reference auditing
and concurrent regressions, not a performance benchmark. Final gVCF SHA-256:
`c33c1d25d6cf8dc822e9b5c3cd15abaae85d4cf249622fedfde8e245b4ad5961`.

Truncated BAM, invalid CSI and 3D reject with no output; an existing output is
byte-identical after rejection. The new short-gap unit test also rejects an
insufficient ungapped read span rather than permitting unsigned subtraction.
Full measured evidence and old-regression results are recorded in
[two-base-deletion-results.json](two-base-deletion-results.json).

Old regressions pass: high-coordinate 1D Caller 29 exact rows, 2I Caller 32 exact
rows, low-coordinate diploid deletion 22 exact rows, and six aggregate chains in
252.07 s (including overlap SNP/deletion, single insertion in both orders, dosage
and no-coverage). Their previous negative and native CSI checks pass. These old
oracles are preserved independent results, not Broad reruns in this stage.
Three deletion tests, four absolute-window tests and strict all-target Clippy pass.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_absolute_six_deletion_gvcf.py \
  --fixture ../evidence/high-snp-port-v1 --baseline ../evidence/absolute-six-deletion-boundary-v1 \
  --bin-dir target/debug/examples --output ../evidence/old-1D-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_insertion.py \
  --fixture ../evidence/insertion-portability-v1 --baseline ../evidence/two-base-insertion-v1 \
  --bin-dir target/debug/examples --output ../evidence/old-2I-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_deletion_gvcf.py \
  --fixture ../same-alt-low --baseline ../evidence/single-deletion-v1 \
  --bin-dir target/debug/examples --output ../evidence/old-low-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_aggregate_high.py \
  --fixtures .. --bin-dir target/debug --output ../evidence/old-aggregate-NEW
```

Subsequent isolated plain merge/final acceptance is recorded separately in
[TWO-BASE-DELETION-CHAIN.md](TWO-BASE-DELETION-CHAIN.md). The historical Caller-only
scope and evidence above are preserved.
