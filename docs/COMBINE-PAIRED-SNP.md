# Experimental plain Combine: nonoverlapping paired SNP + covered reference

The recovered original worktree was clean at `6f33e54c`; its existing restoration
patch SHA-256 was rechecked before edits. No alternate checkout was created.

The installed `CombineGVCFs --rust-experimental true --rust-input-mode rust-pair`
now has a separate plain-only branch for exactly one
`gatk-rust-nonoverlapping-paired-snp-development-v1` producer and one existing
`gatk-rust-reference-only-development` producer. The latter is the already
validated unpaired covered-reference Caller, not a newly supported paired
reference-only Caller. Both actual Caller outputs are generated afresh from the
original artificial BAMs in the differential driver.

## Validation and unchanged boundaries

The new exact producer schema preserves the actual paired source label. It checks
all required declarations, duplicate/missing/unknown metadata, sample identity,
contig and length. Existing record validation checks every REF against reference,
contiguous blocks, equal complete intervals, GT/AD/DP/GQ/PL/SB cardinality and
normalization, annotation bounds and one heterozygous biallelic SNP. The partner
must provide positive-depth/confident reference coverage at that SNP. Plain-only
routing rejects mixed shared/separated profiles, compressed input, CSI input,
compressed output and bundles. Ordinary schemas and numerical code are unchanged.

These are declaration and semantic checks, not cryptographic proof that an
external file originated from a particular BAM. Broad products are comparison
artifacts only; the driver never supplies them to Rust computation. No source
label is rewritten to impersonate another producer.

The merged file has its own source:
`gatk-rust-native-combine-paired-snp-dev-v1`. GenotypeGVCFs remains closed to this
new source, verified through its installed CLI. No final genotyping or new
paired geometry is claimed. The Caller remains limited to its validated
nonoverlapping complete FR-pair single-SNP profile; mate overlap and malformed
pairs remain outside support.

## Actual differential and regressions

Fresh Broad GATK 4.7.0.0 and the new installed Rust binary ran Caller and Combine
with the same wholly artificial reference/BAM inputs and parameters. Rust ran
with empty PATH. Paired Caller: 40 data rows; existing reference Caller: 20.
Both input orders yield 40 merged rows, exactly equal to their independently
executed Broad order: all REF/ALT/END, GT/DP/AD/PL, INFO and reference blocks.
No INFO normalization or scientific-field exclusion was needed. HTSlib reopened
the complete Rust merged files. Runtime/header metadata are not claimed identical.

The old installed binary rejects both orders with
`Rust pair requires one SNP producer and one reference producer`; the first
failure is producer admission, not an observed numerical discrepancy.
[Before evidence](paired-combine-before-results.json) is retained separately.

Eleven negative runs cover missing/duplicate source, conflicting PL declaration,
truncated PL, late invalid END, truncated final record, wrong REF, repeated input
sample, existing output preservation, paired bundle rejection and Genotype
rejection. No new result is published on any failure. Original plain and native
separated three-stage regression passes (both orders, 54 CSI queries, negative
and concurrent publication checks); strict all-target Clippy passes.

[Fresh paired results and exact commands](paired-combine-results.json).
[Unchanged native-chain regression](paired-combine-native-regression-results.json).

## Reproduce

`ROOT` denotes the existing local recovery workspace. Original fixture hashes and
Broad jar hash are checked before execution. No raw BAM/FASTA is in the patch.
Use a new output directory; do not substitute missing fixtures.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
  --root "$ROOT/install-paired-combine-replay"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_paired_combine.py \
  --fixture "$ROOT/same-alt-low" \
  --paired-case "$ROOT/evidence/public-paired-boundary-v1" \
  --reference-case "$ROOT/evidence/public-forward-reference-v1" \
  --binary "$ROOT/install-paired-combine-replay/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/paired-combine-replay"
```

The actual merge command uses two `-V` plain Caller gVCFs, `-R REF`, `-O NEW.g.vcf`,
`--create-output-variant-index false`, the existing experimental switch and
`--rust-input-mode rust-pair`. No extra scenario flag is introduced. Nothing was
pushed, uploaded or deployed; previous commits and recovery artifacts are intact.
