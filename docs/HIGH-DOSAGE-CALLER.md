# High-coordinate 2/6 Caller development acceptance

Base: `f1b1ac1557da1186c62a7725d8dfe94a135ae641`. Local-only, artificial,
nonpathogenic input. Public CLI and the existing empty-third-sample chain are
unchanged. This is one independently generated sample, not a general cohort
or production validation.

## Input and independent oracle

Reuse the hash-locked deterministic large reference from
`make_unique_high_two_snp_oracle.py`: 2^29 ACGT prefix and seed-87405 unique
2000-base suffix. The new generator verifies the reference/FAI/dictionary
hashes and pinned Broad 4.7.0.0 jar before creating a new directory. It creates
DOSE2 raw BAM + CSI, not gVCF text: 60 single 110M reads, MQ60/BQ40,
staggered starts, 10 ALT and 20 reference observations at each of two separated
SNPs. No read spans both SNPs. The continuous requested interval is
`artificialHigh:536871312-536872312`; positions 536871612 and 536872081 remain
absolute in all input and output. New manifests record BAM/CSI/oracle hashes
and the exact Broad command. Broad outputs are comparison-only.

```sh
python scripts/high_coordinate_mixed/make_high_dosage_caller.py --fixture "$LOCKED_REFERENCE_FIXTURE" \
  --jar "$PINNED_GATK_JAR" --output "$NEW_ORACLE"
```

## Implementation and actual result

The first failure was the existing post-calculation balanced-GT guard. Its
behavior and diagnostic remain intact. A separate development function/example
uses the same candidate discovery, haplotype likelihoods, AF, annotation and
reference-confidence kernel, but admits only an independently computed 2/6 GT
at both separated events. It has a distinct truthful Rust source marker. It
neither supplies GT to the likelihood calculation nor edits computed fields.
No numeric formula, threshold, reference budget or public command changed.

The independent Rust plain result matches all **41 Broad data lines byte for
byte**: 2 variants and 39 reference blocks. Both SNPs have:

- GT `0/0/0/0/1/1`, AD `20,10,0`, DP30, GQ7, QUAL360.15.
- MLEAC `2,0`, MLEAF `0.333,0.00`, SB `10,10,5,5`.
- PL `365,11,0,7,30,81,812,381,30,25,43,90,820,400,55,60,103,830,425,90,120,843,460,150,860,520,890,1260`.

All 56 variant PL entries and all INFO/FORMAT fields match without tolerance
or key reordering. The 39 reference blocks are also byte-identical to the
previous balanced sample's blocks: coverage geometry is unchanged; allele
support and likelihoods are different. Expected values appear only in evidence
and documentation, never as Rust computation inputs.

## Reproduction

```sh
cargo build --offline --locked --examples --bin gatkrs
PATH='' target/debug/examples/check_absolute_hexaploid_dosage_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" \
  "$REF" "$DOSE2_BAM" artificialHigh:536871312-536872312 "$NEW_BUNDLE"
python scripts/high_coordinate_mixed/check_high_dosage_caller.py \
  --fixture "$LOCKED_REFERENCE_FIXTURE" --oracle "$NEW_ORACLE" \
  --bin-dir target/debug/examples --indexer target/debug/gatkrs \
  --output "$NEW_ACCEPTANCE"
cargo test --offline --locked --lib isolated_snp_annotations
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

The Python acceptance needs pysam; it only reads/query-checks Rust-generated
indexes. Rust runs with empty PATH and one full audited reference scan per
successful invocation. Native output is the existing atomic new-directory
`sample.g.vcf.gz` + CSI bundle. Decompressed whole-file bytes must equal the
new plain output, including the genuine Rust header. All 95 read-only HTSlib queries passed. Queries use record END
intersection, including reference blocks, not just POS.

The checker retains old balanced rejection of the new dosage, rejects balanced
input in the new profile, checks existing-output preservation and failed native
index cleanup. Publisher injected partial-write/sidecar tests remain in use.
Old low-coordinate SNP and deletion two-step regressions and the old native
empty-trio final are separately rerun; original artifacts are not overwritten.

## Deliberate stopping point

The third contributing sample is **Caller-only**. Existing trio roles require
one balanced SNP sample, one covered reference and one empty sample; neither
that contract nor the merge/genotype source admission is widened here.
No new three-sample joint QUAL/AN/AC or multi-contributor final comparison is
claimed. Next work must establish an independent Broad multi-contributor
Combine/Genotype baseline, then validate a new data-driven replay contract;
renaming this sample as `empty` or copying its source marker is not sufficient.
1/6, other geometries, shared-read events, indels and arbitrary dosage are not
validated by this acceptance. Same-layout external CSI is not a content-identity
proof. Native publication provides atomic visibility, not power-loss durability.
