# Four-ploid reference confidence and blocks: internal stage

This extends 4ffe1979 with actual BAM-driven reference confidence for the same
locked artificial SNP fixture and guarded interval 900-1400. No default CLI or
producer admission changes. The example outputs an audit TSV, not a gVCF with
invented QUAL/INFO.

The implementation reuses validated SNP-flank read coverage and indel
informativeness. It does **not** use their diploid PL values. It independently
calculates five SNP likelihoods using the existing ploidy-aware activity kernel,
and five indel likelihoods with copy-count weights 0..4, informative depth capped
at 40. It chooses the less confident vector, then uses GQ bands, component-wise
minimum PL, rounded median DP and MIN_DP to form inclusive reference blocks.
A SNP coordinate gap always breaks a block. The current reuse also performs
unused diploid calculations to obtain the validated observations; this is not
an optimized reference-confidence pass.

Pinned Apache-2.0 source contract:
https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java
The scope remains prepared unpaired single-M reads and one discovered SNP on a
small ACGT reference. It does not generalize to arbitrary clipping, indels,
multiple samples, long references or other ploidies.

## Measured result

Broad 4.7.0.0 was independently rerun on the exact same reference and BAM with
`--sample-ploidy 4 -L artificialHigh:900-1400`; its 22 data rows reproduce the
previous oracle. Rust's 21 reference blocks match every start, inclusive END,
DP, MIN_DP, GQ and all five PL entries exactly. Covered, low-depth and zero-depth
blocks are all exercised; 900 and 1400 endpoints are preserved and the SNP at
1169 is excluded. No reference block spans the SNP.

The previous four-ploid SNP 15-entry PL/GT/GQ/AD comparison still passes.
Current Rust binary diploid output remains 22 byte-identical rows against its
own Broad diploid baseline; geometry/ploidy rejection and no-clobber pass.
Seven focused unit tests (two tetraploid, five existing reference-confidence),
format and strict all-target Clippy pass. Rejected short geometry emits no
partial TSV stdout.

The old SNP-stage report still lists reference blocks as outside **that
stage**; this new report establishes them separately, not a complete file.
Four-ploid SNP QUAL/INFO and full gVCF generation/publication remain unverified.
The next concrete step is the SNP AF/QUAL and annotation layer, followed by one
complete independently produced gVCF comparison; do not assemble an apparently
complete file with copied oracle annotation values.

## Reproduce

```sh
cargo build --offline --locked --example check_tetraploid_blocks_dev
python3 scripts/high_coordinate_mixed/check_tetraploid_blocks.py --fixture "$FIXTURE" --oracle "$SAVED_BLOCK_ORACLE" --checker target/debug/examples/check_tetraploid_blocks_dev --output "$NEW_REPORT"
cargo test --offline --locked --lib tetraploid
cargo test --offline --locked --lib reference_confidence
cargo clippy --offline --locked --all-targets -- -D warnings
```

The verifier locks BAM/reference/sidecars and the independent Broad file, invokes
Rust with empty PATH, and compares output afterwards. Rust is never passed an
oracle path. Reproduce Broad with the command in
TETRAPLOID-CALLER-LIKELIHOOD-STAGE.md and a new output path; metadata hashes can
change and must not silently replace the locked saved oracle. No raw artificial
fixture is in the code patch; no real organism data is used. Local only, no
push/upload.
