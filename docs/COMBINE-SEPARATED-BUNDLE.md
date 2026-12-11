# Native separated Combine BGZF/CSI bundle

The existing `--rust-output-bundle CSI` option now supports the already validated
separated two-SNP Rust pair. `-O` names a **new directory**, not a VCF filename.
Omit `--create-output-variant-index` in bundle mode. The published directory has
exactly `merged.g.vcf.gz` and `merged.g.vcf.gz.csi`.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-input-mode rust-pair \
 -R reference.fa -V A.g.vcf -V R.g.vcf -O NEW_DIRECTORY \
 --rust-output-bundle CSI
```

For the previously validated compressed input path use both `.g.vcf.gz` inputs
and add `--rust-index-format CSI --rust-check-csi-association true`. Input index
selection is independent of output format. Other Rust producer combinations
remain rejected in bundle mode. The scientific model and default plain output
are unchanged.

Implementation reuses `publish_merged_csi_bundle` unchanged: native BGZF writing,
native index creation, staged index validation, and one no-replace directory
publication on the same filesystem. It does not pretend two separate file
renames are jointly atomic. This is atomic visibility on the supported Linux
path, not a tested power-loss durability guarantee.

## Actual installed evidence

Only previously locked artificial data are used. The test verifies decompressed
Caller input hashes. Broad 4.7.0.0 actually runs Combine twice using its genuine
Caller BGZF/TBI products and emits BGZF/TBI. Rust uses its genuine Caller products
and creates output BGZF/CSI with empty PATH. HTSlib independently reads output;
it never creates the Rust output index.

* Both sample orders, each with plain and associated CSI inputs: four bundles,
  each 33 records. Decompression equals its prior Rust plain **whole file**;
  every data line equals fresh Broad. Headers retain genuine producer metadata.
  Compression-byte equality with Broad is neither required nor claimed.
* Thirty-two HTSlib CSI queries cover SNP anchors, reference-block interior,
  cross-site interval, both endpoints, full interval and empty post-END region.
* Existing directory containing only data or only CSI, an external conflicting
  sidecar, bad input CRC and a parent path that is a file all reject without
  publishing a pair; existing bytes remain unchanged. Two concurrent installed
  processes produce one winner and a complete pair.
* Existing publisher unit tests inject index failure after BGZF creation, partial
  CSI writes and an invalid generated index. Both data and CSI are cleaned with
  no target or staging directory left. Two tests pass; the unrelated ignored
  saved-producer probe is not run.
* Prior compressed-input/plain-output two-order regression and strict Clippy
  pass. Output selection does not broaden source or event admission.

CSI layout does not establish content identity. The scope remains bounded
artificial diploid separated SNPs, not arbitrary GATK compatibility or large
reference validation.

## Repeat

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-combine-bundle"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_combine_bundle.py \
 --fixture "$ROOT/evidence/separated-admission-replay-v2" \
 --case "$ROOT/evidence/combine-bgzf-final-v2" \
 --binary "$ROOT/install-combine-bundle/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/combine-bundle-replay"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" test --offline --locked --bin gatkrs \
 core_gvcf_output::bundle_tests
```

The output must be new. JSON retains actual commands, comparisons, query counts,
negative errors, concurrent exit codes and timings. See
[input contract](COMBINE-SEPARATED-BGZF.md).
