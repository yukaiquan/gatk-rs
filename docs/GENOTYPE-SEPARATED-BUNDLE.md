# Native separated Genotype BGZF/CSI final output

The already validated separated two-SNP profile now supports the existing
`--rust-output-bundle CSI` option. `-O` denotes a new directory with exactly
`final.vcf.gz` and `final.vcf.gz.csi`; omit `--create-output-variant-index`.
Default output is unchanged. Other Rust-pair producer kinds remain rejected
for this bundle mode.

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
 --rust-index-format CSI --rust-check-csi-association true \
 -R reference.fa -V combine-directory/merged.g.vcf.gz \
 --rust-output-bundle CSI -O NEW_DIRECTORY
```

The same complete scientific/input validation runs before the unchanged
`publish_csi_bundle` writer/indexer. The final result is calculated once and
published through the existing private staging directory. Atomic no-replace
publication is one directory operation, not two independent file renames.
This is supported Linux atomic visibility, not a power-loss durability claim.
No genotype, likelihood, annotation or coordinate calculation changed.

## Actual installed comparison

Only the previous fully artificial reference and native Rust Combine bundles
are consumed. Their decompressed whole files are verified against the saved
Rust plain merges, and data/index hashes are recorded. Broad 4.7.0.0 is actually
rerun on its own genuine Combine BGZF/TBI files for both input orders. Rust uses
its actual native BGZF/CSI input and generates the final BGZF/CSI with empty
PATH; HTSlib only reads these Rust outputs.

* Both orders: each final bundle has two records. Its complete decompressed file
  equals newly generated Rust plain output. All data lines equal fresh Broad and
  prior plain results, including QUAL/INFO, GT/AD/DP/GQ/PL and absent phase fields.
* Twelve interval queries on each implementation's output (Rust CSI, Broad TBI)
  agree at both SNP anchors, the gap, adjacent empty positions and full interval.
  Compression bytes and index formats are deliberately not equated.
* Existing data-only or index-only target directories, conflicting external
  index sidecar, corrupt BGZF and invalid CSI all reject without a published
  pair. Two concurrent processes have exactly one winner with a complete pair.
* A real initial failure was preserved: a pre-existing `TARGET.csi` did not
  prevent directory publication (it was not overwritten). Bundle-only preflight
  now rejects existing `.idx`, `.tbi`, or `.csi` siblings before reading input.
* Existing publisher tests inject failed indexing after data creation, partial
  index writes and invalid produced indexes; no target or staging remnants
  remain. Two tests pass; the unrelated ignored saved-producer probe is skipped.
* Old plain three-step and error-guard regression plus strict all-target Clippy
  pass. Default behavior and scientific scope remain bounded.

The tested index association checks layout, not content identity. Same-layout
substitutions cannot be claimed detectable. This is not general GATK, cohort,
multiallelic or large-reference compatibility.

## Repeat

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-genotype-bundle"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_genotype_bundle.py \
 --fixture "$ROOT/evidence/separated-admission-replay-v2" \
 --case "$ROOT/evidence/combine-bundle-final-v2" \
 --plain-case "$ROOT/evidence/separated-genotype-v2" \
 --binary "$ROOT/install-genotype-bundle/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/genotype-bundle-replay"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" test --offline --locked --bin gatkrs \
 core_gvcf_output::bundle_tests
```

Use a new output directory. Exact commands, input hashes, errors, comparisons,
query counts and concurrency outcomes are retained in results.json.
See [input scope](SEPARATED-COMPRESSED-INPUT.md).
