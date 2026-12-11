# Native CSI directory output for the two-SNP development finalizer

The existing restricted six-ploid, absolute-coordinate two-SNP finalizer can
optionally publish a new directory containing exactly `final.vcf.gz` and
`final.vcf.gz.csi`. It does not change calling thresholds, records, the plain
entry point or the public gatkrs command surface.

```sh
cargo build --offline --locked --bin gatkrs --examples
PATH='' target/debug/examples/check_absolute_two_snp_genotype_dev \
  --output-csi-bundle "$ABSOLUTE_GATKRS" --csi \
  "$REF" artificialHigh 536871312 536872312 "$MERGED_GVCF_GZ" \
  snp "$SNP_BAM" "$SNP_GVCF" reference "$REF_BAM" "$REF_GVCF" \
  "$NEW_DIRECTORY"
```

`ABSOLUTE_GATKRS` must be an absolute path to the matching build's native Rust
`gatkrs` executable. This explicit executable dependency is required because the
existing index builder lives in the command binary, not the reusable calling
library. The development example uses the existing Rust BGZF writer directly
and launches that native `IndexFeatureFile --rust-index-format CSI` using an
absolute path and empty PATH. It does not invoke HTSlib, bgzip, tabix, Java or
Python to generate output. No index algorithm is copied. `--csi` independently
selects checked compressed *input*; omitting it keeps plain input. Omitting
`--output-csi-bundle` keeps the old plain output file behavior.

A private mode-0700 sibling staging directory receives the VCF and CSI. Only
success after full native BGZF/CSI association readback and exact comparison
against generated text/compressed bytes can publish it. Existing Linux
RENAME_NOREPLACE directory publication provides one same-filesystem visibility
boundary. This is not two independently renamed files and is not a power-loss
or crash-durability guarantee. Ordinary errors remove the private stage; an
existing target is never replaced. Non-Linux publication stays unsupported.
The original 1 MiB compressed/decoded output budgets remain. Input biological
and replay contracts are unchanged. A CSI proves layout consistency only, not
authenticated file identity. The explicitly supplied indexer is trusted code,
not an authenticated producer merely because it has this filename.

## Verification

```sh
python scripts/high_coordinate_mixed/check_native_two_csi_bundle.py \
  --fixture "$LOCKED_FIXTURE" --caller "$RUST_CALLERS" \
  --downstream "$PREVIOUS_DOWNSTREAM_RESULTS" \
  --bin-dir target/debug/examples --indexer "$ABSOLUTE_GATKRS" \
  --output "$NEW_RESULTS"
cargo test --offline --locked --lib development_csi_bundle
cargo test --offline --locked --bin gatkrs bundle_tests
cargo clippy --offline --locked --all-targets -- -D warnings
```

The test uses the prior locked artificial Caller/merged files and final plain
VCFs; it does not synthesize replacement biological data or rerun Broad. HTSlib
only reads and queries the already generated native CSI. Both orders compare
all decoded bytes to the previously Broad-matched Rust final text, inspect the
canonical BGZF EOF, and query both >2^29 anchors, adjacent positions, window
endpoints and empty intervals. Two concurrent commands target the same new
directory; exactly one must win with a complete pair, leaving no stage. The
plain path is also rerun. Unit tests inject partial data writes, failed/partial
sidecar writes and invalid sidecars, and assert no final directory or stage.
Existing low-coordinate SNP/deletion regressions remain separate. This is a
restricted development interface, not general Caller, polyploid or oat support.
