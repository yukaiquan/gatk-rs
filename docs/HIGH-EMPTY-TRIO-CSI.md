# Native CSI output for the restricted artificial trio

The existing `check_absolute_empty_trio_genotype_dev` development executable now
accepts the same optional bundle form as its two-sample counterpart. Without the
option it still writes the same plain VCF. Public gatkrs command admission,
scientific computation, reference budgets and supported input roles are unchanged.

```sh
cargo build --offline --locked --bin gatkrs \
  --example check_absolute_empty_trio_genotype_dev
PATH='' target/debug/examples/check_absolute_empty_trio_genotype_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" \
  "$REF" artificialHigh 536871312 536872312 "$RUST_MERGED" \
  snps "$TWO_BAM" "$TWO_RUST_GVCF" \
  covered "$REF_BAM" "$REF_RUST_GVCF" \
  empty "$EMPTY_BAM" "$EMPTY_RUST_GVCF" "$NEW_DIRECTORY"
```

The native executable must be the matching built Rust gatkrs, supplied by absolute
path. Rust writes BGZF and calls its own IndexFeatureFile implementation with
`--rust-index-format CSI`; neither generation step searches PATH or invokes Java,
bgzip, tabix, pysam or HTSlib. HTSlib is used only by the independent acceptance
checker to read and query already generated files.

The output directory contains exactly `final.vcf.gz` and `final.vcf.gz.csi`.
Existing publication logic uses a private sibling stage, complete BGZF/CSI
association and decoded-byte checks, and Linux atomic no-replace directory
publication. It does not claim two separate file renames are atomic, power-loss
durability, macOS support or CSI content identity for arbitrary external files.
Write, index or validation failure removes the private stage. No partial final
directory is published and existing targets are not overwritten.

```sh
python scripts/high_coordinate_mixed/check_native_trio_csi_bundle.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --caller "$RUST_PAIR_CALLERS" \
  --empty "$RUST_EMPTY_CALLER_RESULTS" --oracle "$LOCKED_BROAD_TRIO" \
  --merge "$PRIOR_TRIO_MERGE_ACCEPTANCE" --downstream "$TRIO_PLAIN_ACCEPTANCE" \
  --bin-dir target/debug/examples --indexer target/debug/gatkrs \
  --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

The fixture directories are external prerequisites from the prior artificial
acceptances, not included in the source patch. The script checks the frozen
input/oracle hashes, runs three sample permutations with empty PATH, compares
whole decoded VCF bytes to independently saved Rust plain output, and compares
all data fields to Broad (INFO key order only). It verifies the third sample's
six no-calls and AN=12, BGZF EOF, two SNP anchors, adjacent bases, the empty gap,
request boundaries and the whole window using read-only HTSlib queries.

Two concurrent publishers must yield one winner with a complete verified pair.
Existing directories remain byte-identical. A truncated persisted merge and
an intentionally failing executable at the index stage must leave no target or
private staging residue. Unit tests separately inject partial writes, partial
sidecars and malformed indexes. Old pair and low-coordinate SNP/deletion
acceptances remain separate regressions; this is not a new biological fixture,
arbitrary trio support or a public production CLI.

See [plain finalization](HIGH-EMPTY-TRIO-FINAL.md) for the unchanged AF/AN mechanism
and [merge acceptance](HIGH-EMPTY-TRIO-MERGE.md) for exact input-bound replay.
