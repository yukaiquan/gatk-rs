# Native CSI bundle for the isolated six-ploid deletion final

The existing development final example now optionally publishes a new directory
containing `final.vcf.gz` and `final.vcf.gz.csi`. It calls the existing Rust BGZF
writer, explicit native Rust `IndexFeatureFile` executable and staged association
validator. Both files become visible through the existing Linux atomic directory
no-replace publication. This is atomic visibility, not power-loss durability.
No scientific formula, public command admission or input profile changes.

The input remains the actual Rust persisted merge plus original artificial
BAM/CSI and Caller products, all checked by the existing exact replay and one
streaming reference audit. Broad files are comparison-only. This option is not
an arbitrary file compressor and does not admit new events or sample cohorts.

```text
check_absolute_six_deletion_final_dev --output-csi-bundle /absolute/gatkrs \
  REF CONTIG START END deletion BAM GVCF reference BAM GVCF MERGED NEW_DIRECTORY
```

Without the option, the original plain output remains unchanged. The indexer is
explicitly selected; it is not searched on PATH. The acceptance run uses empty
PATH for the Rust example and indexer. HTSlib only decompresses/reads/queries
finished output and never generates the tested CSI.

## Reproduce

Build with the existing offline toolchain and dependencies. `FINAL_EVIDENCE`
points to the preceding [plain-stage acceptance](ABSOLUTE-SIX-DELETION-FINAL.md)
with its local command/input bindings and locked output hashes. Those local
artifacts and raw artificial inputs are deliberately not included in the patch.

```sh
cargo build --offline --locked --examples --bin gatkrs
"$PYTHON" scripts/high_coordinate_mixed/check_six_deletion_final_bundle.py \
  --final "$FINAL_EVIDENCE" \
  --binary target/debug/examples/check_absolute_six_deletion_final_dev \
  --indexer target/debug/gatkrs --output "$NEW_RESULT_DIRECTORY"
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

Both input orders decode byte-for-byte to their previous Rust plain files and
match the independent Broad 4.7.0.0 final fields (INFO key order ignored). The one
TG→T record covers its two-base REF: querying the anchor or deleted reference base
returns it; querying the following base does not. Empty/boundary/whole-window
queries and canonical BGZF EOF are checked. No standalone `*` row is emitted.

The test also runs two concurrent publishers with one winning complete pair,
checks existing targets unchanged, and rejects truncated merge input, corrupt
original BAM CSI and failing indexer without final directories or private-stage
residue. Existing publisher unit tests inject partial write and sidecar failures
and malformed sidecars. CSI layout checks do not prove arbitrary content identity;
this development path separately binds its source products through exact replay.

Scope remains one artificial nonrepeat one-base deletion, two six-ploid samples,
original high absolute coordinates and the previously admitted bounded interval.
No production, general indel, other platform or public CLI support is implied.
