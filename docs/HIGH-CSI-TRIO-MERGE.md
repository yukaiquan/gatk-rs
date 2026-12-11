# Complete compressed-input trio merge, isolated development only

The existing development merger now accepts explicit `--csi` for all three real
Rust Caller gVCF products. The default remains plain. This is the same bounded
six-ploid two-SNP/covered-reference/wholly-empty trio, not new scientific admission
or public CombineGVCFs support.

```sh
cargo build --offline --locked --examples --bin gatkrs
PATH='' target/debug/examples/check_absolute_empty_trio_merge_dev --csi \
  "$REF" artificialHigh 536871312 536872312 \
  snps "$TWO_BAM" "$TWO_BUNDLE/sample.g.vcf.gz" \
  covered "$REF_BAM" "$REF_BUNDLE/sample.g.vcf.gz" \
  empty "$EMPTY_BAM" "$EMPTY_BUNDLE/sample.g.vcf.gz" "$NEW_MERGED_GVCF"
```

Each input must end in `.g.vcf.gz` and have its adjacent `.csi`; TBI/IDX ambiguity
fails. No shell decompression, HTSlib preprocessing, temporary plain input or
Broad intermediate is used. BAM/CSI and compressed gVCF/CSI bytes are captured
under existing 1 MiB per-file budgets. The complete native BGZF decoder now also
accepts an immutable in-memory reader; File-based callers retain their old APIs.
Data/index decoding is bound to these captured bytes, not a reopened mutable
stream. CRC, EOF, trailing bytes, decoded limits, virtual offsets and finite CSI
record association are checked before Caller replay. All input snapshots are
checked again before output; reference dictionary/FAI/M5 stability is unchanged.

One reference Session independently computes each actual raw-BAM Caller product
under its exact role and complete absolute window. The decoded product must match
that replay byte-for-byte, including source, sample name, ploidy and coverage.
The existing shared merger consumes the decoded captured input, not generated
replay evidence. Reference blocks retain END semantics including the empty
sample's complete block. No caller, likelihood, annotation or merge formula changes.

## Precisely what CSI support means

This path **fully reads sequentially**; it does not seek to only requested chunks.
It genuinely parses and validates CSI bin/chunk coverage against all scanned
record spans and virtual offsets, including END, and rejects the tested swapped
sidecars. It does not validate every possible CSI property (including loffset or
arbitrary query equivalence). Identical-layout replacements can evade layout
association: CSI is not a cryptographic content identity. Exact independent
Caller replay adds decoded-content consistency, not an authenticated producer
signature. No claim of random-access merging or arbitrary external index support
is made. Existing native min_shift/depth and comparison budgets remain intact.

```sh
python scripts/high_coordinate_mixed/check_csi_trio_merge.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --bundles "$NATIVE_CALLER_ACCEPTANCE" \
  --plain-merge "$PRIOR_TRIO_MERGE_ACCEPTANCE" --oracle "$LOCKED_BROAD_TRIO" \
  --bin-dir target/debug/examples --indexer target/debug/gatkrs \
  --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib vcf_index_stream
cargo test --offline --locked --lib vcf_csi
cargo test --offline --locked --lib absolute_empty_trio
cargo clippy --offline --locked --all-targets -- -D warnings
```

The three input orders compare each whole merged file against the old Rust plain
result and all 41 data lines against independent frozen Broad output. Negative
cases include swapped/missing CSI, CRC error, missing EOF, ambiguous sidecar,
wrong product/BAM binding, wrong complete interval, independently replayable
same-name empty product and existing output. No failed merged file is published.
The old plain trio and pair plus low-coordinate SNP/deletion paths are separate
regressions. Fixture files remain external prerequisites and are not in the patch.
That acceptance retained plain output. The subsequent
[compressed handoff](COMPRESSED-TRIO-CHAIN.md) adds optional merged BGZF/CSI and
isolated finalization of that persisted compressed merge.

See [native Caller output](HIGH-CALLER-NATIVE-CSI.md) for independent HTSlib END
boundary queries of these same input bundles; this stage does not replace those
queries with a claim that the merger itself performs random access.
