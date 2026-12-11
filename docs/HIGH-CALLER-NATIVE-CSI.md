# Isolated native Caller gVCF bundles

Only three existing high-coordinate artificial six-ploid development producers gain
an optional output mode: `check_absolute_hexaploid_two_dev`,
`check_absolute_six_reference_dev`, and `check_absolute_empty_six_dev`.
Their scientific computation, admission, absolute coordinates and plain outputs
are unchanged. No public HaplotypeCaller option or downstream compressed-input
admission is added.

```sh
cargo build --offline --locked --bin gatkrs --examples
PATH='' target/debug/examples/check_absolute_hexaploid_two_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" \
  "$REF" "$TWO_BAM" artificialHigh:536871312-536872312 "$NEW_DIRECTORY"
```

Use the covered-reference or empty-reference development executable for its
corresponding verified raw BAM. Omitting `--output-csi-bundle` retains the old
plain gVCF interface. The directory contains exactly `sample.g.vcf.gz` and
`sample.g.vcf.gz.csi`. Matching native gatkrs is selected by explicit absolute
path, not PATH lookup. Rust writes BGZF and generates CSI; external tools never
generate these indexes in the acceptance.

The same existing atomic publisher now takes one of two fixed internal output
names, retaining `final.vcf.gz` for prior final VCF callers. It validates full
BGZF/CSI association and original decoded text in a private sibling stage before
Linux no-replace directory publication. This is atomic visibility, not promised
power-loss durability. Partial writes, failed/partial sidecars and malformed
indexes clean up staging without publishing a final pair.

```sh
python scripts/high_coordinate_mixed/check_native_caller_csi.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --caller "$LOCKED_RUST_CALLERS" \
  --empty "$LOCKED_RUST_EMPTY" --oracle "$LOCKED_BROAD_TRIO" \
  --bin-dir target/debug/examples --indexer target/debug/gatkrs \
  --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

The fixture and locked plain/Broad artifacts are required local prerequisites,
not included in this patch. Generation invokes the actual Rust Caller from raw
artificial BAM/CSI with empty PATH and one audited reference session per command.
Each decoded whole file must equal its locked Rust plain product; all data lines
must match the independently frozen Broad product. New plain runs also confirm
that the old interface has not changed.

HTSlib only reads the native bundles. Queries compare record overlap using
inclusive POS/END, not POS ownership. For every record they cover POS and END,
both neighbors, interior points and intervals spanning a boundary. Whole-window,
outside-window and an interval between the two SNPs are included. In particular,
the empty sample's single block starts at 536871312 and ends at 536872312: a query
strictly inside that block, away from POS, must return it. These queries demonstrate
reference-block indexing, not just variant-anchor indexing. EOF and no-clobber are
checked separately. Invalid empty input and an intentionally failing index process
must publish nothing; unit tests inject a partial gVCF sidecar as well.

This stage proves Caller product output interoperability with read-only HTSlib.
The subsequent [isolated merge acceptance](HIGH-CSI-TRIO-MERGE.md) covers complete
sequential BGZF input with CSI association for the same trio. This Caller-output
stage alone does not establish downstream support; no new Genotype compressed
Caller-input admission or random-access merge is claimed. It also does
not claim arbitrary event/ploidy support, actual crop data validation or complete
file identity from an external CSI. Existing low-coordinate SNP/deletion and
high-coordinate final-bundle regressions remain separate evidence.
