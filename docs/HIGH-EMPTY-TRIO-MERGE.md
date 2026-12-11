# Three real Rust Caller products: restricted absolute merge

This increment adds only a separate merge development entry. Final genotyping,
including the empty sample's AF/QUAL effect, is deliberately unchanged and untested
for this trio. The public CLI and previous two-product entry remain unchanged.

Roles are explicit and unique: `snps` (two independent balanced six-ploid SNPs),
`covered` (six-ploid exact reference), `empty` (whole BAM empty, six-ploid). The
window is one continuous 1–2,000-base absolute interval with a single matching
reference contig. It is not a general cohort or zero-coverage admission.

```sh
cargo build --offline --locked --examples
PATH='' target/debug/examples/check_absolute_empty_trio_merge_dev \
  "$REF" artificialHigh 536871312 536872312 \
  snps "$TWO_BAM" "$TWO_RUST_GVCF" \
  covered "$REF_BAM" "$REF_RUST_GVCF" \
  empty "$EMPTY_BAM" "$EMPTY_RUST_GVCF" "$NEW_MERGED_GVCF"
python scripts/high_coordinate_mixed/check_absolute_empty_trio_merge.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --caller "$RUST_PAIR_CALLERS" \
  --empty "$RUST_EMPTY_CALLER_RESULTS" --oracle "$LOCKED_BROAD_TRIO" \
  --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

Every actual saved product is bound to its raw BAM/CSI, reference and interval
by exact independent recomputation in one shared audited reference Session.
The existing pair validator runs unchanged for the covered pair; its intermediate
merged string is discarded, not used as input. The empty producer is separately
replayed. The shared merger consumes the original snapshotted product bytes,
validates full coverage, real reference bases, six-ploid fields and source-role
combinations, then checks input snapshots again before output. These are replay
consistency checks, not signatures or proof of the author's identity.

The new internal merge profile requires exactly one complete zero-evidence block
for the empty role, one covered reference at each SNP, and two validated SNPs.
PL expansion uses the existing Number=G projection, not constants for this
sample or coordinate. Depth and missing AD remain distinct. Names come from the
actual product headers and duplicate names fail, even with otherwise valid replay.
The implementation reuses boundary splitting and annotation logic; it does not
copy Broad merged records or concatenate single-site results.

The three permutations TWO/REF/EMPTY6, EMPTY6/TWO/REF and REF/EMPTY6/TWO each
produce 41 byte-identical data rows versus the independently frozen Broad
4.7.0.0 oracle. Header order is EMPTY6, REF, TWO. Every sample field is compared;
empty GT is six no-calls, reference PL width 7, SNP PL width 28, all empty PLs
and depth zero. One full reference audit is asserted per command. HTSlib reads
the plain output; this stage does not add native merged CSI output.

Negatives use a real independently generated empty Rust product with a duplicate
sample name, a changed END product, a mismatched BAM/product, a wrong complete
window and existing outputs. No failed result is published. Old pair and
low-coordinate SNP/deletion checks are separate regressions. See JSON evidence
for actual results. No trio final genotype, QUAL or AN claim is made here.
