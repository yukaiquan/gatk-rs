# Associated BGZF/CSI input to separated Combine

The existing experimental separated double-SNP + covered-reference contract can
now consume two external BGZF Caller products with CSI:

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-input-mode rust-pair \
 --rust-index-format CSI --rust-check-csi-association true \
 -R reference.fa -V variant.g.vcf.gz -V reference.g.vcf.gz \
 -O new.g.vcf --create-output-variant-index false
```

The input option requires exactly the existing two-sample separated source combination,
two `.g.vcf.gz` inputs, and plain output. It cannot combine other cohort, region,
indel, distinct-ALT or bundle modes. Existing plain paths and default transport
are unchanged. It does not add compressed output or general multi-interval merging.

Both inputs use `core_gvcf_input::read_associated`, which returns the same decoded
text used for the existing strict source, sample, reference and record validation.
The unchanged bounded reader checks complete BGZF CRC/EOF and CSI chunk/record
layout including END, before any output is created. No partial header-only success
or silent missing-index fallback is introduced. There is one full decode per
input, not a second read to bind a separately parsed text copy.

This is sequential whole-file merging plus index-layout association. CSI does
not authenticate content identity; same-layout replacements may pass. No claim
is made that Rust and Broad accept identical index formats or that all external
CSI geometries have been verified.

## Actual installed differential

The previously tested artificial Caller products are rechecked against saved
rows and hashed. Each compression decompresses exactly to its own plain input.
The external files and indices are created by HTSlib for interoperability:
Rust is tested with CSI, Broad 4.7.0.0 with TBI. Broad reads its own genuine Caller
products; Rust reads its own. Broad Combine is actually rerun for both orders.
No oracle output is used as Rust calculation input.

* Both orders: all 33 merged data lines equal fresh Broad and previous plain
  results, including reference-block END, REF/ALT, FORMAT, PL/AD/DP and ordering.
* Sixteen independent HTSlib queries over the two Rust Caller inputs cover both
  SNPs, reference-block interiors, a cross-site interval, complete interval,
  terminal END and an empty interval immediately after it. Expected overlap is
  computed from POS/REF/END, not POS-only membership.
* Both input positions separately reject missing CSI, malformed CSI, CSI copied
  from the other sample, a changed contig with its own valid CSI, tail CRC
  corruption and missing EOF. Omitting association still refuses this compressed
  producer profile. No negative publishes output; existing output is unchanged.
* The old installed version's first error is the unsupported association option;
  the before report preserves that actual refusal.
* The prior plain three-step and malformed-data regressions pass; strict
  all-target Clippy passes.

No compression-byte identity between implementations is claimed. This is only
an artificial, low-coordinate, bounded diploid contract, not general GATK or
large-data compatibility. The output remains plain, so output CSI generation is
not part of this change.

## Reproduce

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-combine-bgzf"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_combine_bgzf.py \
 --fixture "$ROOT/evidence/separated-admission-replay-v2" \
 --case "$ROOT/evidence/separated-genotype-v2" \
 --binary "$ROOT/install-combine-bgzf/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/combine-bgzf-replay"
```

The result directory must not exist. Missing/mismatching fixtures fail explicitly.
Rust executes with empty PATH. Exact commands, file hashes, query counts and
errors are retained in results.json. See [merge contract](COMBINE-SEPARATED-SNP.md)
and [Genotype compressed input](SEPARATED-COMPRESSED-INPUT.md).

Subsequent [atomic CSI bundle output](COMBINE-SEPARATED-BUNDLE.md) is available
for this same source contract; the original plain output remains the default.
