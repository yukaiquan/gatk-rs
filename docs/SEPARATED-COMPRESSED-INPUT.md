# Separated two-SNP BGZF/CSI input to Genotype

This change extends one transport layer only. Installed Genotype can consume
an externally produced BGZF `.g.vcf.gz` and CSI for the already validated
`gatk-rust-native-combine-separated-dev` contract:

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
 --rust-index-format CSI --rust-check-csi-association true \
 -R reference.fa -V merged.g.vcf.gz -O new.vcf \
 --create-output-variant-index false
```

Do not add indexed-reference for this branch. The original indexed-reference
region branch keeps its existing checks. Plain separated input still works
without these transport options. No new scientific profile, compressed final
output, shared-phase compressed input, or Combine compressed input is enabled.

The unchanged `core_gvcf_input::read_associated` / `csi_association::read_checked`
path reads each input/index through bounded Rust readers, validates the complete
BGZF stream including CRC/EOF, records actual virtual offsets and REF/END spans,
and checks CSI record/chunk layout. The returned decoded text is then fully
validated by the existing separated merged-input validator before inference or
publication. No second full decompression or external executable is introduced.
The compressed, decoded and index budgets remain 1 MiB each.

This remains sequential whole-file reading, not indexed interval genotyping.
CSI layout association is not content identity: same-layout substitution may
pass. It also is not a guarantee of arbitrary external index query correctness.
The independent queries below establish the tested fixture's overlap semantics.

## Actual experiment

Both sample orders use previously validated artificial Caller/Combine products.
The driver checks source rows against the saved results and records hashes.
HTSlib creates external BGZF/CSI inputs for Rust and BGZF/TBI inputs for Broad;
this tests external interoperability, not a claim that Rust created these files.
Broad 4.7.0.0 is freshly run on its own compressed merged records, with the same
reference and genotyping options. Rust never consumes Broad outputs.

* Both orders: decompressed input is byte-identical to its own plain source.
* Final plain VCF: two complete data lines equal both fresh Broad and prior Rust
  plain results, including all scientific fields. Compression bytes are not
  compared between implementations.
* HTSlib CSI queries check both SNP anchors, the interval crossing the gap,
  an interior reference-block position, whole window, both window boundaries,
  and the empty region immediately beyond the terminal END.
* Missing/wrong CSI, tail CRC corruption, missing EOF, omitted association,
  and an unsupported source with a valid index all reject with no output.
  Existing output remains unchanged.
* The preceding installed binary rejects this request at the old CSI association
  argument contract; the before report is preserved separately.
* Plain three-step two-order regression and its malformed metadata/record,
  reference, sample and no-clobber checks still pass. Strict all-target Clippy
  passes.

All inputs are artificial and non-pathogenic. These checks do not demonstrate
large-file scalability or general GATK compatibility.

## Repeat

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-separated-compressed"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_compressed_input.py \
 --fixture "$ROOT/evidence/separated-admission-replay-v2" \
 --case "$ROOT/evidence/separated-genotype-v2" \
 --binary "$ROOT/install-separated-compressed/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/separated-compressed-replay"
```

Output directory must be new. Missing or mismatching fixtures fail; Rust runs
with empty PATH. The JSON preserves exact commands, input hashes, query counts,
errors and elapsed time. See [scientific scope](GENOTYPE-SEPARATED-SNP.md).

Subsequent [native final BGZF/CSI bundles](GENOTYPE-SEPARATED-BUNDLE.md) reuse
this same input contract; plain output remains the default.
