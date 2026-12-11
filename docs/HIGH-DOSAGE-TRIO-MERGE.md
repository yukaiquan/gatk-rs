# Native two-contributor high-coordinate trio merge

Base `e7a57437f1b55f22cdca32f2c4cf7fb9059ef8c1`. Local, isolated development
entry only; the public CLI, scientific calculations and old empty-trio
merge/final contracts are unchanged. Final genotyping of this new cohort is
not validated or enabled here.

The fixed artificial nonpathogenic continuous interval is
`artificialHigh:536871312-536872312`, with two separated SNPs. Inputs are the
actual native Rust Caller bundles for balanced six-ploid TWO (3/6), covered
six-ploid REF, and six-ploid DOSE2 (2/6). No Broad file is a Rust input.
The acceptance reruns Broad 4.7.0.0 Caller on all three original synthetic
BAMs, verifies its rows against the frozen per-sample results, and independently
runs CombineGVCFs for each permutation. These are actual new Java runs, not
predicted merge rows.

## Implementation

`merge_dosage_csi` uses the existing immutable compressed snapshots, full
sequential BGZF CRC/EOF validation and finite CSI layout association. Each
product is then independently regenerated from its matching original BAM/CSI
with the same single audited reference Session and compared byte-for-byte.
BAM, BAM CSI, compressed product and CSI bytes are rechecked before returning;
FASTA/FAI/dictionary/M5 and Session stability checks remain intact.

The isolated profile requires exactly one of each role. The two variant
contributors must have the same two SNP positions and REF/ALT, six-ploid
fields, complete coverage and supported source-specific replay. The covered
role must have no variant and positive reference evidence at each SNP. Existing
parsing rejects duplicate sample names. Reference block splitting, Number=G
projection, additive raw MQ/DP and scalar annotation medians reuse the existing
merge kernel without numerical changes. This is not just trusting a producer
label. The old APIs still reject the new dosage role.

## Run

```sh
cargo build --offline --locked --examples --bin gatkrs
PATH='' target/debug/examples/check_absolute_dosage_trio_merge_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" --csi \
  "$REF_FASTA" artificialHigh 536871312 536872312 \
  snps "$TWO_BAM" "$TWO_NATIVE/sample.g.vcf.gz" \
  covered "$REF_BAM" "$REF_NATIVE/sample.g.vcf.gz" \
  dosage "$DOSE2_BAM" "$DOSE2_NATIVE/sample.g.vcf.gz" "$NEW_DIRECTORY"
python scripts/high_coordinate_mixed/check_dosage_trio_merge.py \
  --fixture "$LOCKED_REFERENCE_FIXTURE" --dosage "$LOCKED_DOSAGE_ORACLE" \
  --bundles "$OLD_NATIVE_CALLER_BUNDLES" --dosage-bundle "$DOSAGE_NATIVE_BUNDLE" \
  --jar "$PINNED_GATK_JAR" --bin-dir target/debug/examples \
  --indexer target/debug/gatkrs --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib profile_tests
cargo test --offline --locked --lib development_csi_bundle
cargo test --offline --locked --lib isolated_snp_annotations
cargo clippy --offline --locked --all-targets -- -D warnings
```

The output is an atomic new directory containing `sample.g.vcf.gz` and its CSI.
Omit `--output-csi-bundle` for a new plain output file; native CSI inputs are
still mandatory. Native Rust writes and indexes with empty PATH; HTSlib only
reads the output. Linux exclusive directory publication is atomic visibility,
not guaranteed crash durability.

Three orders are tested: TWO/REF/DOSE2, DOSE2/TWO/REF, REF/DOSE2/TWO. Every order
matches all 41 Broad merge data lines byte-for-byte, not just normalized INFO.
The output sample order is DOSE2/REF/TWO. At both variants, DP=90 and
RAW_MQandDP=216000,60; contributor ADs remain 20,10,0 and 15,15,0, with each
original 28-entry PL vector preserved. The covered sample's seven reference
likelihoods are correctly projected to 28 entries. All three GT fields remain
six no-calls in this combined gVCF, as Broad emits; they are not final genotypes.
Decoded native output is also whole-file equal to separately generated Rust
plain output, including Rust metadata.

Tests cover END overlap queries, both SNP anchors, outside boundaries and the
inter-SNP reference interval; wrong CSI, damaged CRC, missing EOF, wrong replay
receipt, incorrect window, duplicate roles, index failure and existing targets
must not publish a new result or leave private staging. The old native empty
trio merge and final decode unchanged, and low-coordinate mixed SNP regression
remains matched. Exact results and hashes are recorded in
`high-dosage-trio-merge-results.json`; raw BAM/reference bytes are not in the
patch.

CSI checking here is bounded layout association after a complete sequential
read, not indexed random-access merging or proof of content identity. A
same-layout replacement sidecar may pass layout checks; independent BAM replay
binds accepted Caller data separately. This fixture does not establish arbitrary
contributors, additional dosages, overlapping events, indels or final joint
QUAL/AN/AC. Those remain separate verification work.
