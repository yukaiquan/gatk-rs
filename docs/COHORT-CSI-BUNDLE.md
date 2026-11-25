# Native three/four/five-sample CSI output bundles

The existing three-, four- and five-sample single-SNP GenotypeGVCFs profiles now
reuse the **same** `publish_result` → `publish_csi_bundle` implementation as the
two-sample profile. No alternate writer, index algorithm, genotype model or
annotation computation is introduced. This change adjusts only the explicit
option compatibility gates; validators still determine producer/sample/schema
admission before calling the shared publisher.

## Commands

Three samples: plain merged gVCF input remains mandatory.

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-three-sample true \
  -R reference.fa -V merged-three.g.vcf \
  --rust-output-bundle CSI -O NEW-three-result
```

Four/five samples: plain input or the already-supported BGZF/TBI/CSI input.

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-cohort-size 5 \
  -R reference.fa -V merged-five.g.vcf.gz --rust-index-format CSI \
  --rust-output-bundle CSI -O NEW-five-result
```

Use `--rust-cohort-size 4` for four samples. Omit input `--rust-index-format CSI`
for plain input or default TBI. Input index selection does not control output.
In bundle mode **omit** `--create-output-variant-index`; either true or false
conflicts and is rejected. Without bundle mode, the previous single-file command
still requires `--create-output-variant-index false` and retains its old behavior.

Every successful new directory contains `final.vcf.gz` and `final.vcf.gz.csi`.
The shared publisher stages both privately and makes one Linux no-replace
rename. Ordinary failure removes staged VCF/CSI, and an existing target is never
overwritten. Same-target concurrency has one winner. This is atomic visibility,
not fsync-backed crash durability; forced termination or failed cleanup can leave
a private stage. See [the common publication contract](GENOTYPE-CSI-BUNDLE.md).

Three-sample BGZF, TBI/CSI input, indexed-reference and rust-pair remain rejected.
Four/five-sample indexed-reference and rust-pair remain rejected. Sample count
must match the requested mode exactly. No six-sample admission or new SNP/ALT
shape is implied. The original/native cohort producer validators are reused,
including sample order, column widths and annotation evidence.

## Installed frozen-data validation

[Results](cohort-csi-bundle-results.json): 120 complete output bundles (24
three-sample/plain, 48 four-sample and 48 five-sample across plain/TBI/CSI), plus
three race winners. Inputs are saved original and native Rust merged files from
the independently verified three-sample and four/five-sample cohorts. All final
VCF data rows match their frozen original results exactly; hashes record each
source and complete expected data text. The harness passes only reference and
merged input to the installed command, never frozen expected values.

HTSlib executes 246 explicit CSI-path queries (variant and empty intervals).
154 guards cover existing bundles, malformed late records, missing sample
columns, duplicated names, write-limit failures, empty targets, conflicting
options, malformed CSI, forbidden three-sample compressed input, six-sample
requests and same-target concurrent output. All ordinary failures leave no
result or private stage. Execution uses empty PATH and `/tmp`, from a fresh
Cargo install prefix with warm caches.

Old three-sample CLI: 24 rows/67 guards. Old four/five CLI: 16 merges, 32 final
rows/88 guards. Old two-sample bundle: 27 bundles plus race winner, 56 queries and
43 guards. Rust all-target tests and Clippy pass; statistical code is unchanged.

```sh
cargo install --path . --locked --offline --bin gatkrs --root /absolute/NEW-install
upstream/csi-oracle-venv/bin/python scripts/cohort_csi_bundle_audit.py \
  --bin /absolute/NEW-install/bin/gatkrs --out tests/work/NEW-cohort-bundle
```

Requires existing approved frozen files; it does not generate BAM, run Caller or
regenerate the oracles. No previously refused experiment or other project is
changed.

## What still blocks native six-plus samples

The [6/12/32 artificial final-row evidence](ARTIFICIAL-JOINT-FINAL.md) validates
numeric inference and InbreedingCoeff under its explicitly artificial producer
contract. It is not unchanged native HaplotypeCaller provenance and cannot
justify widening these native CLI gates.

Before native expansion, evidence still needs to connect a legitimately sourced
six-plus native cohort to both complete original merged and final rows: sample
order, native reference-block boundaries and DP/MIN_DP, six-entry PL projections,
SB/raw MQ/RankSum contribution rules, and resulting QUAL/AF/MLE/depth statistics.
At ten or more usable founders, the already-tested IC kernel needs validation
at the actual native annotation stage, including absent/uninformative samples;
header count alone does not establish the threshold. Native source-schema
validation and bounded memory/record/sample contracts must also be tested at
the new counts. Existing artificial expected values must never be copied into
native output. No such expansion or fresh biological fixture is attempted here.
