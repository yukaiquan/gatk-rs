# Installed plain Genotype for the validated paired-SNP/reference merge

The existing experimental `rust-pair` mode now independently validates the
`gatk-rust-native-combine-paired-snp-dev-v1` merged producer. A distinct producer
enum selects the exact declarations before parsing; there is no parser fallback,
source rewriting or relaxation of the older schemas. The complete persisted
Rust merged file is reopened and checked before the unchanged joint model runs.

This is restricted to the previously demonstrated diploid, nonoverlapping
proper-pair single-SNP Caller plus the existing covered unpaired reference
sample. It does not establish paired reference-only Caller, overlapping mates,
arbitrary paired evidence, multiple variants or other ploidies. Only explicit
`--rust-experimental true --rust-input-mode rust-pair`, plain input and ordinary
plain final VCF are admitted for this producer. Compression, CSI association,
indexed-reference/cohort/indel/distinct/shared modes remain rejected for it.
Default admission is unchanged.

## Actual independent final comparison

Inputs are the real saved outputs from [the installed paired Combine test](COMBINE-PAIRED-SNP.md),
which used actual Rust Caller outputs from original artificial BAMs. Input data
rows are checked against that verified report and whole-file hashes recorded.
Fresh Broad 4.7.0.0 Genotype runs consume their separate Broad merged files;
Rust never reads those to infer results. This round reruns independent Genotype,
not a fresh paired BAM-to-VCF cold run. Earlier Caller/Combine evidence remains
separately identified.

Both P-R and R-P input orders produce exactly one final row at artificialHigh:1169,
T→A. All scientific data bytes, including INFO order, match fresh Broad:

| Field | Actual matched value |
|---|---|
| QUAL | 557.91 |
| AC / AN / AF | 1 / 4 / 0.250 |
| Covered-reference GT/AD/DP/GQ/PL | 0/0 ; 30,0 ; 30 ; 90 ; 0,90,1343 |
| Paired SNP GT/AD/DP/GQ/PL | 0/1 ; 15,15 ; 30 ; 99 ; 566,0,566 |

These values are test observations, not constants added to the implementation.
All other INFO fields are included in exact row comparison. HTSlib reopens the
final VCF and verifies the sample-name/order mapping against Broad. Output
retains the truthful existing `gatk-rust-native-joint-dev` source. Header source,
descriptions and runtime metadata need not match Broad; no whole-file identity
claim is made. No probability, allele projection or annotation calculation changed.

Before this change, both installed Rust orders reject with explicit Rust-pair
producer mismatch. The distinct new input schema now shares strict whole-file
checks: declaration uniqueness/cardinality, two distinct sorted sample columns,
complete REF span against the supplied reference, contiguous normalized reference
blocks, single SNP/contributor, GT/PL/AD/DP/GQ consistency and covered reference.
Source declarations are not cryptographic evidence of a file's origin or BAM
identity. Invalid metadata and semantics are rejected independently.

Eleven installed negatives pass with no new output: missing/duplicate source,
bad PL cardinality, duplicate sample, wrong record REF, wrong reference sequence,
late invalid END, truncated last record, omitted experimental switch, bundle
request and existing target preservation. The preexisting native separated
three-stage chain also passes unchanged (two orders, plain equality, fresh Broad
rows, 54 CSI queries, 15 negatives and concurrent publication protection).
Strict all-target Clippy passes.

[Before rejection evidence](paired-genotype-before-results.json).
[Final comparison, hashes and exact commands](paired-genotype-results.json).
[Unchanged native chain](paired-genotype-native-regression-results.json).

## Reproduce locally

Set `ROOT` to the existing recovery workspace. Required synthetic fixtures are
not embedded in the patch; missing or changed fixtures fail the driver. Use a new
installation/output directory.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
  "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
  --root "$ROOT/install-paired-genotype-replay"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_paired_genotype.py \
  --fixture "$ROOT/same-alt-low" \
  --case "$ROOT/evidence/paired-combine-v2" \
  --binary "$ROOT/install-paired-genotype-replay/bin/gatkrs" \
  --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
  --output "$ROOT/evidence/paired-genotype-replay"
```

The installed invocation is `gatkrs GenotypeGVCFs --rust-experimental true
--rust-input-mode rust-pair -R REF -V MERGED.g.vcf -O NEW.vcf
--create-output-variant-index false`. Rust commands execute with empty PATH.
Nothing is pushed, uploaded, deployed or tailored to a species. The previous
Combine report's closed-Genotype result describes its earlier binary; this is
its separately verified successor, not a replacement of that historical evidence.
