# Explicit experimental GenotypeGVCFs

This opt-in command exposes the existing strict merged-file reader and inference
model. It is **not general GATK GenotypeGVCFs compatibility**.

```sh
cargo install --path . --locked --root /NEW/install
/NEW/install/bin/gatkrs GenotypeGVCFs --rust-experimental true \
  -R REF.fa -V MERGED.g.vcf -O NEW.vcf \
  --create-output-variant-index false
```

The exact options above are mandatory, once each, with a single `-V`. `--help`
alone prints the contract. Unknown options, duplicate/missing arguments and
dash-prefixed paths fail. Input names must end in `.g.vcf` or `.gvcf`; only local
regular UTF-8 plain files are read. Output is a new ordinary `.vcf`, never gVCF,
compressed output or stdout. Index output must be explicitly disabled; none is
created. Existing outputs, hard links or symlinks to inputs, dangling output
symlinks and existing output index sidecars are refused. No automatic overwrite.

## Input and inference contract

The complete bounded schema/record/evidence contract remains
[MERGED-GENOTYPE.md](MERGED-GENOTYPE.md): two sorted sample columns, one SNP, one
heterozygous contributor, one validated reference track, a single <=4096-base
ACGT reference, 1 MiB input, bounded records/lines/depth. Multiple sites, other
ploidies, indels, different evidence fields and unverified inference branches
remain rejected. Explicit zero-depth evidence is distinct from missing fields;
no depth, PL or genotype is guessed from another sample.

Exactly one `##source=CombineGVCFs` or
`##source=gatk-rust-native-combine-dev` declaration selects the original or Rust
schema **before** validation. Missing, duplicate, mixed or unknown producer
metadata fails. The entire corresponding schema and provenance envelope is then
validated; this is not parser fallback or a claim that provenance is authentic.
All records are validated and all inference completed before publication. The
original merged text is passed unchanged; it is never split into per-sample files.

The separate `gatkrs CombineGVCFs` experimental command can produce the input;
this command neither invokes it internally nor invokes Java/Python. Output
provenance remains truthful Rust metadata. Complete data-row matching does not
mean byte-identical headers or unrestricted compatibility. The existing Unix
no-replace staging preserves old files and cleans normal write failures. Crash,
power-loss and hostile directory replacement guarantees are not added.

## Installed acceptance

[Results](genotype-cli-results.json) cover 16 complete final-data-row comparisons:
four approved saved synthetic cases, both original input orders, and original
merged files versus outputs of the **installed** `gatkrs CombineGVCFs` command.
Every merge also matches all frozen original merged rows. Final sample order is
explicitly compared; covered reference, zero depth and reference gap cases are
included. Sources are hash-checked against the prior acceptance manifest.

Regression also passes 559 Rust tests (six existing ignored), all-target Clippy
with warnings denied, formatting, inventory drift checks, 16 old merged-input
comparisons/32 guards, eight old Combine comparisons/21 guards and 24 old profile
comparisons.

Thirty contract/publication checks include missing evidence, wrong/ambiguous
producer, reordered columns, late bad row, existing outputs and sidecars,
hardlink/symlink aliases, one-byte write-limit failure and racing publication.
Only saved synthetic files and diagnostic bad-field copies are used. No new
caller/BAM generation or rejected flat-tail overlap test is performed. Java was
not rerun; the oracle is the frozen pinned 4.7.0.0 result.

A fresh installation root and target directory were used with standard
`cargo install --path . --locked`; existing local toolchain/dependency caches
were retained, so this is not a cold-cache/network independence claim. Actual
installed Rust processes ran from `/tmp` with empty PATH, without Java/Python.

```sh
python3 scripts/genotype_cli_audit.py \
  --bin /NEW/install/bin/gatkrs --out tests/work/NEW-genotype-cli-audit
```

The script fails if the previously approved fixtures are absent; it never
regenerates them. The coverage matrix separates three `public_experimental`
commands from 12 `public_partial` commands and the independent workflow.
HaplotypeCaller now has a separate [isolated-SNP experiment](HAPLOTYPE-EXPERIMENTAL.md), not an integrated pipeline; zero commands are counted
fully implemented. Licenses, upstream attribution and dependencies are unchanged.
