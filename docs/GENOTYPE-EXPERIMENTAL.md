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
describes the general mode and points here. Unknown options, duplicate/missing arguments and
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

## Explicit native Rust-pair input

`--rust-input-mode rust-pair` selects the separately validated merged schema
emitted by `CombineGVCFs --rust-input-mode rust-pair`. It does not change default
producer detection or admit this schema implicitly. Example:

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
  -R REF.fa -V MERGED.g.vcf -O NEW.vcf --create-output-variant-index false
```

The complete required native declarations (including Number/Type/descriptions
and GQ bands), one contig and exactly two sorted sample columns are validated.
No GATK command records are required or allowed in this mode; no original
provenance is fabricated. Source strings are schema declarations, not proof of
file authenticity. Altered declarations, mixed/original metadata and source-only
spoofing are rejected. The existing whole-record validator then checks contiguous
coverage, reference alleles, one heterozygous SNP contributor, reference evidence,
FORMAT cardinalities, AD/DP/SB and INFO/raw-MQ consistency before inference or
publication. FASTA descriptions are parsed; reference length is limited to 2000.
Existing byte/record/depth budgets remain. Explicit zero-depth site evidence in
this new profile remains unsupported; old DP0 paths are unchanged.

[Results](rust-pair-genotype-results.json): six saved ce09878 merge outputs
(three ordinary reference depths, both orders) match the complete frozen original
final data rows from e9916c1. Seventeen malformed-input and publication checks
pass, along with preservation of existing outputs and implicit-mode rejection
for all six positives. Headers remain truthful and are not claimed identical.
Run `python3 scripts/rust_pair_genotype_audit.py --out tests/work/NEW-pair-genotype`
after building `gatkrs`; the script requires saved approved fixtures and uses an
empty runtime PATH. No Java, BAM construction or caller rerun is used.

This verifies the **saved merged-product to final-VCF handoff**. Prior milestones
verified each single-sample product and merging separately. It is not a cold
three-command BAM-to-joint run in this milestone, nor general HaplotypeCaller,
CombineGVCFs or GenotypeGVCFs compatibility. Existing license and attribution
remain unchanged; no dependency changes.

A later [independent installed cold-run audit](THREE-STAGE-COLD.md) executes the existing narrow caller→merge→genotype commands on saved approved BAMs; earlier artifact-only evidence above remains distinct.

Later input-only extension: [bounded standard BGZF `.g.vcf.gz` with TBI](CORE-BGZF-INPUT.md) is accepted in these same profiles. Output remains plain text. Earlier plain-only evidence describes its original milestone.

Later output extension: [native BGZF output and independent indexing](CORE-BGZF-OUTPUT.md) is now verified for the same narrow profiles; preceding plain-only statements describe the earlier milestone.

Explicit later extension: [CSI-only input mode](CORE-CSI-INPUT.md) reuses structural validation with full scans. Default TBI-only admission remains unchanged.

New limited option: [indexed reference validation](GENOTYPE-INDEXED-REFERENCE.md), original merged producer only, <=16384 bases, complete streaming reference validation before absolute REF fetch. Old defaults remain unchanged.

Combined-option verification: [indexed reference with BGZF/CSI input and plain/BGZF output](GENOTYPE-INDEXED-CSI.md), including strict CSI EOF and failure guards.

Optional new-directory output: [native BGZF+CSI bundle](GENOTYPE-CSI-BUNDLE.md), with separate input-index selection and atomic directory publication.

Cohort bundle extension: [three/four/five-sample CSI output](COHORT-CSI-BUNDLE.md), reusing publication with unchanged input restrictions and statistics.
