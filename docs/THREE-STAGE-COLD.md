# Independent installed three-stage acceptance

Implementation baseline: remote `86bdada`, local `3ae2b90`; this milestone
changes only the acceptance harness and documentation, not the algorithms or CLI.
The [recorded result](three-stage-cold-results.json) contains exact argv, input
hashes, binary hash, output hashes and source declarations for every stage.

## What actually ran

A new installation root and new compilation target were used with standard
Cargo `install --path . --locked --bin gatkrs`. The existing Rust toolchain and
Cargo dependency cache were used; this is **not** an empty-cache/offline build
claim. The install completed in release mode. The same installed binary then
ran from a new directory outside the repository with `PATH` empty.

For each reference depth 1, 3 and 8 and each input order, four independent CLI
invocations produced new files: isolated-SNP HaplotypeCaller, explicitly
reference-only HaplotypeCaller, explicit Rust-pair CombineGVCFs, and explicit
Rust-pair GenotypeGVCFs. Every stage consumed the specified saved input or the
new output of its immediate prerequisite; saved Rust gVCFs were not substituted.
There was no Java invocation, Python algorithm fallback, new BAM or modified BAM.
Python only orchestrated subprocesses and checked outputs in the test harness.

All six chains passed: **24 stage outputs, 108 total data rows**, exactly equal
to the corresponding frozen original single-sample gVCFs, merged gVCFs and final
VCFs. Combined/final expectations are the independently verified e9916c1
baseline. Four truthful Rust source declarations were checked; no GATK command
record was fabricated. Header equality with original GATK is not claimed.

Each of the 24 outputs was protected against a repeat invocation. Six additional
failures (missing BAM, missing explicit reference mode, missing merged input,
and write failure in each of caller/merge/genotype) failed without new artifacts.
All input hashes remained unchanged. No production wrapper or automatic fallback
was introduced; the existing default CLI contracts were not changed.

## Reproduce with saved approved fixtures

Choose fresh paths outside the repository; these examples must not already exist:

```sh
cargo install --path . --locked --bin gatkrs \
  --root /absolute/new-install --target-dir /absolute/new-target
python3 scripts/three_stage_cold_audit.py \
  --bin /absolute/new-install/bin/gatkrs --out /absolute/new-run
```

The harness requires the pre-existing approved fixture manifests and files and
fails if absent or hashes differ. It never regenerates BAMs or original outputs.
The exact commands for every four-invocation chain are recorded in the JSON.
For an individual pair, the command structure is:

```sh
G=/absolute/new-install/bin/gatkrs
"$G" HaplotypeCaller --rust-experimental true -R REF.fa -I SNP.bam \
  -L chr1:301-750 -ERC GVCF -O NEW-SNP.g.vcf --create-output-variant-index false
"$G" HaplotypeCaller --rust-experimental true --rust-reference-only true \
  -R REF.fa -I REFERENCE.bam -L chr1:301-750 -ERC GVCF \
  -O NEW-REF.g.vcf --create-output-variant-index false
"$G" CombineGVCFs --rust-experimental true --rust-input-mode rust-pair \
  -R REF.fa -V NEW-SNP.g.vcf -V NEW-REF.g.vcf -O NEW-MERGED.g.vcf \
  --create-output-variant-index false
"$G" GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
  -R REF.fa -V NEW-MERGED.g.vcf -O NEW-FINAL.vcf \
  --create-output-variant-index false
```

## Limits

This is a real cold artifact run of the narrow existing unpaired two-sample,
single isolated heterozygous SNP plus pure-reference profile. It does not establish
general GATK compatibility, real-data suitability, arbitrary depths, paired BAM,
multiple variants, indels, polyploidy or SNP-in-flat-terminal-block support.
Those rejected/unsupported paths were not exercised or changed. No original Java
oracle was rerun. No biological input or other repository was changed. Existing
LICENSE, NOTICE and source attribution remain unchanged.
