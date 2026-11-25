# Four/five-sample BGZF and index transport

The existing explicit `--rust-cohort-size 4` / `5` core modes now reuse the
bounded gVCF BGZF/TBI reader, explicit CSI reader and native BGZF output writer.
The sample, SNP, evidence and reference contracts are unchanged. Three-sample,
region and rust-pair mode combinations remain separate and restricted.

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-cohort-size 4 \
 -R reference.fa -V A.g.vcf.gz -V B.g.vcf.gz -V C.g.vcf.gz -V D.g.vcf.gz \
 -O NEW.g.vcf.gz --create-output-variant-index false
gatkrs IndexFeatureFile -I NEW.g.vcf.gz
gatkrs GenotypeGVCFs --rust-experimental true --rust-cohort-size 4 \
 -R reference.fa -V NEW.g.vcf.gz -O FINAL.vcf.gz \
 --create-output-variant-index false
gatkrs IndexFeatureFile -I FINAL.vcf.gz
```

For CSI-only transport, add `--rust-index-format CSI` to **each** applicable
core and indexing command; all compressed inputs must have only their selected
`.csi` sidecar. Default compressed input selects `.tbi`. Two indexes, an `.idx`,
a missing selected index or an incompatible index are refused, never silently
chosen or used as fallback. Explicit CSI with plain input remains invalid.
The data is scanned completely after structural index validation. Neither mode
claims Rust source-index random access or full stale-index/data association
verification. Small-coordinate CSI acceptance is a Rust transport extension,
not long-chromosome caller or reference-model support.

Input compression must be standard BGZF with valid blocks/CRC and EOF. Ordinary
gzip is refused. Existing compressed, decoded and sidecar budgets remain 1 MiB
per file, with all pre-existing schema/record budgets. Combine BGZF output is
`.g.vcf.gz`; Genotype BGZF output is ordinary `.vcf.gz`, never gVCF. Outputs have
no automatic sidecar; IndexFeatureFile is a separate command. Publication protects
one file at a time, not an atomic data/index pair. Existing destinations or
sidecars are not overwritten. Plain baseline paths remain supported.

## Measured acceptance

[Results](core-cohort-bgzf-results.json) physically compress the previously
approved original cohort gVCFs without changing their decompressed bytes.
Four cohorts (four/five samples, single/two same-ALT contributors), first and
reversed source order, and TBI/CSI yield **16 full merged-row comparisons** and
**32 full final-row comparisons**. Both original and newly emitted native merges
are independently genotyped against frozen original final rows. Source and
reference hashes are checked unchanged; no new Java, caller or BAM executes.

Input indexes are produced by HTSlib through pysam 0.23.3; newly emitted merged
and final BGZF files are separately indexed by native IndexFeatureFile. **500
actual HTSlib queries** use an explicit index path, including `.csi` rather than
relying on a default `.tbi` lookup. Queries compare complete returned records for
full extent, first base, SNP, last base and empty interval. Native output indexes
are checked absent before indexing, so automatic creation cannot mask the test.

Eighty-four protection checks include overwrite; conflicting, absent and corrupt
indexes; ordinary gzip; missing EOF; bad CRC in the last data block after at least
one valid prefix block; write failure under RLIMIT_FSIZE; and concurrent output
publication. Tests cover each core command and each index mode. Failure snapshots
show no new output/temp files or changed existing files. Each race publishes one
complete winner. Success inputs remain unchanged; corruptions are separate
transport-only negative copies.

Plain cohort regression still passes 16 merges, 32 finals and 88 guards. Previous
three-sample, default two-sample and publication suites also pass. All-target Rust
tests: 562 passed, 6 ignored; Clippy with warnings denied passes.

```sh
cargo build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/core_cohort_bgzf_audit.py \
 --out tests/work/NEW-cohort-bgzf
```

The next sample-scale extension still lacks independently admitted evidence beyond
five samples; the explicit count/model guards are unchanged. No claim is made for
large cohorts, new sites, paired reads, longer references or wider annotations.
Dependencies, licenses and attribution are unchanged; no other repository or
historical user data is accessed.
