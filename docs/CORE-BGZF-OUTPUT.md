# Experimental core-command BGZF output handoff

The existing experimental CombineGVCFs profiles now accept a new output name
ending in `.g.vcf.gz`; GenotypeGVCFs accepts ordinary `.vcf.gz`, not gVCF output.
Both still require `--create-output-variant-index false`. Default text output
retains its prior implementation and semantics. The biological admission rules,
source schemas and input budgets are unchanged.

Compression reuses the native BGZF writer (32 KiB blocks, CRC/ISIZE and terminal
EOF) and existing protected single-file staging/publication. Both decoded and
encoded compressed-output buffers are limited to 1 MiB. The command validates
and computes the whole result before publishing. Existing destinations and
`.idx`, `.tbi` or `.csi` sidecars are refused; no sidecar is automatically created.
This is not atomic data-plus-index publication. IndexFeatureFile is an explicit
subsequent operation; its failure leaves the already published data file intact.
The normal failure cleanup and no-replace concurrency guarantees remain those
of output_pair; crash durability or hostile parent-directory replacement is not
promised. Non-Unix publication remains unsupported.

```sh
gatkrs CombineGVCFs --rust-experimental true -R REF.fa \
  -V A.g.vcf -V B.g.vcf -O NEW.g.vcf.gz --create-output-variant-index false
gatkrs IndexFeatureFile -I NEW.g.vcf.gz
gatkrs GenotypeGVCFs --rust-experimental true -R REF.fa \
  -V NEW.g.vcf.gz -O FINAL.vcf.gz --create-output-variant-index false
gatkrs IndexFeatureFile -I FINAL.vcf.gz
```

Use `--rust-input-mode rust-pair` on both core commands only when the separate
truthful Rust-producer schema applies. Input indices remain structural checks
with full scans, not indexed seeking or full index/data association validation.

## Actual acceptance

[Results](core-bgzf-output-results.json): 14 independently executed compressed
handoffs (eight original-source and six Rust-pair combinations, both input
orders) match every frozen original merged/final data row. Genotype reads the
new Combine BGZF output after a separate native IndexFeatureFile invocation;
no decompressed intermediary is substituted. HTSlib via the existing isolated
pysam 0.23.3 / samtools 1.21 oracle reads both outputs and independently creates
TBI indexes. Both HTSlib and native indexes pass 224 explicit region queries
including first/last, full coverage and empty intervals. All 28 outputs preserve
existing files. Sixteen additional checks cover wrong suffixes, pre-existing
sidecars, simulated write failure and publication races on both commands.
No automatic sidecars are present before the independent indexing steps.

```sh
cargo build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/core_bgzf_output_audit.py \
  --out tests/work/NEW-core-bgzf-output
```

The harness uses only saved approved synthetic gVCFs and frozen original rows;
it never creates BAMs or invokes HaplotypeCaller. Rust runtime PATH is empty;
Python/HTSlib is a test oracle, not a runtime fallback. Plain-path regression
updates replace the formerly rejected `.vcf.gz` suffix case with the still
rejected `.g.vcf.gz`, while the new positive compressed tests cover `.vcf.gz`.
The prior input transport and source-mode regressions remain required. This
is a narrow format-interoperability increment, not general GATK compatibility.
No dependencies, licenses, upstream attribution or other projects changed.
