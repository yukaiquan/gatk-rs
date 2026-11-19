# Synthetic experimental VCF examples

These three reference/alternate strings are independently generated test inputs, not biological samples. Each `.input.tsv` is consumed by `experimental_vcf sample_A 1000` to reproduce the paired `.vcf` exactly. Reference slice begins at syn:101; contig length is explicitly 1000. The VCFs are candidate-genotype demonstrations with absent annotations/confidence, not complete caller results. See ../../../docs/EXPERIMENTAL-VCF.md (from the repository root: docs/EXPERIMENTAL-VCF.md).

Validate with `python3 scripts/experimental_vcf_differential.py`; deliberate regeneration uses `--write-fixtures`. Project Apache-2.0 license applies to these independently authored synthetic fixtures.
