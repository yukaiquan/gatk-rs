# Number=G downstream acceptance after 8c02ceb

No production behavior change was necessary. This delivery records the actual installed downstream check, separately from the previous numerical API comparison.

## Installed file path

A fresh `cargo install --locked --offline --path . --root tests/work/number-g-installed --bin gatkrs` built the current binary. The audit ran from `/tmp` with empty runtime PATH; no Java/Python fallback is available to gatkrs. Python orchestrates the comparisons only.

Only the two previously approved `core-region-input-v3/extracted0.gvcf` and `extracted1.gvcf` files were consumed, with hashes checked against the existing frozen manifest. Every explicit source depth was positive and likelihoods nonflat. Outer missing tracks in the original merged files remain missing, not zero-depth records. The reference hash was checked as well. No files were transformed to evade a rejected shape.

Both source orders were passed to actual installed `CombineGVCFs --rust-experimental true --rust-region-input true`, followed by separately started `GenotypeGVCFs --rust-experimental true --rust-indexed-reference true` reading each new merged file. Genotype also separately read the two saved original merged files. Each used explicit `--create-output-variant-index false`, the frozen reference and a new plain output path.

Results: **2 complete five-row merges and 4 complete one-row final outputs** equal the frozen original data rows. Each entire produced file, including Rust headers, also equals the corresponding pre-sharing result from the earlier installed batch audit; those baseline files were hash-checked against its committed report. This does not claim Rust headers equal upstream GATK headers. All four repeated final-output attempts failed without changing existing files.

This is one approved single-SNP region fixture, two source orders and two merged producers. It exercises the common biallelic sample projection. It does **not** exercise the distinct four-allele merged-file parser, distinct ALT retention, or INDEL file admission. The optional 817589d artificial workflow was not rerun: it is not needed to establish this region result, and no additional file-level coverage is claimed.

## Same production functions, pure numerical regression

The audit compiles the actual remapping, retained projection and biallelic sample-projection functions both before sharing (`b9d333e8d8dce2dac4aa5b7969c91bdf84635340`) and after sharing, then compares their full returned values on **423** pure-index/PL-array cases. This includes both ALT orders, each retained ALT, two retained ALTs, NON_REF expansion, tie rejection and invalid retention order. Compared fields include GT, PL, AD, GQ and error results, not only the likelihood vector. No production algorithm is reproduced in the harness; pre-change source is extracted from the committed tree.

This closes the previous numerical report's narrower PL-only comparison, but does not substitute for a future approved four-allele whole-file regression. The independent merged-input inverse validator remains covered by compilation and the shared inverse-corruption unit test, not a new distinct-file execution. No clinical/general compatibility is inferred.

## Reproduce

```sh
python3 scripts/number_g_downstream_audit.py \
  --binary /absolute/fresh/install/bin/gatkrs \
  --out /absolute/new/audit-directory
```

[Machine-readable results](number-g-downstream-results.json) record binary/input hashes, complete output hashes and the numerical result hash. The script needs the approved local frozen inputs and the earlier saved batch outputs; it fails instead of regenerating missing evidence. No BAM, Caller, multi-site, explicit zero-depth file, or previously denied script is run. Defaults, biological admission and output behavior are unchanged.
