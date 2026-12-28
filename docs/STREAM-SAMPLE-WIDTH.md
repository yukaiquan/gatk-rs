# Sample-column width in explicit streaming paths

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [indexed standard BGZF input](BGZF-STREAM-INPUT.md) now joins plain VCF in explicit streaming mode, with strict framing/EOF checks. Earlier plain-only statements below describe the preceding milestone; other option limits remain.

Only Linux `--rust-stream-output true` changes: SelectVariants sample projection and VariantsToTable accept at most **1024 input samples**, sharing one named budget. RustVcfWorkflow already propagates that option to both stages. This is an input-column budget, not a claim that 250,000 records establish large-cohort correctness. Default SelectVariants subset selection still caps input at 128; default VariantsToTable had no 128-sample cap and retains its previous total-output budget.

```sh
./target/debug/gatkrs RustVcfWorkflow \
  -V cohort.vcf -O new-results --sample S0000 --sample S0665 \
  --rust-stream-output true --include-id

# Independently export every sample, without first projecting to two:
./target/debug/gatkrs VariantsToTable -V cohort.vcf -O all-samples.tsv \
  -F CHROM -F POS -F ID -F REF -F ALT \
  -GF GT -GF AD -GF DP -GF GQ -GF PL --rust-stream-output true
```

Other compatibility restrictions are unchanged. Streaming workflow input is plain VCF; select a proper subset. It still rejects interval/filtration/true ALT-removal/known-sites combinations. Shared format validation checks **unselected** sample columns too. Wide selection remains ordinary final-VCF processing, not new BAM/gVCF or joint calling. Existing sample-name, allele and annotation restrictions apply.

## Independent evidence

[Results](stream-width-results.json) record the original pre-change binary: 128 samples succeeded, while 129 and 666 failed separately in both the workflow and unprojected streamed table. The new binary was compared against pinned GATK 4.7.0.0 at **128, 129, 666 and 1024 samples**, each with three artificial SNP records at positions 10, 20 and 30. Input sample columns are in descending order; the two retained samples are at opposite ends. Genotypes vary across columns/records and include phased calls and missing values.

For each width, a fresh original SelectVariants output matches the complete decoded workflow VCF including headers; original VariantsToTable matches the complete projected TSV. Two actual GATK indexed interval queries per width compare the Rust TBI with an independently generated original TBI. Separate unprojected tables compare **every** sample's GT/AD/DP/GQ/PL, with 645, 650, 3335 and 5125 columns respectively. Hashes and output byte sizes are recorded. The table-default output also matches the original, while explicit-false selection retains the old acceptance/refusal boundary. All native invocations use empty PATH; Java is only the oracle.

Both entrances reject duplicate input sample names, missing or extra last-row columns, invalid last-row GT in an unselected column, and 1025 samples. Ordinary failures leave no output/staging artifact; previously existing results are preserved. [Regression](stream-width-regression.json) separately verifies unchanged 1 MiB physical-line, 8 MiB metadata, 1024 requested-field and 64 MiB expanded-header budgets. The 64 MiB per-record-group budget remains unchanged. Wider samples still consume bounded allocation per record and can hit these other limits before the sample cap. This does not promise arbitrary formats, sample sizes or constant process RSS.

All 489 Rust tests pass (six ignored), Clippy and formatting pass. The existing default workflow retains 18 original/script comparisons, 10 guards and eight concurrent publisher races. The private result directory is still published once with no-replace semantics; no publication implementation changed. No dependencies, licenses, attribution or other repositories changed.

## Reproduce

Build the current debug binary, then use a new output directory and the recorded old acceptance evidence:

```sh
python3 scripts/stream_sample_width_audit.py \
  --out tests/work/width-new --old-baseline docs/stream-width-results.json
python3 scripts/stream_width_budget_audit.py --out tests/work/width-budgets-new
```

The audit generates all inputs itself. `--old-baseline` supplies historical acceptance only; it does not supply expected new VCF/TSV results, which are independently recomputed with the pinned jar. To regenerate old acceptance instead, build the preceding `59673d3` tree separately and run this script with that old executable at its documented `target/debug/gatkrs` location using `--capture-old`; then build current and run without `--old-baseline` against the same audit directory. Do not use an existing output directory for repeated verification.
