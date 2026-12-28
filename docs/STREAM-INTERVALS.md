# Full-scan intervals in explicit streaming VCF processing

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [bounded streaming ALT trimming](STREAM-TRIMMING.md) now supports the existing verified allele projection with stable coordinate windows. Earlier trimming rejection below is historical; filtration/known-sites remain excluded.

Linux `SelectVariants --rust-stream-output true` now reuses its existing interval parser/resolver and record selector for repeated `-L`/`--intervals` and `-XL`/`--exclude-intervals`. Input may be plain VCF with a supported `.idx` or standard BGZF with a structurally valid `.tbi`. The existing indexing requirement is preserved; this is **full-file scanning, not input-index random access**.

`RustVcfWorkflow` maps `--interval`, `--intervals` or `-L` to inclusion and `--exclude-interval`, `--exclude-intervals` or `-XL` to exclusion. The newly exposed workflow exclusion options require explicit streaming. The previous default workflow, including its existing inclusion option, is unchanged. ALT removal, site/genotype filtration and known-sites remain outside the streaming workflow's supported intersection.

```sh
./target/debug/gatkrs RustVcfWorkflow \
  -V cohort.vcf.gz -O new-results --sample A --sample C \
  --rust-stream-output true --include-id \
  -L chr1:1-250000 -XL chr1:100-200

./target/debug/gatkrs SelectVariants \
  -V cohort.vcf.gz -O selected.vcf.gz -sn A -sn C \
  -L targets.bed -XL excluded.interval_list \
  -OVI false --add-output-vcf-command-line false --rust-stream-output true
```

Literal coordinates are one-based inclusive. Existing local uncompressed BED3–BED6 is zero-based, half-open; interval_list is one-based inclusive. The existing bounded parser handles union/overlap and coordinate subtraction; records whose reference span overlaps the remaining coordinates are selected once. Exclusion-only requests use the declared contig dictionary. Unknown contigs and out-of-range coordinates fail. Padding, intersection modes, remote/compressed interval files and all other previously unsupported options remain unsupported. Interval-file size/count and all streaming line, metadata, sample, field, record and index budgets remain in force.

## Validate first, then select

The visitor still traverses the whole source with no interval prefilter. It validates the record and all sample fields (including unselected columns) before applying the interval predicate. Consequently a malformed record outside requested ranges fails rather than being silently skipped. BGZF framing/CRC/EOF checks from the preceding milestone remain active through physical EOF. Plain interval preparation retains existing Tribble structural/count checks; BGZF uses existing TBI structural checks. Neither is a universal stale-index detector, and BGZF input offsets are never used to fetch only candidate chunks.

No whole-output collection is introduced. The existing header/one-record renderer writes to the private staged file, followed by the same output publication. Workflow selection, output TBI, validation, TSV and manifest stay inside the private directory until one no-replace publication. No partial or old-result overwrite occurs on normal failure. Crash cleanup and power-loss durability remain outside the guarantee.

## Evidence

[Acceptance](stream-interval-results.json) uses ordinary synthetic nonpathogenic VCF and fixed GATK 4.7.0.0. Twelve small cases independently compare direct streaming SelectVariants and complete native workflow results against full original VCF headers/data and TSV: plain and BGZF crossed with boundary/overlapping inclusions, exclusions, no-record ranges, BED subtraction, interval_list subtraction and exclusion-only requests. A short deletion beginning outside the requested range but overlapping it verifies reference-span rather than POS-only selection. Empty selection still produces a valid header-only VCF/index/table workflow.

The separate 250,000-record BGZF test selects positions 1–250000 and excludes 100–200, retaining **249,899** records. Complete VCF and wide-ID TSV match fresh original runs; three original indexed queries verify the newly generated native output index at the beginning, exclusion boundary and end. Empty-PATH debug workflow time/RSS and exact bytes/hashes are recorded in the acceptance JSON; this is one synthetic measurement, not arbitrary-cohort or random-access performance evidence. These tests exclude REF and IDS validation; they validate ALLELES/CHR_COUNTS.

A late invalid genotype outside the selected interval fails both direct selection and the workflow with no output. Unknown/out-of-bounds intervals and unsupported trimming/padding reject. Same-source selection is refused, old targets are preserved, and two concurrent complete workflows yield one winner. Default mode passes the existing 18 native/script/original comparisons, 10 guards and eight races. All 489 Rust tests pass (six ignored), Clippy/fmt pass. [Regression](stream-interval-regression.json).

## Reproduce

After building the debug binary, reuse the purely synthetic large input generated by `scripts/bgzf_workflow_audit.py` (not user data), then run:

```sh
python3 scripts/stream_interval_audit.py \
  --large-source tests/work/bgzf-workflow-verified/large.vcf.gz \
  --out tests/work/stream-interval-new
```

The audit generates its own small inputs and interval files and builds original input indexes. GATK is an independent test oracle; native commands receive empty PATH and call no Java/Python fallback. No dependency, license/attribution, pending BAM/gVCF entrance or other-project change is included.
