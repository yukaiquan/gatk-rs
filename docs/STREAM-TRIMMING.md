# Bounded streaming unused-ALT removal

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Explicit Linux streaming SelectVariants and RustVcfWorkflow now accept `--remove-unused-alternates true` within the existing sample-subset, diploid FORMAT and bounded one/two-ALT SNP/short-indel contract. The existing Subset implementation still performs ALT retention, GT/AD/PL remapping, count/depth updates and suffix/prefix trimming. No variant calling or new allele types are introduced.

```sh
./target/debug/gatkrs RustVcfWorkflow \
  -V cohort.vcf.gz -O new-results --sample A --sample C \
  --rust-stream-output true --remove-unused-alternates true --include-id

./target/debug/gatkrs SelectVariants \
  -V cohort.vcf.gz -O selected.vcf.gz -sn A -sn C \
  --rust-stream-output true --remove-unused-alternates true \
  -L targets.bed -OVI false --add-output-vcf-command-line false
```

Input may be plain VCF or indexed standard BGZF under the preceding stream contract. Requests with intervals retain the appropriate plain `.idx`/BGZF `.tbi` requirement. Intervals match **input coordinates before trimming**: an input selected at POS 1 can legitimately be written at POS 4 outside the requested interval. Expression filtration and known-sites remain excluded from the streaming workflow. Other unverified fields/types and option combinations remain rejected.

## Owned stable window, bounded by density and bytes

The new streaming writer uses an owned-row form of the previously verified reorder window. For a projected POS `p`, the maximum 20-base right shift proves that future output cannot precede `p - 20`. Only pending starts strictly below that conservative frontier are written. A monotonically increasing ordinal preserves input order at equal output POS. Transition to a later dictionary contig flushes the preceding window; end-of-input flushes the last window. Nothing is globally sorted after full-file buffering.

At most **100,000 pending records** and **8 MiB pending serialized text including newlines** are retained, plus the existing bounded current/header buffers and heap bookkeeping. Either limit can reject dense input; the number of emitted records is not the window limit. The complete ordered contig dictionary has at most 10,000 entries. All input records, even those excluded by intervals, must be in dictionary/POS order; unknown/reentered/descending contigs or positions fail. Projected coordinates must remain in the same contig, within its length and within the verified 0–20-base right shift.

This explicit mode requires the ordering/dictionary contract even if no selected row eventually moves. That is narrower than the unchanged default implementation, which invokes its existing reorder only after detecting a real shift. Default whole-output budgeting and behavior are unchanged. Existing 1 MiB physical-line, metadata/field/sample and index budgets still apply. A finite text budget is not an exact process-RSS cap, and very dense/long-record windows can fail even when a sparse larger file succeeds.

The private staged writer may receive earlier windows before a later input error, but it is never published on failure. Workflow products remain inside the private directory until one complete no-replace publication. Existing-target, competing-publisher, crash-durability and process-kill limits are unchanged.

## Acceptance

[Results](stream-trim-results.json) distinguish six frozen original coordinate cases from new GATK 4.7.0.0 executions. The frozen cases cover crossing records, distant flushes and 2/3/4/8 same-coordinate records. Fresh plain/BGZF interval runs verify input-coordinate selection with right-shifted output beyond the interval; both direct selection and complete workflow VCF/TSV match.

The new sparse-window test contains **100,000 records on chr2 followed by chr1**, with repeated maximum-20-base shifts crossing unchanged records, equal-start ties and window transitions. Its **71,602,063-byte decoded VCF** exceeds the former 64 MiB output budget and exactly matches the fresh original. Complete **66,601,203-byte TSV** matches too. Four actual original Tabix queries compare native and original output indexes across both contigs and ends. Empty-PATH debug workflow measured **16.67 s / 9344 KiB peak RSS** for this synthetic input; no general production benchmark claim is made. The old nonstreaming command still rejects this input at its unchanged output budget.

[Regression](stream-trim-regression.json) additionally records four fresh complete VCF/workflow/TSV comparisons for retained deletion, insertion, REF-only and both-ALT output. A final malformed record after already flushed windows leaves no result. Independent 100,001-same-window-record and 8 MiB-text tests reject without output, as do descending source coordinates and dictionary-order violations. Concurrent workflows yield one complete winner; existing output stays unchanged. All 489 Rust tests pass (six ignored), Clippy/fmt pass, and the unchanged default reorder passes its six VCF and three workflow oracle rechecks plus dictionary/contig-budget tests.

All inputs are ordinary synthetic nonpathogenic final VCF. Validation in the new workflow examples excludes REF/IDS unless separately configured; ALLELES/CHR_COUNTS still run. No dependency, license/attribution, pending BAM/gVCF integration or other repository changed.

## Reproduce

After building the debug binary, generate the earlier synthetic baseline using `scripts/trim_order_audit.py` if needed, then use fresh directories:

```sh
python3 scripts/stream_trim_audit.py \
  --baseline tests/work/trim-order-final --out tests/work/stream-trim-new
python3 scripts/stream_trim_shapes.py \
  --baseline tests/work/trim-order-final --out tests/work/stream-trim-shapes-new
```

The jar is hash-checked against the upstream lock. Java is only the independent oracle; native runtime receives empty PATH. Historical rejection audits now reject trimming with unsupported padding/filtration instead of treating all trimming as unsupported.
