# Explicit streaming VCF workflow (Linux)

Update: [bounded DP/GQ genotype filtration](STREAM-GENOTYPE-FILTRATION.md) now supports optional downstream no-call conversion with a 128-sample limit. Earlier blanket filtration exclusions are historical; site filtering, known-sites and genotype-filter-plus-ALT-trimming remain excluded.

Update: [bounded streaming ALT trimming](STREAM-TRIMMING.md) now supports the existing verified allele projection with stable coordinate windows. Earlier trimming rejection below is historical; see the genotype update above for the narrower current exclusions.

Update: [streamed full-scan intervals](STREAM-INTERVALS.md) now support the existing literal/BED/interval_list inclusion and exclusion semantics. Earlier interval rejection below is historical; other unsupported combinations remain rejected.

Update: [indexed standard BGZF input](BGZF-STREAM-INPUT.md) now joins plain VCF in explicit streaming mode, with strict framing/EOF checks. Earlier plain-only statements below describe the preceding milestone; other option limits remain.

Update: [independent sample-width acceptance](STREAM-SAMPLE-WIDTH.md) raises only explicit streaming selection/table input to 1024 samples. Earlier 128-sample streaming limits below describe the preceding milestone; default subset selection still caps at 128.

`RustVcfWorkflow --rust-stream-output true` connects the existing bounded SelectVariants writer, native TBI builder, driving-VCF validator and TSV writer. It calls Rust code directly, without subprocesses or Java/Python at runtime. Defaults are unchanged; absent/false retains the former workflow and its whole-output budgets.

```sh
cargo build --release --locked
./target/release/gatk-rust RustVcfWorkflow \
  -V cohort.vcf -O new-results --sample A --sample C \
  --reference reference.fa --rust-stream-output true --include-id
```

Select a proper subset of the existing 2–128-sample input contract. The source must be plain `.vcf`; output is `selected.vcf.gz`, its native `.tbi`, `alleles.tsv` and `run.txt`. `--include-id` independently adds the ID column after AF, without changing default fields. The remaining columns retain the established workflow's sample ordering, GT/DP/GQ and split per-ALT AD semantics. `--show-filtered` retains its established meaning. Reference validation uses the existing FASTA/FAI/dictionary contract; absent reference explicitly excludes REF validation. IDS is excluded in this streaming slice.

The explicit mode rejects input compression, requested intervals, site/genotype filtration, true unused-ALT removal and known-sites resources before creating the work directory. These operations remain available only under their existing separate/default contracts; the streaming option does not extend them. False unused-ALT removal is equivalent to omission. Record, allele and annotation compatibility remains the existing SelectVariants subset, not arbitrary VCF/gVCF support.

## Memory, disk and publication

Input lines remain bounded at 1 MiB, metadata at 8 MiB; writer buffers and BGZF members are bounded. The TBI builder still caps records at 1,000,000, observed contigs at 100,000, aggregate names at 8 MiB, linear windows at 2,000,000, serialized index at 64 MiB and coordinates at 2^29. The table retains its 128-sample, 1024-field and 64 MiB expanded-header/per-record-group bounds. Reference loading and other existing format budgets remain unchanged. These are not an unlimited-scale or constant-RSS guarantee: index state grows within its explicit limits.

All intermediate files are created inside the workflow's private mode-0700 sibling directory. The index stage temporarily snapshots the compressed VCF on disk for its exact source recheck. Only after every stage and the manifest succeed does one Linux no-replace directory rename expose the complete result. Ordinary input, validation, write and publication failures remove the private directory and never replace existing/arriving targets. No VCF/TBI pair is independently exposed outside it. Disk space must accommodate the result and temporary index source; it is not pre-reserved. Crash/power-loss durability and cleanup after SIGKILL are not guaranteed. Concurrent mutation by another process running as the same user is not synchronized.

## Reproducible acceptance

Run the self-contained audit after building the debug binary; Java is solely the independent pinned GATK 4.7.0.0 oracle:

```sh
python3 scripts/workflow_stream_audit.py --out tests/work/workflow-stream-new
```

It creates 250,000 ordinary synthetic SNP records, three artificial samples and an all-A reference. Long distinct IDs exercise wide-table output rather than a narrow export that fits the old budget. It runs the actual Rust command with empty PATH, independently runs original SelectVariants → IndexFeatureFile → ValidateVariants → VariantsToTable, and compares the complete decompressed VCF (including header) and complete TSV. Four actual original indexed interval queries compare the new native TBI against an independently built original index, including the first/last records and a 16 KiB boundary.

The audit also compares absent/false/true modes on small input; rejects unsupported combinations; checks a malformed PL after 250,000 good records; injects a file-size write failure during the final table stage after the VCF/index have completed; and verifies old targets, concurrently arriving directories and competing complete publishers. No partial result or staging directory remains after ordinary failures. See the machine-readable results and regression report linked below for actual sizes, timing, peak RSS and checks; single-run debug timing is not a production throughput claim.

Measured debug run: **29.66 seconds, 9344 KiB peak RSS** for 99,028,390 input bytes. Complete decompressed VCF: **93,278,621 bytes**; complete TSV: **81,027,867 bytes**. The published BGZF is 1,722,968 bytes and TBI is 295 bytes. These synthetic measurements do not predict all input distributions. All 489 Rust tests pass (six ignored), Clippy/fmt pass, and the previous default workflow passes 18 original/script comparisons, 10 guards and eight races.

[Acceptance](workflow-stream-results.json) · [Default and Rust regression](workflow-stream-regression.json).

This is final-VCF processing only. No BAM/gVCF calling entrance, upstream algorithm, dependency, license or attribution change is included.
