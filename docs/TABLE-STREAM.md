# Bounded plain TSV output for VariantsToTable

Update: from version 0.1.9 on, `VariantsToTable` writes every table record by record and has no size limit, with or without this option, on every system. The 64 MiB whole-table budget described below is gone. `--rust-stream-output true` still adds the other bounds of this page and never replaces an existing file.

Update: [independent sample-width acceptance](STREAM-SAMPLE-WIDTH.md) raises only explicit streaming selection/table input to 1024 samples. Earlier 128-sample streaming limits below describe the preceding milestone; default subset selection still caps at 128.

Update: [explicit RustVcfWorkflow streaming mode](WORKFLOW-STREAM.md) now propagates streaming under its documented parameter intersection. Workflow limitations below describe the preceding standalone milestone.

`--rust-stream-output true` is an explicit Linux Rust extension. It uses the existing renderer for field/sample ordering, missing values, FILTER selection, wildcard fields, genotype formatting, `-SMA`/`-ASGF AD` and moltenize. The ordered header and each complete input-record output group are written to the shared private temporary writer, instead of retaining all rows in one String. Complete input success precedes flush, file sync and no-replace publication.

```sh
./target/debug/gatkrs VariantsToTable -V selected.vcf.gz -O new-wide.tsv \
  -F CHROM -F POS -F ID -F REF -F ALT -F FILTER \
  -F AC -F AN -F AF -F DP -GF GT -GF AD -GF DP -GF GQ -GF PL \
  --rust-stream-output true
```

The target must be a **new plain `.tsv`** file. Existing files, symlinks and destinations arriving during processing are never replaced. `.tsv.gz`, `.txt` and other extensions are rejected in this mode to avoid mislabeled output. With the flag absent or false, the old 64 MiB whole-table budget and default output semantics are unchanged. RustVcfWorkflow does not automatically pass the extension, so no unrestricted large one-command workflow is claimed.

## Bounded input and expansion

BGZF input already used incremental decoding; there was no whole-file BGZF read to replace. This mode additionally wraps input with the existing **1 MiB physical-line limit**, including the newline, and limits metadata to **8 MiB**. Automatic field discovery replays its existing bounded header buffer. Compressed inputs still require the normal TBI checks, and input/reference/index association is not newly certified.

There are at most **128 samples** and **1024 requested/discovered fields before sample expansion**. Expanded header length is calculated before allocating its cells and must fit **64 MiB**. Each rendered source-record group (including split or molten rows) retains the existing **64 MiB** output bound; it is cleared after writing. Rendering helpers can hold bounded copies, so these limits are not an exact process-RSS guarantee. Disk writes use the existing **64 KiB buffer**. There is no total TSV-byte cap in this mode; available disk space and the remaining per-record/input/format bounds still apply.

The temporary writer is shared with the verified VCF path, but table completion does not invoke VCF-extension validation or BGZF encoding. Ordinary parse, render, write, sync or publish errors remove the private temporary and leave no new partial output. Process kill/crash may leave a private temporary; no crash cleanup, power-loss durability or multi-file atomicity guarantee is added. Concurrent input/directory mutation is not synchronized. The final TSV is independently published, not atomically grouped with VCF/TBI.

## Evidence

[Acceptance](table-stream-results.json): the previously blocked **69,777,880-byte** wide TSV from the 250,000-record synthetic BGZF matches a newly executed GATK 4.7.0.0 export byte for byte. Measured debug run: **8.80 s / 9344 KiB peak child RSS**, a single observation rather than a universal benchmark. Explicit false still rejects above the old whole-table budget.

Twenty frozen independent original small cases cover ordinary/split AD, missing values and error mode, repeated field order, filtered/default records, phase/partial calls, sample ordering, aliases, empty/header-only and late invalid GT. Four new original comparisons cover automatic discovery, moltenize, split+moltenize and indexed interval+SMA. The same input renderer remains responsible for all semantics; no Java/Python fallback is used during native commands (empty PATH).

Late invalid GT, terminal CRC damage and bad index fail without output. A 1 MiB file-size limit injects a real write failure. Two complete concurrent producers yield exactly one complete winner; old and mid-traversal-arriving files stay unchanged. Field/extension rejection, 129 samples, expanded header overflow, overlong physical line and metadata overflow all leave no temporary/output. [Regression](table-stream-regression.json) includes default table behavior, existing select/validate/export pipeline, shared VCF staging safety and all Rust checks. Ordinary synthetic nonpathogenic data only; no new dependency, changed upstream attribution, pending BAM/gVCF/joint entrance or other project.

```sh
python3 scripts/table_stream_audit.py --baseline tests/work/validate-stream-verified \
  --out tests/work/table-stream-new
```

The baseline directory comes from the prior documented validation audit; small oracle fixtures are regenerated by `scripts/table_ad_audit.py` into `tests/work/table-ad-verified` if absent. Use new directories for audits. Original Java is only the test oracle. This milestone makes the standalone wide TSV step usable; enabling all streaming options in the single workflow command remains separate work.
