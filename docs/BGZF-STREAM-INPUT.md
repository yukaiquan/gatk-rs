# Standard BGZF input in the explicit streaming workflow

Update: [streamed full-scan intervals](STREAM-INTERVALS.md) now support the existing literal/BED/interval_list inclusion and exclusion semantics. Earlier interval rejection below is historical; other unsupported combinations remain rejected.

Linux `SelectVariants --rust-stream-output true` and `RustVcfWorkflow --rust-stream-output true` now accept plain `.vcf` **or standard BGZF `.vcf.gz` with a readable structurally valid `.tbi`**. This is a full-file scan. It neither seeks with the input index nor proves its association with the data. No interval, ALT-removal, filtration or known-sites combination is newly enabled.

```sh
./target/debug/gatk-rust RustVcfWorkflow \
  -V cohort.vcf.gz -O new-results --sample A --sample C \
  --rust-stream-output true --include-id

./target/debug/gatk-rust SelectVariants \
  -V cohort.vcf.gz -O new-selected.vcf.gz -sn A -sn C \
  -OVI false --add-output-vcf-command-line false --rust-stream-output true
```

The source index must already exist (it can be created by native IndexFeatureFile). The final workflow output is still one no-replace directory publication with VCF, TBI, table and manifest. Standalone SelectVariants publishes only its requested VCF, not an automatic sidecar pair. Existing targets, including the source itself, are not overwritten.

## Measured upstream contract and deliberate stricter cases

The [fresh original probe](bgzf-scan-probe.json) uses GATK 4.7.0.0 on ordinary synthetic input. Its SelectVariants full scan rejects unindexed BGZF (exit 2), a malformed index (3), unindexed regular gzip (2) and regular gzip with an attached copied index (3). Valid indexed BGZF succeeds. This implementation keeps that index requirement, even without interval requests; it does not silently fall back to an unindexed scan or ignore a bad sidecar.

The probe also records an upstream difference: the original accepts a corrupted empty EOF-member CRC and an otherwise complete file with the EOF member removed. It rejects a partially truncated EOF member. **The new Rust streaming entrance rejects all three**. It requires a fully validated empty terminal BGZF member, rejects data after an empty member, and checks every block's standard framing, compressed size, decoded size and CRC before successful publication. Ordinary gzip and a `.vcf`/`.vcf.gz` suffix inconsistent with actual compression are rejected. Structurally plausible stale indexes are not universally detected: scanning validates all records, but input-index offsets are not used or audited against them.

Implementation reuses the incremental BGZF line decoder already used for native TBI construction, enabling a complete-EOF policy only for this new input entrance. The existing index reader's policy and default SelectVariants/table/BAM readers are unchanged. Frames/decoded blocks are bounded at 64 KiB and physical lines at 1 MiB; metadata, sample (1024 in explicit streaming mode), field expansion and record budgets remain intact. A new suffix/reader gate is applied only when explicit streaming is enabled. No format rewriting, external decompressor or runtime Java/Python fallback is used.

## Independent acceptance axes

[Results](bgzf-workflow-results.json) compare direct Rust SelectVariants and the actual native workflow against a fresh original SelectVariants → IndexFeatureFile → ValidateVariants → VariantsToTable chain. Complete decoded VCF headers/data and complete TSV match; five real original Tabix queries compare native output indexes with original indexes.

- **250,000 records / three input samples:** 99,028,390 decoded source bytes, 1,598,755 compressed source bytes. The selected decoded VCF matches the preceding 93,278,621-byte oracle; the complete wide-ID TSV is 81,027,867 bytes. Empty-PATH debug workflow measured **29.88 s / 9344 KiB peak RSS**.
- **Three records / 666 input samples:** 48,685 decoded source bytes, 3073 compressed bytes; project samples from opposite ends. Complete projected VCF/TSV match. A separate unprojected all-sample export matches the original **3335-column** table. Debug workflow measured **0.037 s / 9344 KiB RSS**.

These are separate synthetic tests, not evidence for 250,000 records with 666 samples, arbitrary sample counts or general production performance. Only ordinary synthetic nonpathogenic data were used, never historical user VCFs. Validation in these comparisons explicitly excludes REF and IDS; it verifies ALLELES/CHR_COUNTS. Other existing reference contracts remain unchanged.

Thirty checks across the two entrances reject missing/damaged indexes, ordinary gzip, late data CRC, EOF CRC, truncated data/EOF, missing EOF, data after an empty member, late bad records, framing/BSIZE corruption and suffix mismatches. Full sources are consumed before publication. A real file-size limit fails the final TSV write after earlier workflow stages complete, leaving no result directory. Two concurrent workflows yield one complete winner; existing targets and same-source selection are preserved. Ordinary failures leave no staging files. The unchanged publication implementation guarantees atomic visibility, not power-loss durability or cleanup after process kill.

[Regression](bgzf-workflow-regression.json): all 489 Rust tests pass (six ignored), Clippy/fmt pass, and default workflow acceptance retains 18 native/script/original cases, 10 guards and eight publication races. No new dependency, license/attribution change, pending BAM/gVCF integration or other project change.

## Reproduce

After building the debug binary, generate the prior purely synthetic fixtures using `scripts/workflow_stream_audit.py` and `scripts/stream_sample_width_audit.py` as documented in their respective milestones. Then use new directories:

```sh
python3 scripts/bgzf_scan_probe.py \
  --source tests/work/stream-width-final/input-128.vcf --out tests/work/bgzf-probe-new
python3 scripts/bgzf_workflow_audit.py \
  --large-source tests/work/workflow-stream-verified/input.vcf \
  --wide-source tests/work/stream-width-final/input-666.vcf \
  --out tests/work/bgzf-chain-new
python3 scripts/bgzf_framing_guards.py \
  --source tests/work/bgzf-probe-new/indexed.vcf.gz --out tests/work/bgzf-guards-new
```

The pinned jar is checked against the lock's SHA256. Python generates fixtures and measures child RSS only; native executions receive an empty PATH. The old workflow-stream audit's compressed-input rejection is now narrowed to **unindexed** compressed input, consistent with this explicit contract.
