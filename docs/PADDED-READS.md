# External padded evidence audit — milestone 101

An explicit test-only option, `GATK_RS_OWNERSHIP_PADDED_READS=1`, extends the quiet contiguous-domain audit. It requires `GATK_RS_OWNERSHIP_QUIET_INTERVAL=1`. Defaults and public commands are unchanged; this is not general interval calling.

## Separate traversal and evidence domains

Activity pileups and smoothing remain confined to the requested contiguous domain, with the existing exact-zero 51-base endpoint guards. The reference contig and other bounded input restrictions remain unchanged. Read evidence is queried over that domain expanded by 100 bases on each side, clipped to contig bounds. These are the same fixed assembly-padding bounds used by this adapter.

Native BAI/CSI records feed the caller only after comparison with a mandatory complete BAM scan over the expanded query. The full scan still decodes all input and checks integrity. This is not an acceleration claim. Every retained eligible read is attached only to active regions whose padded spans it overlaps; activity uses only the read's aligned positions within the request. A read may belong to both active regions. Clipping is performed independently for attachment and for the eventual scoring window.

Diagnostics distinguish `EVIDENCE_DOMAIN`, `SELECT` (region IDs or `no_active_padding`), `EXCLUDE` (`outside_padded_shard`) and existing `OUTSIDE` (attached for assembly but outside the scoring window). Unrelated outside-shard reads are explicitly excluded. Valid reference-only reads inside the shard but outside all active padding remain unassigned rather than being included in assembly. All retained primary records still pass the bounded adapter's format/quality validation and global ordering/unique-name check; this conservative rejection policy is not claimed equivalent to all original read-filter errors.

Eligible evidence containing an event outside the request is explicitly unsupported, rather than silently omitted or emitted. Existing normalized-owner, ambiguous event, short/partial-site clipping and candidate-merge guards remain. This stage admits external reference flanks and crossing reads, not arbitrary external variation.

## Pinned original semantics and comparison

GATK 4.7.0.0 `MultiIntervalLocalReadShard` pads requested intervals and applies those bounds to its read source. `AssemblyRegionIterator` traverses requested activity loci and attaches cached/shared reads according to each padded region. `HaplotypeCallerGenotypingEngine` skips event positions outside the active genotyping window. The native adapter derives activity and candidates independently; it never consumes original intermediate data or site hints and never calls the whole contig then filters records.

Seven generated nonpathogen cases cover left-crossing, right-crossing, both-crossing, completely external reads within active padding, unrelated outside-shard reads, shard reads outside every active padding, and a duplicate-marked read with an extra mismatch that must be filtered. Each uses two active cores, an insertion and a separate SNP. Native scan, BAI and CSI are compared with original interval HaplotypeCaller under default and controlled configurations: 28 complete original commands and 56 native mode checks.

The stock caller's `--debug-assembly-region-state` records actual preassembly read names. Those per-core multisets must equal native attachment names. Original `ReadClipper` probes separately verify attachment coordinates/CIGAR/bases and the second clipping. Full-command PairHMM diagnostics independently verify reference windows, candidate sets and prepared read/quality multisets. CHROM/POS/REF/ALT/GT/PL/GQ/AD must match exactly; all output positions must lie within the request with no duplicates. The component clipping check is distinguished from stock-command evidence.

## Refusals and historical evidence

Fifty negative checks cover duplicate names, external eligible variation, partial-site evidence, short attachment clipping, normalized-owner changes, missing/corrupt/ambiguous indexes, damaged BAM and stale indexes omitting a newly appended **external padded** read. Every failure leaves neither VCF nor trace. BAI and CSI retain the mandatory full-scan integrity audit.

A historical evidence clarification: the milestone-100 case named `repeat_shift` is rejected earlier by unresolved EventMap boundary insertion parsing, as its saved reason states; its old label alone did not prove execution of the ownership guard. This stage uses a separate configuration and asserts the exact `normalization changes or obscures active-core ownership` reason. The earlier test assertion is tightened to that exact saved error reason, avoiding matches against `ownership` in a panic filename. Historical reports are preserved, not rewritten to imply different coverage.

General partitioned/disconnected calling, active endpoints, outside-domain variation, arbitrary pairing/CIGAR/quality semantics, complex assembly, ownership transfer, candidate merges and scalable integrity remain blocked. No release command is enabled.

## Reproduce

Requires the project's pinned GATK jar, Java compiler module, Rust toolchain and isolated pysam test environment with retained notices. The first command provisions the hash-checked original source references under ignored test work directories.

```sh
python scripts/padded_reads_sources.py
python scripts/padded_reads_audit.py
python scripts/padded_reads_boundaries.py
python scripts/padded_reads_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/padded_reads_verify.py
```

[Complete comparisons](padded-reads-results.json), [refusals](padded-reads-boundaries.json), [historical regression](padded-reads-regression.json), [verification](padded-reads-verification.json), [source and licenses](padded-reads-source.json). Only generated synthetic data is used. No new runtime dependency or upstream source/binary is redistributed. Apache-2.0 attribution and test-generator notices are retained.
