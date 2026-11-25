# Bounded BGZF input for native IndexFeatureFile

Update: [explicit CSI generation](VCF-CSI.md) reuses this traversal and publication path. The no-CSI statement below describes the earlier TBI-only milestone; TBI remains the default.

From `efac1cd`, standalone IndexFeatureFile no longer retains compressed input, decoded VCF or one offset pair per record in memory. The existing TBI bin/linear builder receives one validated line and its virtual begin/end directly from a bounded BGZF decoder. It shares the existing BGZF validation (framing, decoded size, CRC/trailer). A line may cross blocks, including 65,536-byte decoded blocks. Block-end offsets are normalized to the next compressed block start; equal-position records are not collapsed or omitted.

```sh
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf.gz \
  -sn A -sn C -OVI false --add-output-vcf-command-line false \
  --rust-stream-output true
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
```

These are **two independent publications**, not an atomic VCF/index pair. Existing output `.tbi` files, directories and dangling symlinks now reject instead of being replaced. Publication uses Linux no-replace rename, including targets appearing during traversal. Non-Linux publication is unsupported rather than silently using replacing rename. This stricter no-overwrite behavior is deliberate and differs from original replacement behavior.

## Memory, disk and retained limits

Read buffers are bounded: a compressed block <=64 KiB, decoded block <=64 KiB, one physical VCF line <=1 MiB, and fixed I/O buffers. The decoder validates empty trailing members; nonempty data after an empty member still rejects. Unterminated final lines are accepted. The new line bound is explicit and may reject unusually long records previously admitted by the whole-file buffer.

The compressed source is copied with fixed-size I/O to a private create-new file in the destination directory, then indexed. Before publishing, the current source is compared **byte for byte** with that disk snapshot using fixed buffers, preserving the previous exact source-change check without retaining the source in RAM or substituting a weak fingerprint. Disk space proportional to compressed input is required. Normal failures remove snapshot/index temporaries; kill/crash can leave them. Inputs or directories changing after the final check are not locked. No power-loss durability guarantee is added.

The compressed/decoded **source** 64 MiB caps are removed; this does not remove index memory bounds: **1,000,000 records**, **100,000 observed contigs**, **1–1024 printable ASCII bytes/name**, **8 MiB aggregate names**, **2,000,000 linear windows**, **64 MiB serialized TBI**, and TBI coordinates through **2^29** remain. Records bound chunk/bin growth; the index structures still reside in memory. There is no CSI generation, plain-VCF Tribble generation, sorting of unordered input or automatic repair. Contigs must be grouped and positions nondecreasing. Other workflow/table limits are unchanged.

## Verified evidence

[Acceptance](index-stream-results.json): the prior 250,000-record synthetic BGZF (77,278,621 decoded bytes) indexes in a measured debug run of 1.54 s / 9,344 KiB peak child RSS. This single observation is not a universal performance or memory guarantee. Three original GATK 4.7.0.0 queries on the new TBI match original-generated TBI queries. Three additional comparisons cover a 100,000-byte ID crossing a full 65,536-byte block and a one-byte block, same-position variants, a 16,384/16,385 linear-window boundary, contig transitions and the final record without newline. A previously produced native small TBI remains byte-identical.

Six guards cover late unsorted records, truncation, CRC damage, embedded empty members, >1 MiB line and malformed final records. Snapshot-write failure, existing/symlink/arriving target and concurrent publishers are tested without partial output or temporary residue. [Regressions](index-stream-regression.json) include the exact 1,000,000/1,000,001 record budget, old workflow/default tests and all-target Rust tests.

The initial CRLF version of the long-line fixture exposed an original SelectVariants writer failure: its indexed read leaves a carriage return in the INFO token. The same failure occurs using the original's own TBI, so it is recorded in [diagnostic evidence](index-stream-crlf.json), not counted as successful interoperability. Successful boundary acceptance uses LF. This does not certify arbitrary CRLF workflows.

```sh
# Generate the upstream-independent synthetic source if absent:
python3 scripts/select_stream_audit.py --out tests/work/plain-fixtures
python3 scripts/select_stream_bgzf_audit.py --baseline tests/work/plain-fixtures \
  --out tests/work/bgzf-fixtures
python3 scripts/index_stream_audit.py --baseline tests/work/bgzf-fixtures \
  --out tests/work/index-stream-new
```

New scripts run native commands with empty PATH; original Java is only the independent index/query oracle. Existing provenance and Apache-2.0 attribution remain; the new code is independently authored with no new dependency. No BAM/gVCF/joint entrance or other project is changed.
