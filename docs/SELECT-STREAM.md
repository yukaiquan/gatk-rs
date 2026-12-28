# SelectVariants plain/BGZF disk streaming (Linux Rust extension)

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [bounded streaming ALT trimming](STREAM-TRIMMING.md) now supports the existing verified allele projection with stable coordinate windows. Earlier trimming rejection below is historical; filtration/known-sites remain excluded.

Update: [streamed full-scan intervals](STREAM-INTERVALS.md) now support the existing literal/BED/interval_list inclusion and exclusion semantics. Earlier interval rejection below is historical; other unsupported combinations remain rejected.

Update: [indexed standard BGZF input](BGZF-STREAM-INPUT.md) now joins plain VCF in explicit streaming mode, with strict framing/EOF checks. Earlier plain-only statements below describe the preceding milestone; other option limits remain.

Update: [independent sample-width acceptance](STREAM-SAMPLE-WIDTH.md) raises only explicit streaming selection/table input to 1024 samples. Earlier 128-sample streaming limits below describe the preceding milestone; default subset selection still caps at 128.

`--rust-stream-output true` is an explicit Rust extension, not a GATK argument. It writes selected records to a private, create-new, same-directory temporary file. After complete input validation, flush and file sync, the existing Linux `renameat2(RENAME_NOREPLACE)` publisher atomically installs the file. A destination appearing during traversal is never replaced. Existing ordinary/default SelectVariants behavior is unchanged.

```sh
./scripts/cargo-local build --locked
./target/debug/gatkrs SelectVariants -V input.vcf -O new-selected.vcf \
  -sn A -sn C -OVI false --add-output-vcf-command-line false \
  --rust-stream-output true
```

## Admitted scope

Ordinary uncompressed `.vcf` input and plain `.vcf` or standard-BGZF `.vcf.gz` output, full-file scanning, existing supported site selection and sample projection. No intervals (`-L`/`-XL`), no `--remove-unused-alternates true`, no compressed input and no stdout. Destination must be absent, including dangling symlinks. Existing index sidecars reject. The extension is not passed through RustVcfWorkflow; other commands, default output, indexing and table stages retain their previous limits.

The streaming mode removes only SelectVariants' total 64 MiB serialized-output limit. It reuses exactly the existing parser/projection and metadata ordering, flushes the ordered header once and each selected record thereafter, and continues validating discarded records. A 64 KiB disk-write buffer, 1 MiB physical input-line limit (including newline), and 8 MiB serialized header/record-buffer limit bound retention independent of the record count. Header processing and parsing have additional bounded transient allocations, so these sizes are not an exact RSS ceiling. There is no unbounded in-memory sorting or whole-file output copy. Disk usage still scales with output size and requires enough free space. Existing input contracts remain in force; no arbitrary malformed FORMAT validation is newly promised beyond the existing tool.

Ordinary parse/write/sync/publication errors remove the temporary file without modifying an existing result. A crashed/killed process can leave its private `.gatk-select-stream-PID.tmp`; this is not crash cleanup or a power-loss durability guarantee. No multi-file atomic index publication is claimed. Concurrent external mutation of inputs, directories or index sidecars is not synchronized. No file replacement fallback, Java or Python runtime fallback is used.

BGZF output now uses the same staged publication with one additional 32 KiB pending block. [BGZF acceptance and indexing limits](SELECT-STREAM-BGZF.md).

## Executed evidence (initial plain-output milestone)

[Large acceptance](select-stream-results.json): 250,000 ordinary synthetic SNP records, 83,028,390 input bytes and **77,278,621 output bytes**, complete original GATK 4.7.0.0 VCF byte equality with command provenance disabled. The unchanged default rejects this output above 64 MiB. New output completes with measured debug-build wall time 11.97 s and peak child RSS 9,344 KiB (single run, not a benchmark guarantee).

Three original Tabix range queries compare independently compressed Rust/original outputs at beginning, middle and end. Compression and indexing are **test instrumentation**, not a newly streaming native BGZF/index implementation. The audit checks small default equality, malformed PL after all 250,000 records, existing file preservation, two concurrent full producers and a destination inserted while traversal is running. Bounds and unsupported modes reject with no output. [Additional safety](select-stream-safety-results.json) injects a 1 MiB RLIMIT_FSIZE write failure with SIGXFSZ ignored, tests directory/symlink/sidecar protection, compressed-input rejection, explicit-false and no-subset default parity.

[Regressions](select-stream-regression.json) cover old coordinate ordering, dictionary/contig budgets and 72 previous sample/FT/no-call/ALT combinations with 34 guards. Rust all-targets: 489 passed, six ignored; Clippy warnings denied and format checks pass.

```sh
python3 scripts/select_stream_audit.py --out tests/work/stream-new
python3 scripts/select_stream_safety.py --baseline tests/work/stream-new \
  --out tests/work/stream-safety-new
```

Use new output directories for audits. They verify the locked original jar hash and generate only abstract nonpathogenic synthetic fixtures. Original Java is an independent test oracle; actual Rust runs have empty PATH. Implementation/fixtures are independently authored, no dependency added; existing GATK attribution and license records remain applicable. No BAM/gVCF/joint calling or other repository is changed.
