# Explicit native VCF CSI generation (Linux)

Capacity update: [CSI structure and input-byte budgets](CSI-CAPACITY.md) supersede the earlier million-record CSI gate below. TBI remains unchanged.

Update: [CSI streaming workflow](CSI-WORKFLOW.md) now enables explicit full-scan CSI input and workflow CSI output. Earlier no-input/no-workflow statements below describe the standalone-generation milestone; native random queries remain unsupported.

`IndexFeatureFile --rust-index-format CSI` now generates a BGZF-compressed VCF CSI sidecar using native Rust. This is an **explicit Rust extension**, not a claim that GATK 4.7.0.0 reads CSI-only VCFs. Default indexing remains TBI and requires no new option.

```sh
cargo build --release --locked
./target/release/gatkrs IndexFeatureFile -I long.vcf.gz --rust-index-format CSI
# Optional explicit destination must end in .csi:
./target/release/gatkrs IndexFeatureFile -I long.vcf.gz --rust-index-format CSI -O new.csi
```

The source must be a local standard BGZF `.vcf.gz`, grouped by contig and nondecreasing POS. Success prints the absolute index path; existing destinations are refused. Input bytes are not modified. TBI and CSI generation are separate explicit choices, not automatic fallback, and no VCF/index pair is published atomically by this command.

## Scope and remaining limitations

Geometry is fixed at min_shift=14, depth=6. This covers the shared VCF parser's actual supported coordinate range **1 through 2,147,483,647**, including sparse 0.8–1.5 billion-base synthetic contigs. Coordinates/END beyond that range remain rejected, even though CSI as a format can describe larger ranges. REF spans and existing INFO/END semantics use the shared validated parser. Same-position records retain their offsets and order.

CSI uses populated bins/chunks without the dense TBI linear array. Each bin uses a conservative pruning offset at the first record of its contig; this can scan extra candidate chunks but avoids dropping ancestor-bin overlaps. Optional pseudo-bin statistics are omitted. Interoperability means exact query records, not byte-identical HTSlib index serialization or optimal query speed.

This milestone **does not** enable CSI-only input in Rust CountVariants, SelectVariants or RustVcfWorkflow; it adds neither Rust VCF CSI random queries nor a workflow CSI-output switch. Existing BAM BAI/CSI behavior is unchanged. Tests use HTSlib to perform actual queries against the native index.

## Bounded traversal and publication

Reuse the existing [streaming index reader](INDEX-STREAM.md): bounded BGZF/line buffers, line limit 1 MiB, at most 1,000,000 records, 100,000 observed contigs, 1–1024 printable ASCII bytes per name, 8 MiB total names and 64 MiB serialized index. Index bin/chunk state remains resident within those bounds; there is no unlimited-scale claim. CSI skips the TBI-specific linear-window allocation; TBI retains its existing limits.

A private disk snapshot of the compressed source is indexed and compared byte for byte against the current source before publishing. Index bytes are staged and synced, then published via Linux no-replace rename. Ordinary errors remove index/snapshot temporaries and preserve an existing/arriving target. Free disk space is not reserved. Crash/SIGKILL cleanup, power-loss durability and synchronization against mutation after the final source check are not guaranteed.

## Original and independent observations

With only CSI present, pinned GATK 4.7.0.0 CountVariants rejected both ordinary and long-coordinate inputs, with or without `-L`, exit 2 (required index not found). Original IndexFeatureFile generated TBI for the ordinary input, failed on the long input (exit 3), and rejected an explicit `.csi` output suffix (exit 2). HTSlib 1.21 built CSI and queried both inputs; its default TBI construction rejected the long-coordinate fixture. These are observed differences, not generalized claims about every GATK command.

The [CSI report](vcf-csi-results.json) compares 11 actual region queries using independently generated HTSlib CSI, native Rust CSI and independently calculated record-overlap expectations. Cases include 2^29 boundaries, a REF spanning the root-bin boundary, 70,000-character cross-block records, overlapping ancestor/leaf bins, duplicate positions, empty intervals, 800 million/1 billion coordinates and the parser's upper limit. An empty native CSI is readable. Another 438 hit/empty queries check a 30,000-record sparse contig through coordinate 1,499,950,001.

The sparse source was 73,064 compressed bytes and native CSI 157,681 bytes. A debug build measured 0.226 seconds and 9,344 KiB peak RSS on this host ([measurement](vcf-csi-metrics.json)); this is one small sparse fixture, not a genome-wide performance claim. Rust was invoked with empty PATH and no Java/Python runtime fallback.

Failure tests cover late out-of-order/disjoint contigs, invalid END and unsupported coordinates, terminal CRC corruption, duplicate/invalid options and wrong suffixes, existing destination and competing publishers. SIGXFSZ was ignored while file-size limits separately forced snapshot failure and index-write failure after a successful snapshot; neither left a published index or temporary files.

The [TBI regression](vcf-csi-tbi-regression.json) rechecks 250,000 records / 77,278,621 decoded bytes, six original indexed queries, byte-identical prior native TBI, full-block/long-line boundaries, malformed late input and destination races. Cargo: 489 tests passed, 6 ignored; Clippy and formatting passed. TBI default and workflows retain their previous behavior.

## Reproduction and provenance

```sh
./scripts/cargo-local build --locked
upstream/csi-oracle-venv/bin/python scripts/vcf_csi_audit.py --out tests/work/new-vcf-csi-audit
python3 scripts/index_stream_audit.py --baseline tests/work/select-stream-bgzf-final --out tests/work/new-tbi-regression
```

Use fresh output directories. The CSI audit requires isolated pysam 0.23.3 / HTSlib 1.21 and verifies the pinned GATK jar hash. The TBI regression reuses the prior synthetic large-file fixture. All current acceptance data are abstract synthetic VCFs, not historical user or real biological data. [Source provenance](vcf-csi-source.json) records the public CSI specification and consulted MIT-licensed HTSlib source; relevant notices are retained, with no new runtime dependencies or copied upstream implementation.
