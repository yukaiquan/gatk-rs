# Streaming BGZF SelectVariants output

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

From `0cc6d41`, `SelectVariants --rust-stream-output true` accepts a new `.vcf.gz` destination. Input remains ordinary uncompressed `.vcf`, without intervals or ALT removal. Existing default behavior, input validation and limits remain unchanged.

```sh
./target/debug/gatkrs SelectVariants -V input.vcf -O new-selected.vcf.gz \
  -sn A -sn C -OVI false --add-output-vcf-command-line false \
  --rust-stream-output true
```

The existing independently implemented BGZF framing and pure-Rust DEFLATE backend are shared. Incremental writes retain one 32 KiB uncompressed block, emit standard blocks, and finish once with the canonical EOF member. Output fragments do not insert intermediate EOFs. The encoder preserves the existing whole-buffer encoder's exact bytes independent of fragment sizes. A 64 KiB file buffer, 1 MiB input-line and 8 MiB header/record buffer remain. Compression state is bounded, with no accumulated whole-file compressed output.

The final partial block and EOF are written before flush, file sync, validation and Linux no-replace rename. Ordinary parse/write/finalization/publication failure drops the staged file. Old and concurrently appearing destinations remain intact. Process kill/crash can leave a private temporary file; no power-loss durability or multi-file atomicity is claimed. This is not a generic compression-input or workflow streaming release.

## Indexing is separate

**Update:** [bounded input indexing](INDEX-STREAM.md) now removes the old source-size caps. The paragraph below describes the original BGZF milestone and its historical evidence.

No index is automatically generated. Existing native `IndexFeatureFile` can be invoked independently within its own limits. **Its 64 MiB decoded-input limit remains**, so the large acceptance output requires the pinned original indexer or another compatible independent Tabix implementation. This audit runs original GATK `IndexFeatureFile` and original indexed `SelectVariants` reads. It explicitly checks that the native large index request rejects without an index. Do not infer that the end-to-end native workflow now admits outputs of this size.

## Evidence and reproduction

[Acceptance](select-stream-bgzf-results.json) compares all 77,278,621 decoded bytes for 250,000 ordinary synthetic records with a newly executed GATK 4.7.0.0 command. Every BGZF block is inspected and decoded; the single terminal EOF and records crossing block boundaries are checked. Three original Tabix queries cover first, middle and last records. Small and header-only outputs are byte-identical to the old Rust encoder.

Late malformed PL, injected 32 KiB file-size write failure, two concurrent complete producers, an arriving destination, pre-existing output, interval and trimming rejection are exercised with no remaining temporary files. The test uses only abstract nonpathogenic synthetic VCF and invokes Rust with empty PATH. Original Java is only the test oracle/index interoperability check, not a production fallback.

```sh
# Generates the independently verified ordinary-VCF fixtures if absent:
python3 scripts/select_stream_audit.py --out tests/work/plain-fixtures
python3 scripts/select_stream_bgzf_audit.py --baseline tests/work/plain-fixtures \
  --out tests/work/bgzf-stream-new
```

[Regression](select-stream-bgzf-regression.json) includes ordinary-output safety/default parity, old ordering, 72 existing subset combinations and 34 guards, all-target Rust tests, Clippy and formatting. Expanded BGZF unit tests cover empty, exact/adjacent block boundaries, incompressible input, fragmentation down to individual bytes and errors during full blocks/final blocks/EOF. Existing source/license attribution remains; no new dependency, BAM/gVCF/joint integration or other-project change.
