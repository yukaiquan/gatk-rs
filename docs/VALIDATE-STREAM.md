# Streaming the driving VCF in ValidateVariants

The first measured blocker after native large-BGZF selection/indexing was ValidateVariants: it decoded the entire driving VCF into a Vec and rejected above 64 MiB. This increment removes that whole-file buffer. The existing input opener, gzip/BGZF traversal, index checks, parser and REF/IDS/ALLELES/CHR_COUNTS logic are retained. The parser now consumes the existing bounded-line adapter directly.

```sh
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -R reference.fa
# Without reference or known-site resource, explicitly limit validation:
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -Xtype REF -Xtype IDS
```

## Bounds and failure semantics

The driving input has no total decoded-byte cap. Each physical line is limited to **1 MiB including newline**, and metadata retained/processed before the column header is limited to **8 MiB**. The existing 128-sample, allele and FORMAT restrictions are unchanged. These are newly explicit line/metadata bounds, so unusually long lines or headers may reject even if their former total input fit 64 MiB. Reference handling remains separately bounded. `--dbsnp` remains an in-memory, 64 MiB decoded known-site resource with its existing record/ID/query budgets; this change does not stream that resource.

A valid success conclusion is emitted only after complete traversal, including compressed trailers. The first validation/parser failure stops traversal; for inputs with multiple simultaneous errors, this can report an earlier record problem before a later compression error, whereas the former decode-first buffer could prioritize the trailer. Do not infer identical multi-error precedence. Structural TBI checks still do not prove freshness or association; stale-but-valid indexes are not newly certified.

ValidateVariants is read-only and has **no output destination**. It needs no temporary output/publish path, and `-O` remains unsupported. Acceptance checks concurrent readers leave VCF/index/reference bytes unchanged and reject both absent and pre-existing `-O` destinations without creating or modifying them. Destination competition for future TSV writing is not certified by this validator test. Inputs being concurrently modified externally are not locked.

## Actual pipeline boundary

**Update:** [explicit table streaming](TABLE-STREAM.md) now resolves the wide-export blocker for standalone VariantsToTable. The measurements below describe the default/previous behavior, which remains unchanged.

The unchanged VariantsToTable already traverses this large BGZF input. A CHROM/POS/ID export is 52,527,803 bytes and fits its output budget. A wider export (CHROM/POS/ID/REF/ALT/FILTER/AC/AN/AF/DP plus each sample's GT/AD/DP/GQ/PL) exceeds its **64 MiB TSV buffer** and still rejects. Existing results remain intact and no new partial TSV is published. Table rendering/output and RustVcfWorkflow were not changed; large-file one-command workflow support is **not** claimed. The next concrete blocker is bounded TSV serialization/publication.

## Reproduction and evidence

```sh
# Reuse or regenerate the prior synthetic 250000-record indexed output:
python3 scripts/validate_stream_audit.py --baseline tests/work/index-stream-verified \
  --out tests/work/validate-stream-new
```

The fixture is ordinary abstract nonpathogenic synthetic VCF plus an all-A synthetic reference; no real samples or references are used. The pinned GATK 4.7.0.0 hash is checked. Rust runs with empty PATH. The audit compares full-input reference/allele/count success, failures near the last record, compressed trailer damage and bad index behavior, checks line/header budgets, and compares the entire narrow TSV to the original. Original wide TSV size and current Rust rejection are recorded, rather than substituting a smaller export and claiming full support.

[Acceptance](validate-stream-results.json) records measured throughput/memory and exact original outcomes: 3.95 s / 9344 KiB RSS for the debug validation, with a 69,777,880-byte original wide table still rejected by the current Rust table budget. Rust rejects tail-EOF CRC damage (exit 3) that the pinned original accepts (exit 0); this stricter integrity check is explicitly retained rather than counted as exit-code equality. [Regressions](validate-stream-regression.json) retain old validation/reference/known-site CLI contracts and complete native workflow checks. No new dependency or copied algorithm is introduced; existing license/attribution records apply. No pending BAM/gVCF/joint entry or other project is changed.
