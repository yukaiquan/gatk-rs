# Combined caller index/interval subgate — milestone 99

This stage exercises `tests/bam_ownership_audit.rs` itself, with independent activity, assembly, event ownership and GT/PL/GQ/AD calculation. It does not substitute CountReads/Pileup index tests for calling tests. No public command or default behavior is enabled/changed.

## Admitted scope and data flow

The existing bounded single-contig calling path now accepts a test-only `GATK_RS_OWNERSHIP_INTERVALS` semicolon-separated interval union, but only when its resolved extent covers the **entire input contig**. Whole-contig aliases, explicit 1–length ranges, overlapping ranges and duplicates normalize to that same domain. Partial unions fail explicitly before output: the caller does not approximate their evidence/activity boundaries by filtering whole-contig VCF records.

`GATK_RS_OWNERSHIP_INDEXED=1` discovers exactly one adjacent BAI or CSI and uses the native virtual-offset query to obtain real records. The downstream caller receives those indexed record objects. An independent mandatory full scan compares every mapped overlapping record, including all decoded Record fields and order, before accepting the indexed evidence; omitted or extra records fail. This is an integrity audit, **not a speedup**. Full-scan corruption still fails even when an index could skip it. Existing resource, CIGAR, sample, indel ownership and merge restrictions remain.

The full-contig comparison clamps the interval module's whole-contig sentinel to the actual reference length; explicit out-of-range intervals are still rejected by dictionary validation.

## Complete-command acceptance

Three synthetic nonpathogen BAM/FASTA scenarios contain two independently inferred active cores, long shared reads, and insertion/right-core SNP, deletion/right-core SNP or insertion/left-core SNP. Independent pysam 0.23.3 generates real BAI and CSI indexes. BGZF chunks are 31 uncompressed bytes, exercising many blocks and cross-block records.

For each scenario/index and both fixed GATK 4.7.0.0 configurations, compare no explicit interval, explicit full contig, and an overlapping duplicated interval union. Native scan and native indexed calls must have identical entire diagnostic traces after removing the explicit index-audit marker: activity, regions, attached/prepared reads, candidate projections and events are unchanged. All 20 mapped records must be audited. Complete original HaplotypeCaller uses the corresponding BAI or CSI directly; cores and final CHROM/POS/REF/ALT/GT/PL/GQ/AD must match exactly with unique positions. This is 36 complete original equivalent comparisons; it is a bounded **whole-contig union subgate**, not arbitrary interval-partition invariance.

## Non-equivalent or unproven partial domains

For the insertion fixture, the original caller is separately run in both configurations on the read-evidence span 385–736, a tight 450–651 span, position 651 alone, and overlapping ranges whose union is 385–736. The report retains original cores and fields, and derives their differences from whole-contig output. Equal fields in one fixture do not establish equivalent intermediate evidence or general invariance. Native explicitly refuses all eight partial requests without VCF/trace. See `caller-index-interval-evidence.json`; its general partitioned-interval release gate remains false.

## Failures and limitations

Both BAI and CSI are tested for a missing sidecar, broken magic, multiple competing sidecars, BAM truncation, and a genuinely stale index: a sorted mapped record is appended after index construction. The stale case must fail with a full-scan/query disagreement, rather than silently omit new evidence. Every failure runs under both models and must leave no output/trace. This does not claim every old timestamp implies a corrupt index, or that arbitrary data/index combinations are fully validated; the decoded-record audit establishes integrity only within the admitted queried domain.

No partial-domain calling, automatic normalized-owner transfer, touching-gap clipping, indel candidate merging, paired/general calling or streaming speedup is introduced. The whole contig remains limited by the existing bounded adapter. The main release gate for general interval/BAI/CSI equivalence is still blocked.

## Evidence and reproduction

- `caller-index-results.json`: complete-command fields, cores, audited counts, BAM/index hashes and failure reasons.
- `caller-index-interval-evidence.json`: separate partial-domain original observations and explicit subgate status.
- `caller-index-regression.json`: prior stages rerun and historical reports restored.
- `caller-index-verification.json`: final test gates and implementation/evidence hashes.
- `caller-index-source.json`: pinned provenance and independently rechecked test-generator notices.

```sh
python scripts/caller_index_audit.py
python scripts/caller_index_evidence.py
python scripts/caller_index_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
python scripts/caller_index_verify.py
```

Pysam and bundled libraries are test-only, isolated under ignored `upstream/`; retained notices are checked against existing provenance. No new runtime dependency, upstream source/binary or external biological dataset is redistributed. Existing Apache-2.0 attribution remains in LICENSE/NOTICE. See [caller release gates](CALLER-RELEASE-GATES.md).
