# Shared reference evidence across requested domains — milestone 103

An explicit ignored-test option, `GATK_RS_OWNERSHIP_SHARED_DOMAINS=1`, requires the existing disconnected, quiet-interval and padded-read options. It admits overlapping padded evidence and reference-identical reads crossing those evidence ranges. Activity is still evaluated independently within at most two quiet requested domains. Defaults and public commands are unchanged.

The new option preserves all event, normalization, projection and output-uniqueness guards. A nonreference event carried by a read crossing both padded evidence domains now explicitly fails; an event outside the requested domains fails first with the external-event reason. Alternate-support reads in the validated fixtures remain local to one region. The inherited single-sample, unpaired, diploid heterozygous biallelic, read-quality, support and bounded-resource restrictions remain. This is not general shared-alternate calling.

## Sharing is not record duplication

The two requests are 350–501 and 600–751, whose evidence ranges 250–601 and 500–851 overlap. Their activity storage contains only 304 requested loci; the intervening 98 loci are not evaluated. GATK's read shard queries the padded union, and `AssemblyRegionIterator` allows previously attached reads to belong to the next padded region. Native per-region selection does the same after the mandatory complete BAM scan verifies indexed records and order.

Three generated nonpathogen scenarios contain a SNP in the first core and a one-base insertion/deletion in the second. One or two reference-identical reads span both active padded regions. With two such records, their alignment position, sequence and qualities are identical, but their read names and physical BAM virtual offsets differ. Both are retained: each core's AD is `12,10`, versus `11,10` with one shared record. This describes computational records, not a claim of independent biological molecules.

The native index layer canonicalizes and merges physical chunk ranges before decoding. It does not deduplicate records by sequence, position or read name. Tests repeat the same BAI/CSI data chunks while preserving all other index fields. Raw chunk coverage of each shared physical record doubles, yet indexed traversal still audits 42 actual records and each region receives its 22 records exactly once. Duplicate/reordered logical requests likewise do not change evidence or calls.

A separate BAM contains two physically distinct records with identical SAM fields, including read name. The reader retains both; the bounded caller explicitly rejects the duplicate identity. It does not silently collapse them into one record. Acceptance of repeated QNAMEs remains unsupported.

## Complete original comparison

The normal-index suite compares joint and separate requests under both GATK 4.7.0.0 configurations with native scan, BAI and CSI. The two-shared-insertion case also checks repeated logical requests and physically repeated index chunks. There are 44 complete stock-caller comparisons and 88 native mode checks.

Every admitted run compares actual original attachment names, original-method clipping coordinates/CIGAR/bases, full-command candidate windows and sequences, prepared read/quality multisets, active cores, and CHROM/POS/REF/ALT/GT/PL/GQ/AD. Joint per-core attachment, preparation, candidate and window evidence equals the corresponding separate runs, after accounting for region IDs. Joint output equals the unique union of separate outputs in these fixtures. Whole-contig calling is not presumed synonymous or counted as a new equivalence claim.

[Physical-index evidence](shared-domains-index-evidence.json) records virtual offsets, raw chunk multiplicity, index hashes, and the joint/separate evidence comparison. Original diagnostics are never supplied to the Rust caller as candidates, reads or site hints.

## Negative evidence and limits

Fifty refusal checks cover a shared alternate within a requested domain, a shared candidate at position 502 just outside the left domain, a normalization-induced owner change, duplicate read names, late partial-site clipping, missing/corrupt/ambiguous indexes, damaged BAM and an index omitting one genuine shared record. Failure leaves neither VCF nor trace, including the second-region clipping failure.

For the omitted-record test, BAM bytes remain unchanged. Both index formats are rewritten to exclude exactly the physical span of `shared1` while retaining `shared0`. Original GATK accepts that index and reports AD `11,10` rather than the correct-index `12,10`; native traversal disagrees with its independent full scan and refuses. This is a deliberate integrity-policy difference, not an assertion that all stale indexes are detectable without scanning.

Ten separate original observations cover that omission and the shared-alternate, external-boundary and normalization cases. The original can handle some cases this adapter refuses. Its lack of a normalized call is not treated as proof of native compatibility. All actual fields and native refusal reasons remain in the report.

General nonreference sharing, ambiguous or changed ownership, external events in eligible evidence, broader pairing/CIGAR/quality behavior, streaming and public commands remain blocked. Historical interval and corruption gates retain their original scope and are restored after reruns.

## Reproduce

Requires the project's pinned GATK jar, Java compiler module, Rust toolchain and isolated pysam test environment with notices. Source references are provisioned by hash under ignored work directories.

```sh
python scripts/shared_domains_sources.py
python scripts/shared_domains_audit.py
python scripts/shared_domains_boundaries.py
python scripts/shared_domains_index_evidence.py
python scripts/shared_domains_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/shared_domains_verify.py
```

[Complete comparisons](shared-domains-results.json), [refusals and observations](shared-domains-boundaries.json), [historical regression](shared-domains-regression.json), [verification](shared-domains-verification.json), [source and license provenance](shared-domains-source.json). No new runtime dependency, original source/binary redistribution or external biological dataset is added. Existing LICENSE/NOTICE and test-generator notices remain.
