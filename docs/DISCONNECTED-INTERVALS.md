# Disconnected quiet interval audit — milestone 102

`GATK_RS_OWNERSHIP_DISCONNECTED=1` is an explicit ignored-test option requiring the existing quiet-interval and padded-read options. Defaults and public commands are unchanged. It admits at most two normalized requested domains with quiet endpoints and nonoverlapping padded evidence ranges. This is a limited multi-interval subgate, not general interval calling.

## Independent activity domains

Default upstream UNION/ALL semantics normalize duplicate, overlapping and abutting requests before admission. Truly disconnected requests remain separate. The adapter allocates activity storage only for the sum of requested lengths, maps aligned positions to those domains, independently smooths/finalizes each domain, then concatenates the resulting ordered regions. It does not evaluate activity in the intervening gap or call the whole contig and filter records.

Each requested domain retains the 51-base exact-zero raw-probability guard and inactive smoothed endpoints. Each is padded by 100 bases against contig bounds for read evidence. Overlapping evidence padding is refused. A retained read intersecting more than one padded evidence domain is refused, even if original GATK could handle it. The existing single-sample, unpaired, diploid heterozygous biallelic contract remains, along with format, quality/support, clipping, ownership, merge and bounded-resource limits. The combined call still permits only one or two active regions in total.

Native BAI/CSI traversal queries the evidence union; a complete BAM scan independently compares decoded overlapping records and order before indexed records feed activity and assembly. Reads in unqueried gaps are explicitly excluded. This is an integrity audit, not a speedup. Candidate events in eligible evidence that cannot be assigned inside a requested domain fail; candidates cannot silently cross the break. Calls are collected in an ordered map with duplicate rejection, and neither VCF nor trace is written until all domains succeed.

Pinned GATK `AssemblyRegionIterator` force-converts its current activity profile when the next locus is discontinuous, before adding that locus. Its padded read traversal and active-window genotyping rules remain distinct. [Source hashes and licensing](disconnected-source.json) record the precise original implementations studied.

## Complete comparisons and justified equivalence

Generated nonpathogen fixtures use a 1,000-base reference and requests 101–350 and 651–900. The corresponding evidence ranges are 1–450 and 551–1,000. Native joint activity has exactly 500 loci, separate calls 250 each, and a whole-contig run 1,000. Forty reads provide independent SNP and one-base insertion/deletion evidence in the two domains.

For insertion and deletion fixtures, compare joint requests, reversed/duplicated requests, each separate request and whole-contig invocation. For a third fixture, add twenty reads carrying a SNP at unrequested position 500, wholly outside the padded query union. Compare joint, reversed/duplicate and separate requests; do not require equivalence to the whole contig.

Both original GATK 4.7.0.0 configurations and both BAI/CSI formats are used. Native scan and indexed traces must agree. Every comparison checks actual stock-caller attachment names, original-method clipping coordinates/CIGAR/bases, full-command reference windows/candidate sets/prepared read-quality multisets, active cores, and exact CHROM/POS/REF/ALT/GT/PL/GQ/AD. This is 56 complete original comparisons and 112 native mode checks. For all admitted cases, the joint records equal the disjoint union of separate records; duplicate/reordered requests do not duplicate output. Whole-contig equivalence is asserted only for the first two fixtures with no additional gap variation.

Four additional original whole-contig observations contain the third SNP at 500. Their requested-site fields agree with the interval run, but their complete outputs differ by that additional record. The native whole run explicitly rejects three active regions under its existing bound. These observations are not counted as native whole-contig support.

## Refusal and original-only boundaries

Sixty refusal checks cover cross-domain reads, duplicate names, overlapping padding, active endpoints, a cut candidate, missing/corrupt/ambiguous indexes, stale indexes omitting a sorted appended record in the second domain, damaged BAM and extreme invalid mapped positions. A partial-site read confined to the second region triggers a late regional failure after the independently supported first region, verifying that no first-region output is published. All failures leave neither VCF nor trace; malformed coordinate conversion avoids arithmetic overflow.

Six separate original observations show that GATK can still call both sites with a reference-only bridging read or overlapping evidence padding; native deliberately refuses these broader cases. Cutting the left requested domain before its SNP leaves only the right indel in original output, while native refuses the external candidate in its padded evidence. Exact original fields/cores are retained without pretending the refusal policy equals all upstream behavior.

General overlapping evidence, shared cross-break candidates, nonquiet endpoints, disconnected requests beyond two domains, outside-domain variation in eligible evidence, broader pairing/CIGAR/quality semantics, streaming and a public command remain blocked. Historical verification snapshots retain their original scope and are restored after reruns.

## Reproduce

Requires the project's pinned GATK jar, Java compiler module, Rust toolchain and isolated pysam environment with notices. Source prerequisites are provisioned by hash under ignored test work directories.

```sh
python scripts/disconnected_sources.py
python scripts/disconnected_audit.py
python scripts/disconnected_boundaries.py
python scripts/disconnected_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/disconnected_verify.py
```

[Results and equivalence relations](disconnected-results.json), [refusals and original boundary observations](disconnected-boundaries.json), [historical regressions](disconnected-regression.json), [verification](disconnected-verification.json). No new runtime dependency, original binary/source redistribution or external biological dataset is introduced. Existing LICENSE/NOTICE and test-tool notices remain.
