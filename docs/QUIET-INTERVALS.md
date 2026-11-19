# Quiet contiguous interval audit — milestone 100

This is an explicit test-only extension of `tests/bam_ownership_audit.rs`, not a public caller or general interval implementation. Existing default behavior still rejects partial domains. `GATK_RS_OWNERSHIP_QUIET_INTERVAL=1` enables the bounded audit described here.

## Admission and independent processing

Intervals must resolve to one contiguous union. All retained primary reads must fit entirely within that domain, including reads elsewhere on the contig: this conservative constraint intentionally refuses inputs needing external evidence retrieval. Existing single-sample, unpaired, reference, size, CIGAR, core-count, ownership, normalization and candidate-merge restrictions remain. First and last 51 raw activity probabilities must be exactly zero, and both smoothed endpoints must be inactive. The guard derives from the existing filter's maximum radius 50; it is not a coordinate or variant hint.

The Rust flow allocates and computes the activity pileup only over the requested domain, with genomic coordinate offsets. Region inference starts at the domain start. Active-region padding still uses contig bounds, and the existing independent assembly, clipping, ownership and genotyping flow consumes those regions. This does **not** call the full contig and filter its VCF. A `DOMAIN` trace records the actual traversal extent. BAI/CSI queries cover that extent and their decoded records feed the caller after the mandatory complete BAM scan audit. No streaming or acceleration claim is made.

Pinned original `IntervalArgumentCollection` defaults to UNION and ALL, merging both overlapping and abutting requests. `AssemblyRegionWalker` pads read shards, while `AssemblyRegionIterator` calculates activity at requested loci and attaches reads overlapping padded regions. See [source hashes and license record](quiet-interval-source.json). The narrow native admission rule ensures all retained evidence is available without claiming to reproduce arbitrary external read retrieval.

## Complete original comparisons

Three synthetic nonpathogen cases cover two active regions, shared reads with differing spans, insertion/right SNP, deletion/right SNP and insertion/left SNP. Each runs with BAI and CSI under default and controlled GATK 4.7.0.0 configurations. Modes are whole contig, a quiet single interval, overlapping union and adjacent segments **in the same invocation**. Native scan and native indexed runs independently generate candidates without any original intermediate data or site hints.

The suite requires exact CHROM/POS/REF/ALT/GT/PL/GQ/AD and active cores versus complete original HaplotypeCaller. Native activity within the domain, active geometry, windows, candidates, attached/prepared reads, ownership and merge counts must equal the native whole-contig baseline, allowing only changed inactive segmentation and corresponding region identifiers. This stage does not independently compare every original intermediate read/candidate trace; earlier component and complete-command evidence remains separately scoped.

There are 48 original equivalent command comparisons and 96 native mode checks, each producing two unique records. These numbers describe only the generated suite, not broad compatibility or a completion percentage.

## Non-equivalent and rejected domains

Two separately invoked halves are not equivalent to supplying adjacent ranges together. In the original insertion fixture each separate half calls only its own variant; the native adapter rejects both because they truncate retained reads. A tight interval can preserve final fields but alter active-core boundaries. A disjoint union happens to preserve fields for this fixture but remains unsupported. Eight original observations (four domains, two configurations) are recorded independently and never counted as native support.

The positive matrix also executes 36 native split/disjoint refusals. A further four near-activity tests contain all reads but fail the zero-evidence guard. Missing, corrupt, ambiguous and genuinely stale appended-record indexes plus damaged BAM are tested in the admitted partial domain under both models and both formats (20 checks). Twelve additional scan/BAI/CSI checks reject normalized-owner shifts and retained reads wholly outside the domain. Every rejection must leave neither VCF nor trace. A full scan still checks records outside the query; this remains a conservative integrity audit within bounded inputs, not a proof for every arbitrary stale index.

General partitioned calling, clipped evidence, disconnected domains, normalized-owner transfers, touching-gap cuts, candidate merges, broader CIGAR/pairing and scalable integrity remain blocked. No public command or default changes.

## Reproduction and evidence

```sh
python scripts/quiet_interval_audit.py
python scripts/quiet_interval_boundaries.py
python scripts/quiet_interval_regression.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local fmt --all -- --check
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
python scripts/quiet_interval_verify.py
```

Reports: [positive matrix](quiet-interval-results.json), [negative and original-only observations](quiet-interval-boundaries.json), [historical regression](quiet-interval-regression.json), [verification](quiet-interval-verification.json). Historical JSON reports are restored after reruns. No upstream source/binary, external biological dataset or new runtime dependency is added. Existing LICENSE/NOTICE and test-generator notices are preserved.
