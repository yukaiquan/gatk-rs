# Strict independent BAM fragment diagnostic (milestone 81)

```sh
./scripts/cargo-local build --release --locked --example bam_fragments
./target/release/examples/bam_fragments reads.bam syn 101 135 --indexed-audit
python3 scripts/bam_fragments_differential.py
```

This is a diagnostic for overlapping primary paired fragments in one-contig, coordinate-ordered BAM, not general paired-end calling or a full mate resolver. It does not invoke overlap quality adjustment or change default caller selection. The native decoder now retains validated QNAME and exposes existing mate-coordinate fields; filtering in other commands is unchanged.

The complete BAM is structurally decoded through EOF. Unmapped, secondary, supplementary, duplicate-marked and QC-failed records are excluded by an **explicit project selection policy**, not by FragmentCollection itself. Remaining reads must be well-formed mapped paired single-M records within the one contig, with exactly one first/second role, a non-placeholder name and a declared unique read group. Primary retained records must be ordered by alignment start. Every retained group/name is examined across the whole file, even outside the requested interval.

Records are partitioned by `(RG,QNAME)`. More than two retained records, equal mate roles or conflicting reciprocal reference/start/strand metadata fail. If both mapped mates are present, neither may mark its mate unmapped. A lone record with plausible mate coordinates or a mate-unmapped flag is retained as a singleton candidate; its biological mate identity cannot be proven. TLEN/proper-pair assertions, sample relationships across read groups, actual sequence identity and PCR duplicates not marked in BAM are not validated. Two physically duplicated primary records with the same role reject; duplicate-marked records are excluded before identity checks.

After full-file validation, records overlapping the requested inclusive interval are classified. `P` rows contain RG, QNAME and the alignment starts of both visible overlapping mates in encounter order. `S` rows contain RG, QNAME, mate role and start. A singleton may mean the other mate is absent, filtered, non-overlapping, unmapped or outside this interval; it is **not** a declaration of a true orphan. Non-overlapping complete pairs are represented as singletons, matching FragmentCollection semantics. Rows are sorted deterministically; upstream collection order is unspecified.

## Original behavior and intentional differences

Pinned GATK 4.7.0.0 FragmentCollection.create requires alignment-start order, uses only QNAME for pending candidates, assumes at most two records per fragment and has no internal primary/duplicate/RG/reciprocal-identity validation. The differential adapter therefore applies the documented selection and partitions by RG before invoking the actual original method. On this bounded valid domain the classifications match. A separate raw-original check verifies that cross-RG same-name records can pair without partitioning. The Rust isolation and strict rejection are intentional safeguards, **not claims that raw GATK enforces these rules**. No complete HaplotypeCaller fragment behavior is claimed.

## Index boundaries and failure contract

Optional BAI/CSI query results are compared against all decoded interval-overlapping records from a mandatory full scan, before selection or pairing. QNAME now participates in decoded-record equality along with the previously retained evidence fields. Missing mate visibility at an interval edge remains a singleton, never a guessed mate. An empty/stale index cannot silently manufacture a singleton: query mismatch rejects. No acceleration is claimed. Global name/identity conflicts outside a requested interval also reject rather than being hidden by indexing.

BAM must be a regular file <=64 MiB; at most 100,000 records are scanned, at most 4,096 group/name keys retained, and retained sequence/quality/CIGAR/name/RG payload is bounded to 8 MiB. Query audit has an independent 4,096-record/8 MiB counted-payload bound (not total process-memory limits). Only BAI/CSI supported by the existing reader are accepted; simultaneous ambiguous sidecars reject. Output is buffered until all validation completes, errors exit 2 with no stdout, and inputs are read-only. No temporary output or BAM is written.

Twenty original per-RG profiles cover normal and cross-block BGZF, overlapping/equal-start/disjoint pairs, one-base overlap, absent/unmapped mates, interval edges, cross-RG collisions and filtered non-primary/duplicate/QC records. Forty BAI/CSI comparisons match scan output. Thirteen ambiguity/header/metadata/order/truncation/stale-index failures emit no stdout. See bam-fragments-results.json and verification. Existing BAM counting and indexed VCF regressions exercise the shared decoder extension.

All new fixtures are synthetic. Source hash and Apache-2.0 attribution are in bam-fragments-source.json and retained notices. No runtime dependency added; original source/JAR remain ignored. Multi-contig input, non-single-M records, general pairing and integration into calling remain future work.

Run `python3 scripts/bam_fragments_guards.py` after building the example for non-single-M/out-of-reference/unmapped-core rejection and the exact 4,096-key boundary with a late existing mate; 4,097 keys reject without stdout.


Milestone 82 connects the bounded components through an [explicit exact-span paired VCF option](BAM-PAIRED-VCF.md). It requires complete single-M pairs, rejects other paired scenarios and leaves default calling unchanged; this is not complete paired HaplotypeCaller behavior.
