# Bounded candidate events (milestone 73)

This layer converts the previously verified full-span haplotype alignment into biallelic candidate events. It follows GATK 4.7.0.0 `EventMap.fromHaplotype` with **maxMnpDistance=0** within the supported domain. The Java oracle calls original CigarUtils, Haplotype, EventMap and Event classes, not a reimplementation of their algorithms.

## Interface and coordinates

`candidate_events::haplotype_events(contig, reference_start, reference, candidate)` returns events containing contig, one-based inclusive start/end and uppercase REF/ALT byte strings. It calls the restricted alignment builder internally; callers cannot supply unvalidated CIGARs or offsets. `reference_start` locates the first reference byte, and the entire reference interval must fit positive signed-32-bit coordinates. Contigs are restricted to 1..255 ASCII letters, digits, underscore, dot or hyphen.

- Each M-position mismatch becomes a separate SNP, including adjacent mismatches. Nonzero MNP distance, phased MNP merging and collapsed-haplotype attributes are not supported.
- A single pure insertion <=32 bases is anchored on the preceding reference base: POS=start+refOffset-1, REF=anchor, ALT=anchor+inserted sequence. It must have both preceding and following alignment operations.
- A single pure deletion <=32 bases uses REF=anchor+deleted sequence and ALT=anchor. Its END is POS+REF length-1. A trailing deletion with a valid left anchor is supported.
- Leading insertions/deletions and terminal insertions are explicitly rejected. Original EventMap silently omits these events, including cases where the local reference slice begins inside a contig. This intentionally stricter behavior avoids interpreting an unresolved boundary as a reference call. Repeat left-shifting can move an otherwise internal indel to this boundary. No preceding base is invented and no right-anchored replacement is substituted.
- M-only substitution alignments or one pure indel are supported, inheriting the <=512-base reference/candidate limit and fixed alignment scoring. Mixed SNP+indel, compound gaps, incomplete coverage, ambiguous bases and original assembler fallback remain unsupported.

`assembly_events(contig, start, &AssemblyPaths)` returns one event list per candidate in unchanged candidate order. It uses existing candidate count/aggregate alignment-work preflight. Every candidate must succeed; no partial collection is returned. Reference candidates have empty event lists, and identical events across different candidates remain associated with each candidate. There is no cross-haplotype merging, allele marginalization, genotype assignment, quality/confidence calculation or VCF/gVCF writing.

## Diagnostic example

```sh
printf 'syn\t101\tCAAAAAG\tCAAAAG\n' | ./target/release/examples/haplotype_events
# syn,101,102,CA,C
printf 'syn\t1001\t7\tAACGTTGCACTGATCGATGCTACGA\tAACGTTGCACTAATCGATGCTACGA\t0\n' | ./target/release/examples/haplotype_events --assembly
```

Default input is TSV contig/start/reference/candidate, one profile per line. Output is semicolon-separated contig,start,end,REF,ALT events or `.` for an empty list. Assembly mode requires exactly one TSV contig/start/k/reference/comma-separated-usable-read-segments-or-dot/fixed-pruning-threshold profile; output rows prepend candidate bases. Outputs are developer diagnostics, **not VCF, genotypes, or complete calls**. Errors exit 2 and emit no partial stdout. Input is capped at 1 MiB; default mode additionally caps 10,000 profiles and 20 million padded-size alignment cells. Assembly mode inherits bounded graph and <=5-million-cell alignment limits.

## Validation and limits

Run `python3 scripts/candidate_events_differential.py` with the pinned ignored GATK JAR. Deterministic synthetic strings cover SNPs, adjacent/separated substitutions, lengths 1/2/3/8/32 indels, repeats, both endpoints and reference starts at 1, 101 and the maximum valid signed-32-bit end. Exhaustive short A/C pairs include unsupported cases rather than silently discarding them. Accepted outputs must equal original events and reconstruct the candidate when applied to the input reference. Boundary rejections must correspond to original empty event lists. Original graph -> CigarUtils -> EventMap composition verifies candidate identity and coordinates; native order preservation is checked separately.

Results and frozen hashes/checks are in candidate-events-results.json and candidate-events-verification.json. Existing alignment and raw likelihood suites are rerun as targeted regressions, not a full audit of every upstream command. Only synthetic inputs are used. HaplotypeCaller remains unimplemented; the command inventory stays at 11 partial upstream commands. Event discovery here is an intermediate representation, distinct from genotyping and the complete BAM-to-variant workflow. Existing graph limitations, near-tie candidate ordering differences and BAI/CSI scope remain unchanged.

## Sources and licenses

Pinned Apache-2.0 EventMap, Event and Haplotype source URLs/hashes are recorded in candidate-events-source.json; the alignment dependency retains haplotype-alignment-source.json. Existing original license/notices are retained. New Rust code, synthetic fixtures and thin original-method adapter are authored for this project. No runtime dependency, original source/JAR or external genomic dataset is added to version control.


Milestone 74 adds a downstream [single-site diploid foundation](DIPLOID-GENOTYPING.md). The event-extraction API itself remains genotype-free; the separate bridge supports only the documented isolated biallelic case and is not a complete caller.
