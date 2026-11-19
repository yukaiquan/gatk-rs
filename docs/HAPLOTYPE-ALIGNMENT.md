# Bounded candidate-to-reference alignment (milestone 72)

`haplotype_alignment` implements the pinned GATK 4.7.0.0 Java affine aligner with fixed `NEW_SW_PARAMETERS` (match 200, mismatch -150, gap open -260, extension -11). This is the default haplotype-to-reference scoring, not the different read-to-best-haplotype scoring. The direct Java test adapter invokes the original classes from the hash-locked JAR; it contains no alignment algorithm.

## Interfaces and exact scope

- `align(reference, alternate, Overhang::{Softclip,Indel})` accepts nonempty uppercase ACGTN strings, each <=1024 bases and <=1,000,000 DP cells. N compares literally. Returned CIGAR uses M/I/D/S, not =/X. Gap open/extend and diagonal/insertion/deletion ties, SOFTCLIP endpoint ties, and last-exact-substring optimization follow the Java engine. INDEL consumes both complete strings. Other overhang strategies, custom scores and native SIMD parity are not supported or claimed.
- `align_haplotype(reference, candidate)` accepts nonempty uppercase ACGT <=512 bases. It adds ten N bases at each end, runs SOFTCLIP, checks padding anchors, trims padding, requires full reference/candidate coverage and left-aligns a single pure indel. Accepted outputs are M-only substitutions or one insertion/deletion <=32 bases with no aligned-base mismatches. Mixed SNP/indel, compound gaps, partial-coverage/fallback, soft-clipped or invalid padding outcomes return an error. This deliberately narrower domain is compared with original `CigarUtils.calculateCigar`; it does not silently approximate unsupported cases.
- `align_candidates(&AssemblyPaths)` preflights <=256 candidates and <=5,000,000 padded cells for the whole collection. It preserves candidate order and returns no partial vector if any candidate fails. Reference and candidates come from the existing bounded graph; this does not add repeated-kmer/cycle recovery or change known near-tie ranking differences.

Developer examples:

```sh
printf 'caller\tCAAAAAG\tCAAAAG\n' | ./target/release/examples/haplotype_alignment
# 0<TAB>1M1D5M
printf '7\tAACGTTGCACTGATCGATGCTACGA\tAACGTTGCACTAATCGATGCTACGA\t0\n' | ./target/release/examples/aligned_candidates
```

The first example accepts TSV mode/reference/candidate, buffers all output, and caps input at 8 MiB, 10,000 pairs and 20 million padded-size cells. The second accepts exactly one TSV k/reference/comma-separated-read-segments-or-dot/fixed-pruning-threshold profile, with 1 MiB input limit plus graph/alignment library bounds. Its rows contain candidate bases, offset and CIGAR. Every error exits 2 without stdout; these developer interfaces are not original GATK CLI/error-code implementations.

## Evidence and remaining work

Run `python3 scripts/haplotype_alignment_differential.py` after installing the pinned ignored JAR and local Rust toolchain. Results record direct original raw alignments, controlled caller SNP/single-indel cases, exhaustive short A/C sequence pairs (including explicitly rejected complex cases), and original graph -> original caller CIGAR compositions. Inputs are deterministic synthetic strings only. Candidate sets/CIGARs are compared by bases, and native order preservation is checked separately. Rejection counts are reported rather than discarded. Formatting, strict Clippy, unit tests and targeted existing assembly/likelihood regressions are recorded in `haplotype-alignment-verification.json`.

This supplies aligned candidate CIGARs, not variant events or genotypes. General original left alignment for compound/mixed events, assembler INDEL fallback and all original acceptance filters, event-map extraction/normalization, allele marginalization, genotyping, gVCF production and a complete HaplotypeCaller remain absent. Event extraction is deferred until its reference-coordinate and compound-event contracts can be verified separately. Existing BAI/CSI behavior is unchanged; no upstream command becomes fully implemented in this milestone.

## Provenance

Pinned Apache-2.0 research source URLs and SHA-256 digests are in `haplotype-alignment-source.json`. Rust code, synthetic runner and thin Java adapter are authored for this project using the documented upstream behavior; original license/notices remain retained. No runtime dependency, upstream JAR/source or external genomic dataset is added to the repository.


Milestone 73 adds [restricted candidate-event extraction](CANDIDATE-EVENTS.md) downstream of this module. It supersedes the event-extraction gap only for the documented anchored SNP/single-pure-indel domain; general complex-event handling and genotyping remain absent.
