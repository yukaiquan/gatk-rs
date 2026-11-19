# Mixed SNP/short-indel acceptance — blocked

Milestone 88, GATK 4.7.0.0, baseline private commit f0adb3b. **Mixed calling is not enabled.** No production Rust, default, option, BAI/CSI implementation or dependency changed.

## Reproduce

Run `python3 scripts/mixed_event_acceptance.py`, then `python3 scripts/mixed_event_report_check.py` with the pinned original jar and existing Java oracle setup. Inputs are newly generated synthetic nonpathogen sequence (seed 470088), not redistributed biological data. Reports retain exact commands, input hashes, all original fields and explicit Rust failures.

## Evidence and its limits

Ten BAM/FASTA fixtures cover insertion/deletion, cis/trans, repeat normalization, contig boundaries and attempted anchor-overlap edits. Native joint assembly recovers 36 candidate haplotypes; candidate sets match the original graph probe. The 720 raw PairHMM entries have maximum absolute error 1.7763568394002505e-15. These are component comparisons using original BAM preparation, not equivalent complete callers. Twenty-six reference/pure-event profiles agree; ten mixed candidates explicitly reject. Candidate generation receives reads, never known-event lists. Original event extraction is used only to audit evidence and coordinates.

Twenty actual full original HaplotypeCaller commands run on identical BAM/FASTA (default and labeled controlled configurations). All 40 original VCF records trace to events on independently assembled candidates; their REF spans fit the original active cores. Both records in each of the eight nonoverlap fixtures belong to one active core. Original IGV zero-based starts are converted using pinned IGVUtils/AssemblyRegionWalker semantics. The reported `gatk_only` records mean Rust refused; they are not successful empty Rust calls or matched genotypes. No Rust mixed GT/PL/VCF equivalence is established.

The two attempted overlapping-anchor fixtures normalize to disjoint original events. They do exercise Rust mixed-input refusal, but **do not prove normalized overlapping-event support or a dedicated overlap detector**. A cross-check initially assumed complex anchors; observed original events disproved that assumption. The final report records fixture-edit overlap separately from normalized reference-span overlap. True normalized overlap acceptance remains unverified and unsupported.

Three slice-boundary component fixtures (leading insertion/deletion, terminal insertion) are explicitly refused by Rust without output, while the original EventMap probe returns no event. This records a component difference; it is not evidence of full original command omission. All 20 native BAM entry-point attempts and late-invalid diagnostic inputs suppress partial stdout; inputs remain unchanged.

## Blocking implementation gaps

| Layer | Current behavior | Required next work |
| --- | --- | --- |
| BAM activity composition | `bam_multi_region` accepts single-M reads; activity and completeness manifest are SNP-only | Indel evidence, clipping, coordinate/span ownership and completeness auditing |
| Alignment/normalization | `haplotype_alignment` rejects mixed substitution/indel or multiple gaps | Preserve substitutions through left normalization and compare ambiguous paths; the pure-indel CIGAR rebuild cannot safely be reused by deleting the refusal |
| Site mapping/genotyping | `multi_site` requires equal-length haplotypes and SNP-only events | Validated mixed-event allele mapping, reference spans and spanning-deletion/overlap policy |
| VCF composition | `bam_experimental_vcf --partial-indel` reaches the mixed-event refusal | Only enable after normalization, membership, genotype and emission evidence are independently verified |

The next implementation should start with mixed CIGAR normalization and explicit event-span semantics, rather than bypassing any guard. General HaplotypeCaller equivalence, complex indels, confidence/annotations, phasing and gVCF remain absent.

## Verification and licensing

90 default Rust tests, formatting and strict all-target Clippy pass. Existing retained-indel BAM and regional multi-SNP differential suites pass unchanged. No new runtime dependency or upstream implementation is copied. Existing Apache-2.0 GATK license/notices and third-party notices remain; pinned source hashes and runner hashes are in `mixed-event-source.json` and `mixed-event-verification.json`.
