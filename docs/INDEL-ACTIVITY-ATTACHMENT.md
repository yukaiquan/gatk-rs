# Varied-span short-indel activity and attachment (milestone 95)

A separate **test-only** BAM/FASTA path now connects native activity inference, regional read attachment, two-stage clipping, candidate assembly and biallelic genotyping for short insertions/deletions and nonoverlapping SNP-plus-indel events. It does not require all reads to share one span. Original intermediate files and variant positions are never inputs to Rust; native executions run before the original commands with an empty PATH. Production commands, defaults and the preceding audit paths remain unchanged.

## Activity evidence and clipping

Pinned GATK 4.7.0.0 treats a mismatch, a deleted reference position, and both aligned bases adjacent to an insertion/deletion as nonreference pre-assembly evidence. Inserted bases consume no reference positions. Deletion positions use the default reference-model deletion quality 30 and bypass the ordinary minimum-base-quality gate. This differs from treating all aligned bases as ordinary SNP evidence.

The new explicit `ref_vs_any_likelihoods` API accepts classified observations and preserves the existing SNP adapter's arithmetic. The bounded test path derives the classifications from native decoded CIGAR and reference bases, then uses the existing posterior, smoothing and region partitioning modules. It does not infer activity from known VCF events or original output.

The new `hard_clip_internal_indel_region_preserving_hard_clips` API accepts optional terminal hard clips surrounding one retained internal gap. It preserves accumulated hard-clip lengths across both clipping steps and slices bases and quality arrays together. A separate validated reference-span helper counts deletions but not insertions or hard clips, preventing erroneous overlap/coverage checks based on read length. Cuts touching or removing either indel flank remain errors. Existing single-pass clipping APIs keep their old input policies.

## Independently validated scope

The path inherits the small-contig and evidence bounds from milestone 94: one matching ACGT contig at most 2,000 bases, one sample, unique coordinate-sorted primary unpaired reads, MAPQ60/Q40, and bounded native DAG assembly. Input CIGAR is single M or M–I/D–M with one internal gap of at most 32 bases; one or two active cores are permitted. Each active core can contain at most one distinct indel plus disjoint SNPs. This stage's positive fixtures exercise one-base insertions/deletions and a three-base deletion; it does not establish every accepted gap length or graph shape as GATK-equivalent.

Read attachment and both clipping steps are based on native activity and events. Retained scoring reads must cover all regional events. Every candidate event must lie in its owning core. Trimmed assembly must reproduce exactly the projected candidate set; merging candidates, altered nonreference flanks, out-of-core events, partial-site evidence, ambiguous raw-read event normalization, unsupported graphs, disqualified evidence and insufficient heterozygous support fail explicitly. The observed-event manifest audits completeness only; it does not seed assembly or produce output calls.

The two-region positive fixture has one insertion region and a separate SNP region. Arbitrary two-indel-region combinations, overlapping variant-bearing padding, reads whose clipping cuts through an indel, paired reads and indel/soft-clip streaming generalization remain outside the demonstrated scope. No command or public caller opt-in is opened.

## Evidence and exactness

`indel-activity-attachment-results.json` contains nine synthetic nonpathogen BAM/FASTA scenarios under both original default and controlled EXACT/NONE/k15/JAVA settings. All 18 complete HaplotypeCaller comparisons pass: active-core boundaries, actual scoring windows, candidate sets and prepared-read multisets agree, and CHROM/POS/REF/ALT/GT/PL/GQ/AD match without tolerance. There are 16 output records per configuration.

Positive scenarios separately cover insertion, deletion, nonoverlapping SNP+insertion, SNP+deletion, long reads clipped at both region boundaries, left and right contig endpoints, two unambiguously owned activity regions, and a three-base deletion. Eight negative classes in both configurations reject paired reads, low quality, duplicate names, partial-site evidence, overlapping-core ownership, three activity regions and late BGZF CRC/truncation errors. Neither VCF nor trace is written on these failures.

`indel-activity-attachment-clipping-results.json` independently invokes original `AlignmentStateMachine`, `ReferenceConfidenceModel` and the original activity posterior on the same BAM/FASTA. All 9,000 locus probabilities match exactly. It also checks 20 original two-stage clipping flows, comparing 400 attached and 400 twice-clipped records for membership, coordinates, CIGAR, bases and final order. These are component-level checks; the window/candidate/quality and VCF checks above are from complete original commands. Gap-cut rejection and repeated-versus-direct clipping equivalence are additionally covered by Rust unit tests for insertion and deletion.

`indel-activity-prior-results.json` records the preceding 26 mixed-window cases and eight SNP-attachment cases, both in two configurations, plus the preceding clipping/negative checks. Historical reports are restored byte-for-byte after comparison. Existing SNP activity evidence and retained-indel BAM/VCF differential suites also run; their historical validation boundaries are not enlarged by this stage.

Reproduce after obtaining the pinned GATK JAR and local Rust toolchain:

```sh
python scripts/indel_activity_attachment_audit.py
python scripts/indel_activity_attachment_clipping.py
python scripts/indel_activity_prior_regression.py
python scripts/activity_evidence_differential.py
python scripts/bam_indel_vcf_differential.py
./scripts/cargo-local test --locked
./scripts/cargo-local test --locked --examples
./scripts/cargo-local clippy --all-targets --locked -- -D warnings
```

The new ignored integration test is `bam_indel_activity_audit::audit`; its runner passes only BAM, FASTA, PCR model and output/trace paths through environment variables. QUAL, FILTER, INFO annotations, DP, phasing, gVCF/reference confidence and general calling remain unavailable. The small-contig path scans BAM; native BAI/CSI functionality elsewhere is unchanged. The next concrete gap is ownership across overlapping variant-bearing padded regions, with independent tests ensuring no lost or duplicate calls before broadening admission.

Final validation: 169 default checks, 65 example checks, formatting and all-target Clippy passed. Counts, exactness assertions and source/runner hashes are recorded in `indel-activity-verification.json`.

## License and provenance

This is a modified bounded Rust implementation following Broad Institute GATK's Apache-2.0 semantics. Exact source hashes, original APIs and reused provenance are in `indel-activity-source.json`. `LICENSE` and `NOTICE` retain attribution and dependency notices. No new runtime dependency, upstream Java/JAR or external biological dataset is redistributed.
