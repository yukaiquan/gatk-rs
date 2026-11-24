# Paired single-SNP annotation diagnostic

Follow-up: [cross-RG cleanup diagnosis](CROSS-RG-CLEANUP.md) now establishes the cause of the specific reference-block discrepancy below. It does not relax the one-RG guard.

Based on private main `b30ff21`. `isolated_snp_annotations::paired_diagnostic_records` returns complete, buffered gVCF **data rows only**, with no header or file publication. `paired_annotation_dev BAM FASTA CONTIG:START-END` prints them only after successful validation. It is not an admitted gVCF producer or a paired joint caller.

## Identity and scope

The existing shared row calculation now uses a typed metadata key: original bare QNAME for unchanged unpaired calls; validated source/RG/QNAME/segment for the explicit paired diagnostic. It consumes independently assembled single-SNP likelihoods and matches each column to the untouched original record. Site-covered read counts replace total input-record counts for variant DP. All reads, including mates outside the SNP, remain in the reference-block calculation. No FLAG/name/quality rewriting, supplied SNP coordinate, Java fallback or per-site result concatenation is used.

Only one declared read group is admitted by this diagnostic. Complete proper nonoverlapping FR single-M pairs, existing interval/resource/quality bounds, exactly one independently discovered heterozygous SNP, informative site-spanning matrix columns and the existing RankSum approximation bounds are required. Every original base must be reference or the independently discovered SNP ALT. Reference-only input is not implicitly converted into a successful SNP result. Unknown/output arguments reject; the example has no output file parameter.

SB is calculated from informative allele likelihoods and the covering record's actual strand. BaseQRankSum/MQRankSum use its original base/mapping quality; ReadPosRankSum uses its distance to the original read ends, including bases clipped only for assembly. The existing GATK-derived normal/tie rank rules are reused. Original RankSumTest iterates informative read evidence; ReadPosRankSumTest includes assembly hard-clipped bases in end distances. This is not permission to treat arbitrary overlapping paired evidence as independent fragments. Within this admitted nonoverlapping single-site scope, each fragment covers the SNP at most once, and complete-row comparisons establish the tested statistics.

## Observed results

[Evidence](paired-annotation-results.json): all eight previous variant-bearing samples plus four new samples match **94 complete original gVCF data rows across12 comparisons**, including QUAL, every emitted INFO/FORMAT field, SB, variant NON_REF PL and all flanking reference blocks. Rust runs with an empty PATH. Original BAM and gVCF hashes are verified.

New `correlated-left` samples have28/30 fragments with12/18 ALT fragments, allele-correlated BQ/MAPQ and shifted read starts. `mixed-strand` has24 fragments in each sample with10/14 ALT fragments, both physical mate sides covering the site in different pairs. These expose nonzero statistics rather than all-tie agreement. For example Z in correlated-left gives BaseQRankSum/MQRankSum5.223 and ReadPosRankSum-5.169; mixed-strand Z SB is7,7,5,5 and M SB5,5,7,7. Every full row, not just these examples, is compared.

A third synthetic family reuses QNAMEs across distinct RGs. The first probe matched the SNP row but differed in the reference block551–616: Z PL0,72,770 versus original0,72,593; M0,72,858 versus0,72,593. The pre-guard outputs and original rows are retained. This identifies an interaction with upstream fragment/overlap handling, **not a proven root cause**; no general RG-aware pairing equivalence is claimed. The final diagnostic rejects all multiple-RG inputs rather than emitting these incorrect blocks. The lower-level identity component remains unchanged.

13 final guards cover both cross-RG samples, seven existing malformed pair types, an extra unmodeled variant in the other mate, reference-only input, and two unsupported argument forms. Every failure has empty stdout.487 Rust tests pass, six ignored; strict Clippy/fmt pass. Old production regressions: four joint comparisons/56 guards; eight ordinary outputs,24 byte-identical reference outputs,266 NON_REF comparisons/28 guards.

## Boundaries and next acceptance step

The audit also saves fresh **original-only** CombineGVCFs/GenotypeGVCFs results for three new three-sample cohorts in both input orders. They are acceptance targets, not a Rust merge/final comparison. No paired Rust reference producer, gVCF file writer, header admission change or BAM→joint mode was added. Existing unpaired producers and joint modes remain unchanged.

Automatic approval review rejected the proposed paired file writer/joint entry because the prerequisite multiple-coverage validation was then incomplete. That command did not execute. Work continued only on the allowed diagnostic, counterexamples and regression. The new successful comparisons do not substitute for still-missing Rust whole-cohort merge/final validation. A future separately approved integration must use the same validated identity, keep single-RG/overlap guards, verify truthful producer headers, reference samples, full intermediate/final rows and transactional no-overwrite behavior before opening the narrow workflow. The separately blocked two-site integration was not touched or retried.

## Reproduce

```sh
cargo build --locked --examples
./target/debug/examples/paired_annotation_dev sample.bam ref.fa chr1:301-750
upstream/csi-oracle-venv/bin/python scripts/paired_annotation_audit.py \
  --baseline tests/work/paired-single-snp-v1 --cohort tests/work/rust-cohort-v1 \
  --out tests/work/annotation-new
upstream/csi-oracle-venv/bin/python scripts/paired_annotation_recheck.py \
  --evidence tests/work/annotation-new --baseline tests/work/paired-single-snp-v1 \
  --cohort tests/work/rust-cohort-v1 --out tests/work/annotation-recheck-new
```

Prepare prior synthetic fixtures using [the paired baseline](PAIRED-SINGLE-SNP-BOUNDARY.md). Directories must be new. The first script records comparisons and original-only downstream targets, including unsupported groups; the recheck requires exact rows for admitted cases and explicit refusals for the final contract. Historical pre-guard wrong rows remain evidence only and cannot be produced by the restricted final diagnostic.

All sequence/read material is ordinary abstract synthetic. GATK4.7.0.0/commit0cde69e is the fixed oracle; JAR hash is in the evidence. Apache-2.0 annotation sources and hashes remain in [isolated-snp-gvcf-sources.json](isolated-snp-gvcf-sources.json), with existing LICENSE/NOTICE and upstream notices retained. No dependencies or other repositories changed.
