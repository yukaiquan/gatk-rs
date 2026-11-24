# Isolated single-base deletion and canonical star row — 2026-11-24

Based on private main `0a561f9`. The new isolated `native_deletion_dev` development example completes native gVCF merge and Rust joint genotyping for one single-base deletion, with one or two contributors of the same allele. It uses the existing untouched original synthetic HaplotypeCaller inputs from the insertion/deletion milestone. It does not admit an overlapping real SNP, multiple deletions, multi-base deletions or arbitrary spanning-deletion input.

A later [merge-only overlap entry](OVERLAP-MERGE.md) handles the separately verified deletion/SNP pair; this isolated joint entry still rejects it.

## Native semantics and implementation

At chr1:451, original HaplotypeCaller emits `REF=TC, ALT=T,<NON_REF>`, covering positions451–452, then starts its next reference block at453. Original CombineGVCFs emits:

1. The concrete deletion anchor at451, with its full two-base REF and ordinary pooled native annotations.
2. An interior `REF=C, ALT=*,<NON_REF>` row at452, with only INFO/DP, carried variant AD/PL/SB and the reference sample's current projected evidence when applicable.
3. Reference-only blocks resuming at453.

The strict merger now retains each concrete record's REF string and uses its full reference span for coverage. Only deletion mode introduces a boundary at the interior base. It emits the anchor's two-base REF at its start; at the interior it emits the actual single reference base, the star ALT and DP alone. SNP/insertion modes retain their previous behavior. The underlying legacy `Snp` record name remains internal, but its reference span is explicit.

Deletion mode validates exact two-base reference agreement, a one-base ALT equal to the anchor, and different anchor/deleted bases. Exactly one real variant position is allowed and both contributors must agree on the allele. Source coverage remains contiguous across the two-base event. Source records containing star are not accepted as a substitute for a concrete deletion.

`native_deletion_joint` accepts only the canonical output of this strict merge: one concrete anchor and exactly one star at the next coordinate with the matching interior reference base. It associates that symbolic row with the anchor, then calls the existing indel-prior joint calculation on the concrete event. It does not blindly discard arbitrary star rows or genotype the interior as a second independent variant. Final output contains exactly one deletion record at451, matching original GenotypeGVCFs. High QD still refuses in this isolated developer entry; no shared Gaussian admission is added.

## Original inputs and exact comparisons

`verify_simple_deletion.py --prepared tests/work/simple-indel` reuses `deletion_single` and `deletion_dual` from the prior milestone without changing any source file. Both original input orders are exercised. Source hashes are checked before/after. Every one of the41 intermediate records and the complete final record must match the fixed original commands exactly. Original GenotypeGVCFs independently consumes each Rust intermediate and produces the same final rows. Rust execution uses empty PATH, and pysam independently verifies samples, REF/ALT, record count and AD/PL cardinality. Header provenance/descriptions intentionally differ; header byte identity is not claimed.

## Reference-block boundaries

Four **separately labeled modified diagnostics** split the reference-only sample's block at451 (anchor),452 (interior),453 (after the deletion), or every one of those boundaries. Both input orders compare all intermediate/final data rows against the original commands. These are boundary probes, not relabeled untouched native producer evidence.

The interior-start and each-base cases additionally change that sample's interior DP/MIN_DP to12, GQ36 and PL0,36,540. The star row correctly changes to INFO/DP36 and projected reference PL0,36,540,36,540,540. Its anchor evidence is still evaluated at451. This catches implementations that copy the whole star row from the anchor or use interior evidence to change the anchored call. Block-end splitting is validated by the complete row comparison, including resumed reference records.

## Rejections and output safety

Negative copies cover multi-base deletion, SNP/insertion input, star-as-source, phased genotype, unknown annotation, missing SB, high QD, malformed or duplicate later records, coverage gaps, a real SNP inside the deletion, and two distant single-base deletions. The two-event probe is far enough apart to reach the explicit one-deletion limit. Unsupported suffixes, existing output and existing idx/tbi/csi sidecars are also checked. Directory byte snapshots must remain unchanged on failure, including no partially published VCF or temporary residue.

Both `merge` and `joint` publish only after all validation/computation succeeds, using the existing staged no-overwrite single-file publisher. Destinations remain plain `.vcf`; merge mode contains intermediate gVCF records while joint mode contains the final ordinary VCF. The prior insertion entry continues rejecting deletions, and old SNP entries retain their own constraints.

## Completed regression

Four untouched-native comparisons and eight separate boundary comparisons pass, with56 protection checks. Clippy with warnings denied and356 Cargo tests pass (six existing ignored). The existing insertion suite passes its full rows and46 guards; the many-SNP suite passes ten native comparisons, two diagnostics and43 guards; high-QD trimming and QD-stream regressions pass. The separate stream still has13,778 formatted exact events and29 disclosed one-ULP raw differences.

## Remaining limits

Two diploid samples, one isolated anchored single-base deletion, same ALT from contributors, strict original producer layout, equal contiguous intervals, ACGT reference up to4096 bases, local inputs up to1MiB and joint sample DP1..200 remain. Only the observed canonical star belonging to the unique deletion is handled. Overlap with real SNPs, multiple/longer deletions, general star alleles, alternative reference normalization and broad cohort genotyping remain unsupported. No main CLI registration or full-GATK compatibility claim is made. Existing raw one-ULP caveats in the separate high-QD stream are unchanged.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
# Reuse the prior frozen inputs, or generate new untouched originals:
python3 native-gvcf-oracle/prepare_simple_indel.py --out tests/work/new-simple-indel
python3 native-gvcf-oracle/verify_simple_deletion.py --prepared tests/work/new-simple-indel --out tests/work/check-simple-deletion
target/debug/examples/native_deletion_dev merge REF.fa A.g.vcf B.g.vcf NEW-MERGED.vcf
target/debug/examples/native_deletion_dev joint REF.fa A.g.vcf B.g.vcf NEW-FINAL.vcf
```

Use fresh destinations. [Evidence](simple-deletion-verification.json) records actual full rows, native hashes, boundary probes and rejection reasons. GATK4.7.0.0 is fixed at source `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`; JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. Java and pysam are validation dependencies only. Existing Apache-2.0 GATK/MIT HTSJDK source notices remain. This independently authored orchestration adds no dependency, upstream/OpenJDK implementation or biological dataset. Generated BAM/gVCF/JAR/build files are not committed.
