> Current extension: [one or two separated SNP sites](MULTI-SNP.md), with per-site single or same-ALT dual contributors. Existing restrictions and output protections remain; earlier single-site descriptions below are historical.

> Current extension: [two same-ALT SNP contributors](TWO-CONTRIBUTORS.md) are now supported by the bounded native developer entries, in addition to the original single-contributor profile described below. Aggregate annotation bounds and output protections remain. Earlier evidence below is historical.

# First unchanged native-producer whole-file merge slice

`native_combine_gvcfs_dev` is a separate, opt-in Cargo example. It directly reads the two **unchanged**, SHA256-frozen original HaplotypeCaller 4.7.0.0 gVCFs, validates their default producer profiles, merges the whole files in Rust, and publishes a new plain gVCF. Java is not a runtime dependency. Original GenotypeGVCFs remains the downstream consumer and oracle; this is not Rust joint genotyping or a formal main-CLI release.

```sh
./scripts/cargo-local build --locked --example native_combine_gvcfs_dev
target/debug/examples/native_combine_gvcfs_dev REF.fa A.g.vcf B.g.vcf NEW.g.vcf
python3 native-gvcf-oracle/verify_merge.py --out tests/work/native-merge-new-run
```

The validation command uses the existing frozen files under `tests/work/native-gvcf-reproduced` (override `--fixture`). It requires their committed hashes; it does not regenerate, delete fields from, or rewrite either producer input. The native executable is run with empty PATH, both input orders are tested, and outputs must be byte-identical. Original CombineGVCFs and GenotypeGVCFs are executed afresh on those same files. Generated data, logs and classes remain ignored. [Initial forward-only measured evidence](merge-verification.json); current mixed-strand extension and regression are in [STRANDS.md](STRANDS.md).

## Actual admission

Synthetic, non-pathogenic developer data only. No claim of arbitrary real-data compatibility. Existing default native schema validation, <=1 MiB regular-file input bounds, and one uppercase ACGT reference contig <=4096 bases apply. Both samples must be distinct and have contiguous, identical covered interval bounds. Exactly one real SNP across the two inputs is required; no indels, extra SNPs, overlapping records, gaps, phasing or multi-sample files. The SNP is an unphased diploid heterozygote, with exactly `GT:AD:DP:GQ:PL:SB`. Numeric budgets, cardinalities, AD/DP/SB agreement, unique heterozygous PL winner, and already capped GQ consistency are enforced. Forward and reverse counts are now admitted with exact four-field SB preservation and the same AD/DP consistency checks; see the independently generated [strand differential](STRANDS.md).

SNP INFO must contain exactly BaseQRankSum, DP, ExcessHet, MLEAC, MLEAF, MQRankSum, RAW_MQandDP and ReadPosRankSum. Unknown, missing, nonfinite and inconsistent fields fail. The limited single-contributor annotation path preserves numeric rank-sum/ExcessHet values and RAW_MQandDP, rather than attempting an unverified multi-variant reduction. MLEAC/MLEAF are checked against the admitted heterozygote and removed as stale, as in the original merger. QUAL is deliberately reset to missing and GT to no-call for downstream genotyping. These are measured original transitions, not discarded evidence hidden by a field-subset comparison.

Reference blocks preserve DP and MIN_DP independently, including positive DP with zero MIN_DP and flat PL. At the SNP, reference PLs are mapped into six-allele-pair order; raw sample DP is retained while INFO DP uses the original preference for MIN_DP when available. SNP INFO depth is checked against its DP. SB is retained without changing its four integers. No GQ/PL is recalculated during merge: input GQ must already equal the retained PL-derived quality capped at99. Unencoded GQ100 is refused by this producer slice. No existing merge, bounded joint, sample projection or Q10 entry was changed.

## Complete result and differences

The original 22/19 input records yield 40 Rust records. All seven leading VCF columns, FORMAT strings, every sample field (including SB), and the complete INFO key set/value sequences compare equal to original CombineGVCFs. INFO numeric spelling is the sole data-line difference: original float formatting changes e.g. `0.000` to `0.00`; Rust preserves the source spelling. Comparison uses exact Decimal values, not a numerical tolerance. Headers differ as documented below. Passing the Rust intermediate to original GenotypeGVCFs gives the **entire final data row byte-for-byte identical** to the original pipeline, including QUAL456.91, GT/GQ/PL/AD/DP, AC/AF/AN, rank sums, ExcessHet, FS, MQ, QD and SOR. This verifies that downstream-relevant SB and raw-MQ evidence survived in this slice; it is not a claim that Rust implements those final annotations.

The Rust intermediate retains the producer schema but does not add unused final-annotation declarations that original CombineGVCFs adds (AC, AF, AN, FS, MQ, QD, SOR). Original GenotypeGVCFs adds the declarations it needs. Rust adds its own source marker. Both original producer command strings, version and dates are preserved under sample-suffixed command IDs to avoid colliding IDs; no fictitious original CombineGVCFs command is emitted. The report lists exact header differences and records original/merged SNP fields. There is no whole-file byte-parity claim.

`GqEncodingProbe.java` locates the GQ ceiling independently using the fixed JAR: genotype objects requested at99/100/465 still return99/100/465; `IntGenotypeFieldAccessors.GQAccessor` and VCF serialization return99/99/99. This demonstrates the writer-boundary cap for those values, rather than attributing it to merge likelihood projection. It does not claim to trace every internal HaplotypeCaller quality calculation.

Validation: 12 malformed/out-of-scope inputs (including unknown/missing annotations, malformed or inconsistent SB, GQ100/98 inconsistencies, phasing, NaN, missing SNP, altered schema, raw MQ depth mismatch, truncated file) fail without output or temporary residue. Ten publication failures cover existing files, directories, dangling symlinks, wrong suffixes, missing parent and index sidecars. A new `.g.vcf` is published only after full validation using the existing staged no-clobber writer; its caller-controlled Unix-directory and ordinary-error cleanup limits apply, not crash recovery. Sidecar prechecks do not lock against concurrent path replacement.

Regression: 201 standard tests passed (6 ignored), 74 example tests passed, fmt and strict all-target Clippy passed. The old bounded merge differential also passed both input orders (10 merged/3 final rows), the second fixture (6/1), and30 refusal checks. No old boundary was weakened to admit these native files.

## Sources and license

The implementation is newly authored for this narrowly bounded profile; original behavior was checked against GATK 4.7.0.0, commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`. Broad Institute Apache-2.0 attribution and root LICENSE/NOTICE apply. In [ReferenceConfidenceVariantContextMerger](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java), the inspected methods are merge, calculateVCDepth/getBestDepthValue, mergeAttributes/removeStaleAttributesAfterMerge, and genotype remapping. They explain no-call/QUAL reset, depth selection and stale count removal; the complete original command verifies the actual resulting annotations.

The GQ writer investigation used HTSJDK5.0.0 [IntGenotypeFieldAccessors](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/variantcontext/writer/IntGenotypeFieldAccessors.java) (Broad Institute2012, MIT) and VCFEncoder. The existing [retained MIT notice](../docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt) contains the corresponding copyright/license terms. No upstream implementation was copied; the small Java probe invokes the installed oracle API. No new dependencies, binaries or biological datasets are redistributed.

This completes only the requested whole-file synthetic slice. General native HaplotypeCaller compatibility, multiple variants, broader annotations/profiles, and fully native joint genotyping remain outside this result. Work stops at this verified increment.
