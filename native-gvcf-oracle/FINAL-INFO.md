# Native single-contributor final INFO — 2026-11-24

The existing two-sample, single heterozygous SNP developer pipeline now emits all INFO fields observed in its five frozen native producer fixtures. Complete final **data rows** match GATK 4.7.0.0 byte-for-byte; headers, provenance and general tool behavior are not claimed identical. There is no main CLI release or general joint-genotyping expansion.

## Semantics and boundaries

* BaseQRankSum, MQRankSum and ReadPosRankSum carry the sole SNP contributor's evidence. They are not recalculated from nonexistent reads or combined across multiple contributors. Each field may be absent or `.`; both are omitted as measured in the original. Unknown annotations, nonfinite/list/empty values and values outside the existing absolute 1000 budget refuse.
* HTSJDK numeric serialization applies at both merge and joint stages. For example -1.275 becomes -1.275e+00, zero becomes 0.00, and 1.375 becomes 1.38. A diagnostic 0.9995 first becomes 1.000 and finally 1.00. Signed and scientific branches and decimal half-up boundaries are explicitly tested; this is a bounded formatter, not a general Java formatting implementation.
* ExcessHet is recalculated from the two retained diploid PL vectors, normalized genotype probabilities, rounded genotype counts with upstream tie rules, and the exact right-tail conditional heterozygosity probability. It never copies the input annotation. Deliberately stale input17.125 becomes merged17.13 but final0.0000. Independent component cases include nonzero1.7609, so zero is not hardcoded. Pedigrees, GQ-only inputs, missing genotypes and larger cohorts are not admitted.
* AF uses called AC/AN. MLEAC/MLEAF continue to use the existing AF model; neither substitutes for the other. Native INFO keys are serialized in sorted order and all emitted fields have declarations.
* All existing positive-depth, PL, sample, SNP, resource, raw QD<35, SB and no-clobber restrictions remain. No high-QD RNG, multiple SNP contributors, arbitrary annotations, indels or general producer profiles are enabled.

## Actual validation

14 original CombineGVCFs→GenotypeGVCFs command diagnostics cover all seven absence combinations, dot, zeros, negatives, tiny values and decimal boundaries. Rust merge INFO maps and complete final data rows match exactly. Five malformed RankSum inputs fail both developer entries without output or staging residue. The original input files are hashed before/after; Java generates oracle outputs only, while Rust runs with an empty PATH.

Independent original components match 4,311 formatting inputs and 9,409 pairs of normalized PL vectors, including ties and extreme likelihoods. Component acceptance does not expand the native command profile. Five unmodified producer fixture pairs additionally verify complete final rows, reverse input order, 23 refusal cases and 2,205 FS/SOR tables. The native merger regression verifies 40 intermediate records (its historical numeric-spelling comparison), final downstream row equality, 12 input refusals and 10 publication refusals. QD/MQ regression passed nine command cases (including two high-QD refusals) and 3,811 independent component comparisons. Cargo all-target tests: 295 passed, six existing ignored; clippy with warnings denied and fmt check passed.

Evidence: [command cases](final-info-verification.json), [component cases](info-components-verification.json), [native regression](final-info-native-verification.json), [depth regression](final-info-depth-verification.json).

## Reproduction

Use fresh output directories and the pinned upstream JAR already documented in JOINT.md. Generate the ordinary synthetic producer fixtures with verify_strands.py if needed; no real samples or pathogenic references are used.

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/verify_final_info.py --out tests/work/final-info-new
python3 native-gvcf-oracle/verify_info_components.py --out tests/work/info-components-new
python3 native-gvcf-oracle/verify_joint.py --prepared tests/work/native-strands --out tests/work/info-joint-new
python3 native-gvcf-oracle/verify_depth_annotations.py --out tests/work/info-depth-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --check
```

## Sources and licensing

Behavior targets GATK4.7.0.0 commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8 (Apache-2.0): [ExcessHet](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/ExcessHet.java), [GenotypeUtils](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/GenotypeUtils.java), and [ReferenceConfidenceVariantContextMerger](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java).

HTSJDK5.0.0 (MIT): [VCFEncoder.formatVCFDouble](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/vcf/VCFEncoder.java) and [VariantContextUtils.calculateChromosomeCounts](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/variant/variantcontext/VariantContextUtils.java). Existing [MIT notice](../docs/third-party-notices/HTSJDK-5.0.0-AbstractVCFCodec-LICENSE.txt) retained. Rust code and diagnostic harnesses are independently authored; no new runtime dependency or upstream implementation is redistributed.
