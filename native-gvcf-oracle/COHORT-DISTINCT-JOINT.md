# Bounded native distinct-ALT cohort: pure Rust final genotyping

Based on private main `e8398e8`. A separate `native_cohort_distinct_joint_dev` example accepts the already validated three/four/five-sample, single-SNP merge profile: exactly two different-ALT heterozygous contributors and remaining reference-only tracks. It reuses the merger, AF recurrence, allele projection, QD, strand, MQ, RankSum and ExcessHet components. It enables only confident retention of both real ALTs; low-confidence/no-call/single-ALT-retention branches and high QD refuse. Older entries retain their behavior.

```sh
cargo build --locked --example native_cohort_distinct_joint_dev
target/debug/examples/native_cohort_distinct_joint_dev joint REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf
# Optional fourth/fifth sources. This entry accepts only the explicit joint mode.
```

All source gVCF schema, sample/count, reference, individual-file and equal contiguous interval restrictions from [the merge contract](COHORT-DISTINCT-MERGE.md) remain. Final sample depth must be1..200. The ordinary VCF is fully computed before one non-overwriting publication; malformed input, unsupported confidence, missing/zero/flat reference evidence, pre-existing outputs/sidecars or invalid destinations cannot publish partial results. This is a development example, not a production CLI or general multi-sample GenotypeGVCFs.

## Reference evidence and the corrected inference boundary

Reference-only samples contribute their actual likelihoods to the cohort AF calculation, including convergence, per-ALT confidence and MLE. They are not dropped or represented by appended output columns. For final reference genotypes, MIN_DP determines DP and the synthesized reference AD, while absent strand evidence stays absent. Donor AD/PL mapping follows the ordered retained alleles; final genotype fields, AC/AF, AN, MLEAC/MLEAF and INFO DP include all admitted samples appropriately. Reference depths do not enter QD's variant-depth denominator. The existing best-ALT likelihood reduction supplies ExcessHet; raw MQ and merged RankSum semantics are reused.

A deliberately weak reference (`PL=0,1,2`) exposed a real command-level discrepancy despite a matching four-allele AF component: initial Rust QUAL838.33 versus original838.38. Original `GenotypeGVCFsEngine.callRegion` remerges with `removeNonRefSymbolicAllele=true` before genotyping. The new native cohort interface therefore excludes NON_REF genotypes and its pseudocount **before** the AF iteration, using the same shared recurrence over the three real alleles. It does not round away the discrepancy or hardcode the fixture. Existing two-sample/star/four-allele interfaces retain their original behavior. After correction the entire weak-reference VCF row, not only QUAL, agrees.

Pinned sources: [GenotypeGVCFsEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java), [ReferenceConfidenceVariantContextMerger](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java), [GenotypingEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java) and AlleleFrequencyCalculator (Apache-2.0). Existing HTSJDK MIT attribution and other notices remain. No new dependency or upstream source implementation is copied.

## Independent API and full-command evidence

The pinned original GATK4.7.0.0 JAR SHA256 is882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Positive producer fixtures are the earlier unchanged ordinary nonpathogenic synthetic HaplotypeCaller gVCFs, not edited diagnostic substitutes. Rust runs with empty PATH and never invokes Java; Java is the independent verification oracle only.

```sh
python3 native-gvcf-oracle/verify_cohort_distinct_components.py --out tests/work/cohort-joint-components
python3 native-gvcf-oracle/verify_cohort_distinct_joint.py --prepared tests/work/cohort-distinct-native --out tests/work/cohort-joint-native
python3 native-gvcf-oracle/verify_cohort_distinct_reference.py --out tests/work/cohort-joint-reference
```

The API oracle compares3132 four-allele AF cases,3126 three-real-allele AF cases and24 native-derived projection cases, including ALT permutations. Phred outputs agree at nine decimals; MLE and projection fields agree exactly. Four-allele cases include six two-sample controls; broader random/weak component diagnostics do not expand the native entry contract. Six witnesses in each AF mode change MLE when only reference likelihoods change. For example, three-real-allele diagnostic n3/reference1/ALT11 has MLE1,1; changing reference strength to120 gives1,0. Such low-confidence cases remain closed in the native command. [Component evidence](cohort-distinct-components-verification.json).

Complete native command checks cover all six three-sample input permutations and four selected permutations each for four/five samples. All intermediate records and complete final VCF data rows match the pinned original, including ALT/sample order, PL/AD/GT/GQ/DP, QUAL, AC/AF, AN, MLEAC/MLEAF, MQ, RankSum, QD, ExcessHet and FS/SOR. These are14 full comparisons, not exhaustive four/five-sample permutations. Source hashes are unchanged and header sample columns match; full provenance/header text is not claimed byte-identical. [Native records and76 protection checks](cohort-distinct-joint-verification.json).

A separately labeled diagnostic group changes only reference records: weak likelihoods or MIN_DP distinct from DP. Six full-command outputs match, and six zero/flat-reference counterexamples refuse without new output. These edited records are not represented as untouched producer evidence. [Reference diagnostics](cohort-distinct-reference-verification.json).

The remaining next scope is lower-confidence allele retention/no-call and wider contributor/site/variant shapes; none is enabled here. Numerical agreement on bounded evidence is not an assertion of general bit-exact GATK compatibility.

## Regression results

455 all-target Rust tests pass, six existing ignored (shared tests compile into multiple examples). Clippy with warnings denied, fmt and all-example builds pass. Legacy four-allele API228 AF/168 projection cases retain exact results, and older four-mode24 native comparisons/110 guards plus same-ALT cohort16/69 pass. No existing input profile is expanded implicitly.

A separate [single-retained-ALT cohort entry](COHORT-TRIM-JOINT.md) now validates trimming on untouched low-depth native producers. This full-retention entry keeps its original admission rule and rejects trimmed-ALT results.
