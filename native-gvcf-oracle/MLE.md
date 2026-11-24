# Model-derived MLEAC/MLEAF in native joint output

The existing `native_joint_dev` now emits MLEAC/MLEAF using the **same converged AF model that computes QUAL**, not a copy of GT-derived AC/AF and not the original producer's stale MLE annotations. It exposes the SNP effective count from the final convergence iteration, rounds it to an integer as the pinned original does, and normalizes by the number of called output alleles (four in the unchanged native profile). Both fields have Number=A. The native merger still removes producer MLEAC/MLEAF before joint inference.

No probability calculation, convergence threshold, likelihood ordering or genotype projection was changed. Only the already calculated final count is exposed. NON_REF participates in the model until inference is complete; the SNP count is selected afterward. Native MLEAF serialization uses three significant decimal digits for the possible quarter fractions, with the endpoint spellings0.00/1.00. The runtime remains pure Rust.

## The requested counterexample and its boundary

Using original GenotypeGVCFs4.7.0.0 on a synthetic combined gVCF, A has PL80,0,80,90,100,120 and B varies only its first PL from1 through12. Both samples are diploid heterozygotes with positive depth. All twelve original outputs have AC2, AF0.500 and AN4. MLEAC is1 for B's first PL1..5 and2 for6..12; corresponding MLEAF is0.250/0.500. Thus the requested5-versus8 counterexample is independently reproduced, and the immediate5-versus6 boundary is also checked.

`site_qual_dev --mle SAMPLE_A SAMPLE_B` executes the shared Rust model and matches all twelve counts, in both input orders. Its original invocation without `--mle` retains its three-column QUAL diagnostic output. The diagnostic has no VCF output and does not infer missing called-allele denominators. The test checks MLEAF against the four called alleles observed in the original output; it does not confuse this with native full-command acceptance.

**These counterexamples have two SNP contributors, outside the existing native merger profile.** This milestone does not relax that bound. A copied native input with a coincident second contributor is explicitly rejected at the actual `native_joint_dev` command with no output or staging residue. The counterexample is original-full-command versus shared-model-diagnostic evidence; it is not a claim that the native command now handles both contributors.

## Actual native command and regression evidence

[MLE counterexamples and component evidence](mle-verification.json) includes215 original AF API comparisons: the12 transition cases,200 deterministic normalized PL pairs, and three reference/flat cases. All SNP integer counts match exactly, without tolerances. Four malformed diagnostic inputs still exit2 with empty stdout. The probability model's existing missing/zero/flat-evidence distinctions remain intact.

[Native command evidence](mle-native-verification.json) covers the five unmodified original HaplotypeCaller strand-pair inputs, both input orders, and three separately labeled GQ-boundary copies. `native_joint_dev` runs with empty PATH and independent HTSlib reads its output. Base columns, every sample field and every emitted INFO field match the original, now including MLEAC/MLEAF. Prior23 refusals/protections and2,205 FS/SOR comparisons pass.

[Depth-annotation regression](mle-depth-verification.json) reruns all nine actual QD/MQ command cases (including two high-QD refusals) and3,811 component cases; all emitted fields are compared, including the new MLE fields. The original AF/QUAL regression passes12 exact VCF QUAL/filter cases,9 default emissions and4 invalid inputs. Full Rust tests:293 passed,6 ignored; fmt and strict all-target Clippy pass. No other repository was modified.

Remaining omitted INFO: AF, BaseQRankSum, ExcessHet, MQRankSum and ReadPosRankSum. **No complete-row parity is claimed.** In particular, producer ExcessHet is not copied into output. RankSum is deferred to an independently verified single-contributor milestone. General multi-contributor merging, multiple variants, missing/zero native evidence, non-default profiles, high-QD RNG, main CLI and gVCF output remain unsupported. Existing no-overwrite and ordinary-failure cleanup guarantees and limits are unchanged.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/verify_mle.py --out tests/work/mle-new
python3 native-gvcf-oracle/verify_joint.py --prepared tests/work/native-strands --out tests/work/mle-native-new
python3 native-gvcf-oracle/verify_depth_annotations.py --out tests/work/mle-depth-new
python3 joint-oracle/site-qual/verify.py --out tests/work/mle-af-new
```

Fresh output directories are required. The existing hash-verified `native-strands` inputs can instead be prepared with `verify_strands.py --prepare-only` as described in JOINT.md. All inputs are abstract ordinary non-pathogenic synthetic data; only the original generator/oracle phase invokes Java. Generated data and logs stay ignored, with compact observations and hashes committed.

## Sources and license

Broad Institute GATK4.7.0.0, commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, Apache-2.0:

- [AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java): final effective counts are rounded for AFCalculationResult, before any GT-derived count is considered.
- [GenotypingEngine](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java): selected model counts become MLEAC; MLEAF divides them by called output alleles and caps at1.

Existing LICENSE/NOTICE and component attribution remain. New Rust glue/diagnostics/tests are independently authored; no second AF algorithm, new dependency, upstream binary, or biological dataset was added.
