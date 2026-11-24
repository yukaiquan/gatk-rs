# Four-allele AF and retained-genotype cores — 2026-11-24

Later bounded [pure Rust overlap joint entry](OVERLAP-JOINT.md) validates a separate star-aware mode. The historical scope and evidence below remain unchanged.

Based on7857a44. New isolated Rust components implement four-allele AF inference and three-/two-retained-allele genotype projection. They are **not imported by native merge/joint**, and do not open different-ALT input or produce a multiallelic VCF. The earlier isolated AD/PL mapping is not counted as this milestone's implementation.

## Implemented cores

[AF](four_allele.rs) accepts two explicitly covered diploid samples (DP1..200), normalized ten-value PL bounded at10000, allele order [REF,SNP1,SNP2,NON_REF]. It enumerates all ten genotypes, iterates expected counts with the existing pinned default pseudocount rule [10,.01,.01,.00125], and returns all-reference Phred confidence, separate absence Phred confidence for each real ALT, and two rounded converged MLE counts. It refuses missing/zero-depth input; it does not equate those with covered flat evidence. There is a1000-iteration convergence bound. This is a separate four-allele slice adapted from the established three-allele model, preserving the runtime model unchanged until integration is verified.

[Projection](three_allele_projection.rs) accepts a caller-supplied retention order: [0,1,2], [0,2,1], [0,1] or [0,2]. It subsets Number=G PL, renormalizes after subsetting, assigns the unique minimum genotype in the new order, derives GQ and subsets Number=R AD. It returns raw API GQ (not VCF writer-capped GQ99). Symbolic retained alleles, tied retained genotypes, nonzero NON_REF AD and out-of-budget values refuse. AD is subset, not redistributed to surviving alleles. This component does not decide which ALT survives, infer site annotations or change DP.

## Independent original API comparison

[Verifier](verify_four_allele.py) compiles a Java probe against the pinned original JAR and a Rust executable importing the actual new components. Original APIs are AlleleFrequencyCalculator.calculate and AlleleSubsettingUtils.subsetAlleles using USE_PLS_TO_ASSIGN. Both consume the same explicit diagnostic likelihood inputs; Java does not compute Rust intermediates.

228 AF cases include the preceding unmodified native-gVCF merged likelihoods, twelve MLE-boundary configurations,100 deterministic random normalized pairs and the entire set with ALT1/ALT2 permuted. QUAL and both allele absence Phred values are **equal at nine printed decimals** (observed maximum error0 at that precision); both MLE counts match exactly. Explicit checks confirm permutation exchanges the per-ALT results while retaining site confidence. This is a numerical component comparison, not a bitwise floating-point claim or end-to-end VCF validation.

168 projection cases include both ALT orders and removal of either real ALT, including cases requiring PL renormalization after the original best genotype is removed. GT, raw GQ, every PL and every AD match original API output exactly. Retained ties are deliberately excluded from positive cases and explicitly refused in negative tests. The trim choice is supplied to both implementations; automatic allele selection remains future work.

MLE boundary: both samples' best PL genotypes can yield hard counts[2,0], while original and Rust AF return[1,0] at weaker reference likelihoods. The test records these and further asymmetric examples; counts are not copied from hard GT. Four negative component cases cover nonnormalized PL, unsupported retention, ties and NON_REF depth. [Verification record](four-allele-verification.json) includes counterexamples, pinned JAR hash and a reproducible full trace hash.

Eight real native runtime attempts (two preceding different-ALT producer pairs, both sample orders, both merge/joint entries) still refuse without output or temporary residue. Existing two-site native command regression remains exact for78 intermediate and two final rows per pair, including high-QD late-failure protection.295 Cargo tests pass, six existing ignored; clippy and fmt pass. New isolated components are compiled and tested by the independent harness, not counted as Cargo tests.

## Remaining integration and annotations

1. Determine and reproduce original target ALT ordering and automatic retention/emission thresholds, including an ALT being dropped by inference rather than supplied trimming.
2. Wire ten-value likelihoods and four-value AD through the merger and these cores without losing NON_REF evidence. Preserve explicit missing/zero-depth distinctions; this isolated slice rejects them.
3. Implement and verify multiallelic ExcessHet, per-ALT MLEAC/MLEAF serialization after subsetting, called AC/AF, variant-depth/QD rules and SB aggregation. Existing biallelic annotation functions cannot simply be assumed equivalent.
4. Validate GQ writer capping, full original intermediate/final rows and all unsupported/late-failure output paths before opening the native entry. High-QD shared RNG and other existing limits remain unchanged.

## Reproduction and sources

Requires previous distinct-ALT native fixtures at tests/work/distinct-alt (generated by prepare_distinct_alt.py), Rust and the pinned GATK4.7.0.0 JAR. Synthetic ordinary sequence only.

```sh
python3 native-gvcf-oracle/verify_four_allele.py --out tests/work/four-core-new
python3 native-gvcf-oracle/verify_multi_snp.py --prepared tests/work/multi-snp --out tests/work/four-old-multi
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Original GATK commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8 (Apache-2.0): [AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java), [AlleleSubsettingUtils](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.java). New bounded Rust implementations reuse project model structure; existing upstream provenance and licenses are retained. No new dependency, copied Java implementation or real biological dataset is redistributed.
