# Bounded three-sample biallelic SNP joint output — 2026-11-24

Based on private main `1c41961`. The independent `native_three_joint_dev` example now runs the already validated three-sample merge followed by pure Rust joint inference and annotations, producing one ordinary VCF. Original Java is used only by the independent oracle. The existing four-profile command and two-sample APIs keep their original sample-count contracts.

## Exact native admission

Exactly three diploid native producer tracks, one biallelic SNP position, one or two supported heterozygous contributors using the same ALT, and at least one entirely reference-only source. All prior strict native schema, reference, contiguous interval, source quality, depth and resource limits from [the merger](THREE-SAMPLE-MERGE.md) remain. Native projected genotypes in the producer evidence are0/0 and0/1; component validation of1/1 does **not** admit homozygous-ALT native source records.

Only confident retained SNPs are accepted. Native DP must be1..200, flat likelihoods refuse, all three projected samples must be called (AN6), and QD>=35 refuses without a random fallback. Different ALT, missing/zero-depth native evidence, three concrete contributors, indels, multiple sites, arbitrary symbolic alleles and larger cohorts remain outside this entry. No existing profile silently accepts a third input.

## Reused calculation with explicit three-sample interfaces

The AF, QD and ExcessHet implementations use shared private calculation code with separately typed two- and three-sample public wrappers. No algorithm is duplicated. AF accumulates evidence from all three likelihood vectors before projection and returns converged MLE counts separately from hard GT counts. The final workflow derives called AN and uses it for AF/MLEAF; it requires exactly6 called alleles in this entry. QD includes only variant-sample AD and follows the already validated alternate-depth>1 restriction/fallback across all three samples. ExcessHet recomputes its likelihood-derived genotype counts across all three, never copies input INFO. All sample columns are written in the validated sorted order.

One/two source variant contributors still feed the existing FS/SOR and native merger-selected MQ/RankSum annotations. The three-sample path does not invoke the two-sample Gaussian stream; its high-QD bound is explicit. The complete final row is computed before the staged no-overwrite publisher is invoked. A malformed trailing input or unsupported inference cannot publish a partial result.

## Independent component validation

`verify_three_components.py` compiles pinned original GATK4.7.0.0 API probes and separate Rust probes importing the actual shared implementation. It covers:

- 330 AF/MLE comparisons: two native likelihood triples,12 weak-evidence boundary triples, a positive-depth flat-likelihood triple and40 deterministic random triples, each with all six sample permutations. QUAL and retained-ALT confidence match at nine printed decimals; MLE counts match exactly. Sample permutation invariance is checked independently. This is not a bitwise floating-point claim.
- 343 ExcessHet cases from all three-sample combinations of seven normalized likelihood patterns, including0/0,0/1,1/1, flat and weak/tied evidence.
- 63 QD cases covering all nonempty combinations of reference, heterozygous single-alt-read, heterozygous multi-alt-read and homozygous-alt samples; original depth denominator and formatted QD both match exactly.
- Three retained-genotype projections independently match original GT, capped GQ, PL and AD for0/0,0/1 and1/1. These are component diagnostics, not new native producer admission.

There are114 AF comparisons where the posterior MLE count differs from the minimum-PL hard ALT-copy count. Reproducible examples are retained so replacing MLE with AC would fail. [Component evidence and trace hash](three-components-verification.json).

## Complete native command evidence

The existing unchanged original `single` and `same_alt` producer families are run in all six input orders. Source hashes are checked before/after. Fresh original CombineGVCFs and GenotypeGVCFs supply independent expected rows. Rust uses only the reference and original source gVCFs, with empty PATH. It does not consume original intermediate/final results.

Every one of55 intermediate rows and the complete final row matches in all12 comparisons. Original GenotypeGVCFs also reads the Rust intermediate with identical final rows. Sorted sample order remains A,B,C, with distinct24/20/14 depth evidence. The original native outputs are:

| Family | AN | AC / AF | MLEAC / MLEAF | QUAL | QD | ExcessHet |
| --- | --- | --- | --- | --- | --- | --- |
| single |6|1 /0.167|1 /0.167|456.29|19.01|0.0000|
| same ALT |6|2 /0.333|2 /0.333|841.16|19.12|0.9691|

These values are observations, not constants in Rust. The equality assertion includes every final field, including all sample GT/GQ/PL/AD/DP and INFO annotations; header provenance/descriptions intentionally differ. Six original different-ALT permutations remain separately recorded diagnostics and explicit Rust refusals. [Complete rows and refusal evidence](three-joint-verification.json).

40 protection checks include source/order/arity errors, no reference-only sample, third-track corruption/gaps/unequal endpoints, different ALT, duplicate samples, low-confidence and high-QD diagnostic copies, existing files/sidecars, invalid suffixes and missing parents. Output-directory byte snapshots must remain unchanged on refusal. Old four-profile input arity is explicitly checked.

## Build and reproduce

```sh
./scripts/cargo-local build --locked --examples
# Generate only if this source directory does not yet exist:
python3 native-gvcf-oracle/prepare_three_native.py --out tests/work/three-native
python3 native-gvcf-oracle/verify_three_components.py --out tests/work/three-components-audited
python3 native-gvcf-oracle/verify_three_joint.py \
  --prepared tests/work/three-native --out tests/work/three-joint-final
# Verification directories must be fresh.
target/debug/examples/native_three_joint_dev REF.fa A.g.vcf B.g.vcf C.g.vcf NEW.vcf
```

A standard Rust installation can use `cargo build --locked --example native_three_joint_dev`. Runtime needs neither Java nor Python. Output must be a new plain `.vcf`, with an existing parent directory and no conflicting index sidecars. This is a bounded developer command, not general GenotypeGVCFs or full GATK compatibility.

## Sources and licenses

The implementation reuses independently authored models validated against pinned GATK4.7.0.0 AlleleFrequencyCalculator, QualByDepth, ExcessHet, GenotypeUtils and allele-subsetting APIs, as cited by the existing component documentation. GATK Apache-2.0, HTSJDK MIT and all existing notices remain. No new dependency, copied upstream implementation, real sample or biological dataset is added. Only gatk-rs changes.
