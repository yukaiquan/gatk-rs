# Ordinary QD and raw-statistic MQ in the native joint example

The existing two-sample, one-SNP developer entry now emits QD and MQ. It still uses the native merge validator, the shared AF posterior and sample projection, and one new ordinary VCF output. There is no Java runtime call, new main CLI, external dataset, dependency, or change to any other repository.

## Implemented semantics and limits

QD uses the unrounded posterior QUAL and the **called projected genotypes**, not input no-call GT or the total site INFO/DP. For variant genotypes, positive AD sums are accumulated. If any variant sample has alternate AD greater than1, use only those samples' AD sums; otherwise use all variant samples' AD sums. Reference genotypes never contribute. Missing/zero AD, missing genotypes and read-likelihood fallback remain unsupported in this component; the existing native validator already requires positive consistent evidence. The component accepts two variant genotypes for isolated comparison, but **the command still requires exactly one heterozygous SNP contributor and one reference sample**.

Raw QD **>=35 is explicitly refused before publication**, because the original shared Gaussian RNG branch has not been implemented. This is a restriction, not an approximation. The threshold is applied to the unrounded number: a valid raw QD just below35 may be displayed as `35.00`. No fixed substitute, per-site seed reset, or claim of RNG compatibility is made.

MQ is `sqrt(raw_square_sum/raw_read_count)` from the preserved `RAW_MQandDP`. It does not divide by site INFO/DP or reconstruct reference-sample MQ. The inherited native sum budget is <=1,000,000; positive raw count is <=200 and still must match the SNP sample DP under the merger's existing restrictions. Impossible moments above `count*254^2`, missing/legacy keys, zero count and malformed tuples are refused. No relaxation of producer schema or depth consistency is introduced.

Both fields use decimal half-up formatting to two places. Differential cases exposed why Rust's default fixed formatter is insufficient: values1.005 and2.675 become1.01 and2.68 in the original, but1.00 and2.67 with the default Rust formatting; raw MQ1,64 likewise yields0.13 rather than0.12. The bounded formatter rounds decimal digits, with direct original comparisons across decimal half boundaries. It is not a general Java formatting library or support for arbitrary exponents/locales.

## Actual validation

[Measured evidence](depth-verification.json) uses pinned GATK4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365` with OpenJDK21.0.13. All biological inputs are small deterministic ordinary non-pathogenic synthetic fixtures.

Nine **actual-command** cases run original CombineGVCFs + GenotypeGVCFs independently, and `native_joint_dev` with empty PATH:

- A newly generated BAM has reference-support reads at MAPQ40 and alternate-support reads at60. Original HaplotypeCaller writes its gVCF, which is passed unmodified to both paths alongside the frozen second producer file. MQ=50.99 is obtained from RAW_MQandDP62400,24, not a hardcoded fixture value.
- Three explicitly modified diagnostic pairs keep raw MQ fixed while changing reference sample depth24/48/72. Final INFO/DP changes48/72/96 while MQ stays50.99 and QD stays19.04.
- Diagnostic alternate AD1 versus2 checks the ordinary fallback/restricted-depth paths without opening a two-variant-sample command profile.
- Likelihood boundary cases include a passing raw QD below35 that displays35.00 and two values above the threshold. The high cases exit2 without new VCF or staging residue. Their original randomly adjusted QD values are recorded, not reproduced by guessing.

For all seven accepted command cases, base columns, every emitted sample field and all emitted INFO match the original exactly, including prior GT/PL/AD/GQ/DP/QUAL/FS/SOR. The original outputs' remaining annotations are retained in the report for inspection. This is still **not complete-row parity**: AF, BaseQRankSum, ExcessHet, MLEAC, MLEAF, MQRankSum and ReadPosRankSum remain explicitly omitted.

The independent annotation probe compares3,811 inputs:3,809 ordinary QD/MQ pairs match exactly; two high-QD cases correctly refuse in Rust. Cases include AD9,1 plus8,2 -> denominator10, two9,1 ->20, hom-ref exclusion, raw MQ independence from INFO/DP24/48/96, decimal half boundaries, and300 deterministic varied depths/moments. A single reset of the Java shared RNG gives QD34.99 unchanged, then35 ->25.36 and45 ->28.73; these are measurements only. Java VariantContext stores log10 error, so the probe passes its actual decoded QUAL to both annotation functions to avoid introducing an unrelated one-ULP log10 roundtrip difference. This alignment is **component-only**; the command tests independently compute their entire joint result and read no original intermediates.

The full component trace remains in ignored `tests/work`; its SHA256, generation rule, sample observations and aggregate counts are committed. No tolerance is used. [Current legacy regression evidence](depth-joint-verification.json): all prior five unmodified strand-pair cases, three GQ-boundary command diagnostics,23 input/output refusals and2,205 FS/SOR comparisons pass with the added fields. Full Rust regression:290 passed,6 ignored; strict all-target Clippy and fmt pass. The unchanged minimal-schema joint entry passes its four original command cases and18 protections.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
# Existing hash-verified fixtures may be reused; alternatively prepare them afresh:
python3 native-gvcf-oracle/verify_strands.py --out tests/work/depth-input-new --prepare-only
python3 native-gvcf-oracle/verify_depth_annotations.py --fixture tests/work/depth-input-new/forward --out tests/work/depth-new
python3 native-gvcf-oracle/verify_joint.py --prepared tests/work/depth-input-new --out tests/work/depth-regression-new
```

Use fresh output directories. The scripts verify producer/oracle hashes before and after, never edit the source gVCFs, and label diagnostic copies separately from real producer files. Existing no-overwrite and ordinary-failure cleanup limits remain. No general high-QD, gVCF output, larger-cohort or main CLI support is claimed.

## Provenance

Implementation and fixtures are newly authored, with existing project Apache-2.0 licensing and retained Broad Institute notices. No upstream source or runtime library was copied into the executable. GATK semantic sources, pinned at `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`:

- [QualByDepth.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth.java)
- [RMSMappingQuality.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/RMSMappingQuality.java)
- Java decimal formatting contract: [Formatter](https://docs.oracle.com/en/java/javase/21/docs/api/java.base/java/util/Formatter.html). The executable oracle, rather than documentation alone, supplies the compatibility evidence.
