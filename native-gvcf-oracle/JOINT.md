> Current extension: [one or two separated SNP sites](MULTI-SNP.md), with per-site single or same-ALT dual contributors. Existing restrictions and output protections remain; earlier single-site descriptions below are historical.

> Current extension: [two same-ALT SNP contributors](TWO-CONTRIBUTORS.md) are now supported by the bounded native developer entries, in addition to the original single-contributor profile described below. Aggregate annotation bounds and output protections remain. Earlier evidence below is historical.

# Native producer input to bounded pure Rust joint output

`native_joint_dev` accepts the same two unmodified synthetic GATK 4.7.0.0 producer files as the native merge example, calls that exact merger in memory, then uses the shared Rust AF posterior and sample projection workflow. It writes one ordinary VCF. Java is not a runtime dependency; it is used only to generate inputs and independent oracle results. The old minimal-schema `bounded_joint_dev` now uses the same `joint_workflow.rs`; its existing admission and header-only low-confidence behavior remain unchanged.

```sh
./scripts/cargo-local build --locked --example native_joint_dev
# Run only on synthetic developer inputs satisfying the restrictions below.
target/debug/examples/native_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
```

## Bounds and fields

All [native merge restrictions](MERGE.md) still apply: default pinned producer schema, two distinct diploid samples with identical contiguous covered spans, one real heterozygous SNP in one input, a reference block in the other, one bounded ACGT contig, and no unknown annotations or malformed evidence. The native joint path additionally requires positive DP <=200 in both samples at the SNP; nonflat, normalized, uniquely winning retained PL; MIN_DP equal to DP when present; one SB contributor with total3..200; and both site and SNP QUAL >=30. Low confidence, zero coverage, absent evidence, positive-depth flat PL, ambiguous ties, or a depth mismatch are explicitly rejected here, not recoded as missing or silently emitted as an empty result. Six PLs enter the existing site model before projection to three; original missing/zero/flat distinctions remain intact in the shared legacy components.

GQ is `min(second retained normalized PL,99)` for this explicit native mode; PL itself is unchanged. The old standalone projection mode still rejects its previously unsupported GQ>99 likelihood boundary. Reference-block AD is inferred only under the existing reference-shaped likelihood rule; reference SB is never invented.

Output base columns, all sample fields and all INFO observed in the five frozen native fixtures now match original final data rows exactly. RankSum is propagated from the sole contributor with measured serialization; ExcessHet is recomputed from projected genotype likelihoods; AF uses called AC/AN independently of model-derived MLEAC/MLEAF. See [current final INFO contract and evidence](FINAL-INFO.md). Headers/provenance and general tool behavior are not byte-identical. Optional absent/dot RankSum is the only additional annotation admission; other profile restrictions remain. Raw QD >=35 and shared RNG behavior are still explicitly unsupported.

FS is the two-sided hypergeometric test with the pinned log-probability inclusion rule and Phred conversion; SOR uses four ordered SB counts and pseudocounts. Because this narrow path has one contributor and total>2, it contributes to both annotations. Total<=200 avoids the original large-table rescaling branch; larger tables are refused, not approximated.

New plain `.vcf` destinations only. Existing output, dangling output link, directory, index sidecar, missing parent, gVCF and compressed suffixes fail. Validation and calculation finish before the shared staged no-clobber writer publishes. Ordinary failures leave no new output or staging residue and preserve existing files. Existing filesystem/concurrent-directory and crash-recovery limitations of the writer remain; this is not a multi-file atomic transaction.

The current command additionally refuses raw QD >=35 and unsupported MQ moments; earlier acceptance evidence below is a dated snapshot.

## Reproduce and inspect evidence

```sh
./scripts/cargo-local build --locked --examples
# Generate fresh original inputs/oracles; do not edit either producer gVCF.
python3 native-gvcf-oracle/verify_strands.py --out tests/work/joint-input-new --prepare-only
python3 native-gvcf-oracle/verify_joint.py --prepared tests/work/joint-input-new --out tests/work/joint-check-new
```

Use fresh output paths. JAR SHA256 is checked, prepared inputs/oracles are hashed before and after, and the Rust processes run with empty PATH. Independent HTSlib reads each output. The executed run reused the already generated, hash-verified five strand cases under `tests/work/native-strands`; it did not rerun HaplotypeCaller needlessly. Java was rerun for the three separate modified diagnostic PL boundary cases and the annotation component oracle.

[Measured evidence](joint-verification.json), 2026-11-23:

- Five unmodified producer pairs: forward, unequal mixture, balanced, all-strand flip, reference-sample-only flip. Both input orders are byte-identical. All emitted fields match their original oracle exactly, including the intermediate four-count SB and missing reference SB. Forward FS/SOR=0.000/0.693; mixed and both flips=19.109/2.610; balanced=0.000/0.693.
- Three **separately identified modified diagnostic** PL cases at98/99/100 compare full original CombineGVCFs + GenotypeGVCFs to the pure Rust path. They validate GQ capping without being mislabeled unmodified producer acceptance. The natural producer case has retained PL465 and GQ99.
- 2,205 exact formatted FS/SOR comparisons to the pinned Java APIs: every nonnegative table with total3..12, plus400 deterministically sampled tables at totals24,60,199,200. No score tolerance or case-specific override is used.
- 23 input/output refusal checks, including low confidence, inconsistent/missing SB, unknown annotations, phased genotype, corrupt input, GQ inconsistency, zero/flat/mismatched depth, existing output, links, directories and suffixes. No partial output or temporary residue.
- Regression: all-target Rust tests286 passed,6 ignored; fmt and strict all-target Clippy passed. Old sample projection differential:12 legacy samples,22 boundary cases,4 AF handoffs. Old minimal-schema joint loop:4 cases in both orders and18 refusal/protection checks.

No main CLI command, general native GenotypeGVCFs, indels, multiple SNPs, larger cohort, real-data support, or gVCF output was released. The next annotation work must validate its own semantics, especially QD's depth selection and shared RNG; it must not fill omitted fields from this fixture's constants. biotools and OatDB are unchanged.

## Provenance and license

New Rust workflow glue, bounded math implementation and synthetic tests were authored for this project; existing model and projection implementations are reused, not copied into a second algorithm. No new runtime dependency or upstream binary/dataset is redistributed. Existing Apache-2.0 LICENSE and notices apply. Behavioral research targets GATK commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8` (4.7.0.0, Broad Institute, Apache-2.0):

- [FisherStrand](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/FisherStrand.java)
- [FisherExactTest](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/FisherExactTest.java)
- [StrandOddsRatio](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.java)
- [StrandBiasTest](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java)

GQ encoding research uses HTSJDK5.0.0's writer accessor, whose retained MIT notice and original probe are linked in MERGE.md. No Java implementation is linked into the runtime.

Current MLE milestone: [MLE.md](MLE.md) distinguishes model-count counterexamples from the unchanged single-contributor native command profile. Earlier evidence above retains its dated coverage.
