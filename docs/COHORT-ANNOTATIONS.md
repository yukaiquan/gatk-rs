# Artificial 6/12-sample annotation evidence

Update: the later [block-partition milestone](COHORT-BLOCK-PARTITIONS.md) removes the aligned-three-row assumption within this internal artificial profile. This page records the original aligned evidence.

This is internal algorithm evidence, **not native producer admission or production cohort support**. Public CombineGVCFs/GenotypeGVCFs sample limits and all caller contracts are unchanged. Inputs are honestly labeled `gatkrs-artificial-cohort-diagnostic`, with a 100-base artificial reference, one SNP, positive depths, complete coverage and three aligned records per sample. No BAM, HaplotypeCaller, flat-terminal-block or multisite experiment was run.

## Actual correction

The shared merge code previously selected the upper value for two contributors but the first value for more than two. That shortcut was adequate for its admitted one/two-contributor profiles, but is incorrect for larger contributor sets. `bounded_annotations::merged_median` now sorts bounded finite values and selects `len / 2`, matching GATK 4.7.0.0's upper-middle rule. Both the existing native merge implementation and the new internal artificial merger use it. It does not average the middle two values.

Three values `[4.125, -1.275, 2.375]` and six nonmonotonic values independently produce `2.38` in original CombineGVCFs; taking the first would produce `4.13`. Original command runs verify both input directions, not only a numeric helper. The implementation follows Apache-2.0 GATK `Utils.getMedianValue`/reference-confidence annotation merging semantics; existing repository license, NOTICE and source attribution remain applicable. Existing SB, MQ, AF, projection, QD, ExcessHet and InbreedingCoeff kernels are reused, not copied or replaced with fixture constants.

## Independent comparison

Eight original CombineGVCFs/GenotypeGVCFs pairs were executed using the pinned 4.7.0.0 JAR (SHA-256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`):

- Six samples with one or three ALT contributors.
- Twelve samples with one or six ALT contributors.
- Forward and reverse input orders in each case.

Each input contains real VCF representations of SB, RAW_MQandDP and all three RankSum values, with positive, unequal depths. These are artificial annotations, not statistics claimed to have been derived from sequencing reads.

Rust independently parses every single-sample input, merges reference records, maps reference PL to the merged allele space, preserves SB, sums raw MQ moments and computes RankSum aggregation. All **eight complete merged data-row sets** equal original output. The Rust merger writes its own source identity and never invents an original command record.

A separate Rust invocation reopens each original and Rust merged file. It infers likelihoods/GT and annotations from those file fields, without access to oracle results or retained merge state. All **sixteen complete final data-row sets** equal original output, including sample order, GT/AD/DP/GQ/PL, QUAL, AC/AF/AN/MLEAC/MLEAF, QD, ExcessHet, FS/SOR, MQ and RankSum. InbreedingCoeff is absent with six samples and calculated from projected evidence with twelve. Header identities/descriptions intentionally differ; this is data-row equivalence, not byte-identical complete files.

Nineteen guards cover unknown provenance, duplicate samples, sample limits, late malformed/flat records, REF mismatch, missing SB/MQ, inconsistent SB/AD or MQ depth, final-file damage, existing outputs, and continued public rejection of six/twelve samples. All runtime Rust invocations have empty PATH. Python drives tests and Java supplies independent oracle results only.

## Reproduce

From the repository root, using fresh output directories and the pinned JAR:

```sh
./scripts/cargo-local build --locked --bin gatkrs
python3 scripts/cohort_annotation_diagnostic.py --out tests/work/annotations-oracle
python3 scripts/cohort_annotation_final_audit.py \
  --oracle tests/work/annotations-oracle --out tests/work/annotations-rust
```

The oracle generator reuses the existing artificial header definition, not a native producer identity. The Rust audit builds a private Cargo driver from the actual source modules; it does not expose a new installed command. Frozen complete rows, input hashes and current source hashes are saved in [oracle evidence](cohort-annotation-oracle-results.json) and [Rust comparisons](cohort-annotation-results.json).

## Bounds and remaining gaps

The new merger requires exactly six or twelve sorted-output samples, three contiguous aligned rows, a shared inner biallelic SNP, reference/heterozygous evidence, at most half the samples contributing ALT, per-sample depth at most 200, pooled annotated depth at most 200 and raw MQ sum at most 1,000,000. It rejects other schemas, reference/annotation inconsistencies and resource excess. The independent final path uses the same annotation budgets and refuses low-confidence/high-QD branches. These bounds are not a claim that every numerical combination inside them has been exhaustively compared.

Still missing: native producer/cohort evidence beyond five samples, general block-boundary merging, differing coverage, missing/zero-depth cohorts, larger pooled SB/MQ, alternate confidence branches, multiallelic sites, multisite/high-QD state and broader sample counts. No public limit was raised. Existing 32-sample unannotated internal diagnostics remain separate; the new annotated path does not accept 32 samples.

Regression: 674 Rust tests pass, six remain ignored; all-target Clippy and formatting pass. Frozen three-sample public final tests pass 24 comparisons/67 guards; four/five public tests pass 16 merges, 32 finals and 88 guards; the old artificial final generator passes 12 rows/30 guards. The expanded test initially reused output names for two contributor counts; the no-overwrite guard correctly stopped it. The harness now includes contributor count in names and final evidence comes from a fresh successful run.
