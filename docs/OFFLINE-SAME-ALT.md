# Two same-SNP contributors: offline merge and independent genotype

This extends the development-only merger from 6102f2c4, not public CLI admission.
Three newly generated artificial BAMs use the already locked nonorganism 2000 bp
reference. Actual pinned Broad 4.7.0.0 ran three HaplotypeCaller commands, then
Combine and Genotype in ABC and CBA order (seven Java processes). No Broad merged
or final record is used to generate Rust values. Reference and input/output
hashes are in the external run directory; single-gVCF and oracle hashes are
locked in `scripts/high_coordinate_mixed/same-alt-sha256.json`.

A is diploid (30 reads, MQ60), B tetraploid (24 reads, MQ50), both support the
same SNP; C is hexaploid reference (18 reads, MQ60). This is a reference-sample
case, not a new uncovered-sample claim. The old uncovered third-sample case is
retained by the previous regression.

## Actual differences resolved

The former unconditional rejection of multiple event contributors is replaced
with an explicit two-contributor identical simple SNP contract. Different REF,
different ALT, more contributors, multi-contributor indel and a concurrent
deleted span still reject. Both contributors must have raw MQ evidence.
The existing per-sample Number=G projection remains unchanged.

DP is 72. RAW_MQandDP is 168000,54: only the two starting variant records
contribute their raw MQ evidence. Final MQ is 55.78. ReadPosRankSum inputs
-0.292 and -0.320 produce upper median -0.292, not a sum or arithmetic mean.
Scalar annotation aggregation reuses the bounded median helper; raw MQ uses
checked component addition. Per-sample SB remains separate for final FS/SOR.
Caller MLEAC/MLEAF remain discarded, then independently computed downstream.

Pinned Apache-2.0 implementation references:
- https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java
- https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/RMSMappingQuality.java

ABC/CBA give 6 byte-identical merged data rows and 2 final records with all
INFO and GT/AD/DP/GQ/PL fields matching the independently executed Broad chain.
QUAL=1006.10, AC=MLEAC=3, AN=12, QD=18.63. AF/MLEAF comparison tolerance is
0.0005001 (Broad serialization), other numeric values 1e-5; integers exact.
Final rows still differ in INFO ordering/decimal formatting. HTSlib 1.21 reads
both intermediate and final files. This is not complete CLI compatibility.

Negative checks: different ALT, missing raw MQ, nonfinite rank sum, late coverage
error, existing outputs. The old two role configurations in both orders retain
24 exact merge rows and 8 final field comparisons, including rejection of extra
concrete deletion contributors. Three focused unit tests (two diploid gold tests
and median permutations), format and strict all-target Clippy pass.

## Reproduce

The ordinary offline Rust examples are built with:

```sh
cargo build --offline --locked --example check_mixed_merge_dev --example check_mixed_fields_dev
python3 scripts/high_coordinate_mixed/check_same_alt.py --workdir "$SAVED_SAME_ALT" --merger target/debug/examples/check_mixed_merge_dev --genotyper target/debug/examples/check_mixed_fields_dev --output "$NEW_REPORT"
python3 scripts/high_coordinate_mixed/check_merge.py --workdir "$OLD_FIXTURE" --merger target/debug/examples/check_mixed_merge_dev --genotyper target/debug/examples/check_mixed_fields_dev --output "$OLD_REGRESSION_REPORT"
```

For a separate fresh Broad baseline (requires Java and pysam):

```sh
python3 scripts/high_coordinate_mixed/build_same_alt.py --reference "$LOCKED_ARTIFICIAL_REF" --jar "$PINNED_GATK_JAR" --output "$NEW_BASELINE"
```

The latter records exact commands/hashes. New Broad metadata dates/paths can
change full-file hashes; do not replace the saved hash manifest just to bypass
identity checks. Compare data independently and explicitly review any new
fixture before adding it. No fixture bytes or external absolute paths are
included in this source increment.

To connect a pure Rust Caller, first demonstrate its actual low-coordinate 2/4/6
outputs for these three BAMs: all reference blocks, GT/AD/PL and raw/RankSum
annotations, especially MQ50 in the four-ploid sample. Then define and validate
its genuine producer contract. This increment neither runs Rust Caller nor
accepts relabeled Rust gVCFs as Broad input. Default CLI, resource guards,
reference audit and no-clobber publication are unchanged. No push/upload.
