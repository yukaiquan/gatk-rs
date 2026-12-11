# Restricted offline QD and ExcessHet

This local development adapter completes the INFO field set of the four
hash-locked low-coordinate synthetic mixed 2/4/6-ploidy outputs. It does not
change GenotypeGVCFs CLI admission or demonstrate general mixed-ploidy support.
No expected final VCF is read by the Rust implementation.

Rules are derived from pinned Apache-2.0 GATK 4.7.0.0:
- https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth.java
- https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/ExcessHet.java
- https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/GenotypeUtils.java

QD uses called non-reference genotypes, including star, and the original
projected AD (not synthesized reference AD). Nonzero AD takes precedence over
DP; samples with alternate AD sum >1 determine the denominator when present.
Zero/missing AD falls back to DP. No usable depth omits the numeric result.
Raw QD >=35 explicitly fails: Broad adjusts using a shared Gaussian RNG.
The actual API produced 34.99 below this boundary and 25.36 then 28.73 for two
successive calls at the boundary. These random values are observations, not
Rust constants or a reproducibility promise.

ExcessHet uses eligible diploid evidence, not all mixed-ploidy samples. The
adapter handles called diploids with unique-best PL and at most three ordinary
output alleles (including star); it reuses the existing exact bounded kernel.
No eligible diploid returns absence. No-call with PL, GQ-only, partial calls,
tied minima and the multi-ALT best genotype with no REF are explicitly
unsupported. No pedigree is modeled. The offline VCF exporter requires both
annotations for its locked contract and fails before publication otherwise.

## Reproduction

Use the existing hash-locked `low-mixed-acgt` fixture; no raw fixture is included
in the patch. Set paths to your local pinned tool installation:

```sh
cargo build --offline --locked --example check_quality_dev --example check_mixed_fields_dev
python3 scripts/high_coordinate_mixed/check_quality.py --jar "$GATK_JAR" --checker target/debug/examples/check_quality_dev --output "$NEW_API_REPORT"
python3 scripts/high_coordinate_mixed/check_vcf.py --workdir "$FIXTURE" --checker target/debug/examples/check_mixed_fields_dev --output "$NEW_VCF_REPORT"
cargo test --offline --locked --lib final_quality_annotations
cargo test --offline --locked --lib bounded_annotations
cargo clippy --offline --locked --all-targets -- -D warnings
```

The VCF verifier requires pysam/HTSlib (tested 0.23.3/1.21); the Rust example has
no Java/Python runtime dependency. Eight numeric API pairs match, including
AD versus DP, weak alternate support, zero AD, 4/6-ploidy exclusion from EH,
two diploid heterozygotes (EH 1.7609) and star heterozygosity.
All 8 output records have the complete expected INFO set and matching FORMAT
values; AF/MLEAF comparison allows 0.0005001 for Broad decimal rounding, all
other INFO/QUAL comparisons 1e-5, integer fields exact.

Literal rows are NOT identical: INFO ordering/decimal serialization differ,
and the first pair uses expanded missing FORMAT fields instead of Broad's
short missing sample encoding. The verifier records differing column numbers.
HTSlib reads and rewrites all four outputs. Existing-target, missing-parent,
late malformed MQ/rank/SB and absent optional annotations retain their checks.
Five focused unit tests and strict all-target Clippy pass; the existing diploid
heterozygosity golden assertions are unchanged. No Caller or BAM test ran.

The next concrete gap is canonical VCF serialization (INFO order, frequency
rounding, trailing missing FORMAT), followed by unsupported annotation states;
complete CLI compatibility is not established by these field comparisons.
