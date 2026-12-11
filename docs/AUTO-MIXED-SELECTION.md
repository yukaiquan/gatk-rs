# Offline mixed-ploidy automatic selection proof

This internal development entry connects validated combined-record parsing,
NON_REF PL subsetting, mixed AF, automatic retained-index selection and
conditional GT/GQ/PL assignment. It does not change any public command or input
admission. Rust computes values from merged inputs; Broad final files are read
only by the external comparator after Rust completes.

The rules follow Apache-2.0 GATK 4.7.0.0
[AFCalculationResult](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AFCalculationResult.java)
and
[GenotypingEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java):
ordinary ALT passes only if log10(absence) + 1e-10 < -threshold/10.
The bounded integration uses threshold 30, removes NON_REF before AF, and
requires an accepted upstream deletion for a selected star. Forced alleles,
star-only emission and generic low-quality assignment remain unsupported.
No selected ALT returns an internal no-candidate state, not proof of the full
engine's VCF emission policy.

## Measured evidence

Nine pure-number comparisons with the actual pinned Java API cover thresholds
0, 30 and 1000. Maximum absolute log10-absence error was
4.885033417817604e-13 (declared tolerance 1e-9); retained indices match exactly.
At threshold 30, the profile with support for both ALT candidates retains only
index 2; the weaker single-candidate and reference profiles retain none.
An initial expectation of three distinct default-threshold sets was disproved
by the oracle; the test records the actual two sets. Across the three thresholds
both indices, index 2 alone, and no indices are observed. No likelihoods were
changed to force a desired selection.

The four existing actual Broad low-coordinate merged files (two role sets,
ABC/CBA order repeats) independently feed the Rust entry. Eight variant rows /
24 sample comparisons match automatic indices, GT, GQ, PL, AC, AN, MLEAC and
QUAL at its stored two-decimal precision. These are the existing artificial
2/4/6-ploidy deletion/SNP cases, including uncovered evidence and deletion star;
not 24 independent variants. The final comparison does not prove full INFO,
MLEAF, final VCF serialization or CLI compatibility. Dropped-candidate evidence
is numerical, not a new end-to-end VCF fixture.

## Reproduce

Use the preserved `low-mixed-acgt` fixture directory as `$WORK`, the pinned
4.7.0.0 jar as `$JAR`, and a new report directory as `$REPORT`. Fixtures are not
included in the recovery patch. Python/pysam and Java with compiler support are
oracle dependencies, not Rust runtime dependencies. The checker verifies the
jar hash before executing it.

```sh
cargo build --offline --locked --example check_auto_mixed_dev --example check_selection_numeric_dev
python scripts/high_coordinate_mixed/check_auto.py --workdir "$WORK" \
  --jar "$JAR" --checker target/debug/examples/check_auto_mixed_dev \
  --numeric-checker target/debug/examples/check_selection_numeric_dev --output "$REPORT"
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --lib --tests --example check_auto_mixed_dev --example check_selection_numeric_dev -- -D warnings
```

The example intentionally uses the fixture's declared low-coordinate window;
no fixed coordinates or expected results occur in the selection implementation.
The existing strict parser budgets and diploid numerical path remain intact.
Next acceptance gate: separately establish MLEAF denominator and full emission /
annotation rules; this proof does not authorize mixed-ploidy production calling.
