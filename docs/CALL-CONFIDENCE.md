# Calling confidence: allele retention versus record emission

## Verified change

The shared two-sample retained-call core previously treated ALT confidence >=30 as sufficient. Pinned GATK 4.7.0.0 uses `log10(allele absent) + 1e-10 < -threshold / 10` for allele plausibility. In contrast, site confidence passes the emission threshold at equality, provided the default variants-only policy has a plausible ALT. These are different tests. At threshold zero, exactly zero allele confidence does not retain an ALT.

The core now carries unscaled log10 probabilities from its existing AF calculation into a reusable confidence gate, avoiding a Phred conversion round trip. It uses the original operation order and strict allele inequality. The standard and spanning-deletion wrappers keep threshold 30. No AF iteration, genotype projection, annotation, input admission or output publication code was changed. The star wrapper still uses its existing star-specific posterior; this audit does not establish new star compatibility.

Upstream Apache-2.0 references at pinned commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`:
- [AFCalculationResult.passesThreshold](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AFCalculationResult.java)
- [GenotypingEngine output-allele selection and emission](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java)

This gate describes default variants-only, non-forced emission. It is not a general implementation of all-sites, forced alleles or NON_REF-only behavior. Existing Apache attribution and licenses remain unchanged; no dependencies added.

## Executed evidence

The new audit invokes the actual pinned JAR's `AFCalculationResult.passesThreshold` and a minimal subclass exposing `GenotypingEngine.passesEmitThreshold`. Only numeric confidence values and nominal allele labels are used, with no VCF, reads or reference sequence. Rust executes with empty PATH. JAR SHA256 is checked.

140 comparisons exactly match: thresholds 0, 29.999, 30, 30.001 and 100; log10 values below/on/above the allele epsilon boundary; site quality below/on/above threshold; plausible and monomorphic cases. The old allele gate disagrees in 88 of these boundary combinations (not 88 independent biological fixtures). [Complete inputs and outputs](call-confidence-results.json).

Two Rust tests cover unequal gate semantics and invalid finite/nonnegative configuration. NaN, infinities and negative values are rejected by the numeric constructor. There is no newly exposed CLI value and no new public maximum. Formatting and Clippy all-targets pass. These checks are not a full-file genotype regression.

```sh
python3 scripts/call_confidence_numeric_audit.py --out tests/work/call-confidence-numeric-v1
./scripts/cargo-local test --locked --bin gatkrs confidence::tests -- --nocapture
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all -- --check
```

Use a fresh audit output directory on subsequent runs.

## Deliberately not delivered

`--standard-min-confidence-threshold-for-calling` is not newly accepted by `--rust-distinct-snp true`. Full GenotypeGVCFs disk output at custom thresholds has not been established in this round. The inspected saved distinct-alt and swapped-alt original merged files each have 40 records and 21 zero-depth sample fields; they were not executed. No rows or producer metadata were rewritten to make them admissible.

Automatic approval rejected an attempted old `verify_four_allele.py` regression because it reads these files, conflicting with the round's excluded zero-depth scope. The rejected command did not run and was not retried or replaced indirectly. Subsequent execution was limited to the unrelated new numeric tests and static checks. Thus the old AF/projection and full-file default regression remain unexecuted this round. No BAM, Caller, multi-site or zero-depth workflow was run. Custom CLI support still needs an eligible, independently approved positive-depth single-SNP full-file comparison, including allele projection, annotations, output/no-output and failure protection.
