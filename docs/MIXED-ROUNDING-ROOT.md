# Repeat-insertion PL root cause: candidate window semantics

Milestone 92 starts from private commit 7fdcd69. The two controlled repeat-insertion failures remain strict failures. No tolerance, fixture-specific output correction or public mixed-calling opt-in is introduced. Production algorithms/defaults are unchanged; the test-only BAM adapter can optionally return a diagnostic trace of its own inputs and intermediate matrices after successful validation.

## First divergence

For both `repeat_ins_cis` and `repeat_ins_trans`, the native inferred/padded reference window is chr1:131–411 (281 bases). The original complete GATK 4.7.0.0 controlled command uses reference candidate chr1:177–349 (173 bases). Native candidates project exactly to the original candidate set after removing only the excess reference flanks; prepared read/quality multisets are identical. The insertion-bearing candidates have lengths 282 and 174 respectively.

The first numerical divergence is therefore upstream of marginalization or PL rounding: the original exact PairHMM initializes the leading deletion state with `log10(1 / haplotype_length)`, as does the Rust implementation. Different haplotype lengths supply different initial values. For the reference haplotype, the predicted native-minus-original shift is `-log10(281/173) = -0.21066021677628446`. Observed pair scores follow the per-haplotype length law with maximum residual 8.05e-16 in these cases. This residual is reported as numerical evidence, **not** used as an acceptance tolerance. Because insertion and reference lengths differ, these shifts are not one common constant that cancels from every genotype likelihood.

Counterfactual evaluation uses the original Java algorithms on the native window/inputs, without changing the native BAM flow. It reproduces the native result. For identical native inputs, the native and original raw PairHMM matrices, normalized matrices, marginalized allele likelihoods, GL and PL match exactly in both failing profiles. Candidate-row reversal and read-column reversal retain identical integer PL/GT. Thus these failures are not a Rust precision, rounding, candidate-order or normalization implementation discrepancy.

| Case | Native-window unrounded ALT/ALT PL | Original-window unrounded ALT/ALT PL | Final native / original |
| --- | --- | --- | --- |
| cis | 290.40778208274855 | 290.50382117114106 | 290 / 291 |
| trans | 290.40778208274793 | 290.50382117114157 | 290 / 291 |

The values genuinely straddle 290.5. Both implementations apply the same nonnegative half-up rounding rule. The original Java pipeline on the original traced inputs reproduces the full original command's GT/PL exactly. The diagnostic does not feed original candidates, read data or windows into Rust; native evidence is collected independently before the original command runs. Original traces are used only for Java-side investigation and comparison.

## Boundary and full regressions

Eighteen tests exercise the neighboring representable inputs below, exactly at and above PL half-integers 0.5, 1.5, 2.5, 10.5, 290.5 and 999.5. Exact integer PL and GT must equal the original genotype probe; binary input values and unrounded GL are retained. These are mathematical boundary fixtures, not hardcoded corrections in the caller.

All previous 22 synthetic input profiles were rerun with 44 full original commands in default and controlled configurations. Every prior record/field comparison and admission/refusal decision is identical. Default still matches all target fields on 30 admitted records; controlled still has the two PL mismatches, while its other target fields match. Seven profiles per configuration remain refused. The report explicitly separates `regression_passed: true` from `compatibility_gate_passed: false`.

The test-only trace is emitted only after full read validation, candidate retention, normalization and site checks. No production source module or public entry point changed. Standard Rust tests, formatting, strict Clippy and the prior diploid differential suite pass. Prior milestone reports are preserved rather than replacing historical results with new test-line numbers.

## Reproduce and next requirement

1. `python3 scripts/mixed_rounding_regression.py` — regenerate the 22-profile/full-command regression, save its strict comparison report, preserve historical baseline reports.
2. `python3 scripts/mixed_rounding_root.py` — run the two focused complete original commands, collect independent native traces, compare original Java pipelines and execute the 18 rounding tests.

The original jar checksum is enforced. Reports are `mixed-rounding-root-results.json` and `mixed-rounding-regression-results.json`; the former retains candidate sequences, raw/normalized/marginalized matrices, unrounded PL, exact stage comparisons and ordering checks.

Correcting the remaining discrepancy requires native indel-aware activity/assembly-window construction, including original-compatible boundaries/trimming. Merely tuning fixed padding to the two fixtures, changing the PairHMM length denominator, adjusting a PL by one, or accepting a tolerance would not implement that behavior. No such change is made. The independent mixed BAM flow remains test-only until both configurations pass the admitted scope and unsupported inputs continue to refuse reliably.

All inputs are synthetic nonpathogen sequences. Existing GATK Apache-2.0 and HTSJDK MIT provenance/notices remain. No dependency or copied upstream implementation is added; source and verification records accompany this report.
