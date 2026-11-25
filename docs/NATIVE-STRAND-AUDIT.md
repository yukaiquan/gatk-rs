# Native strand-threshold audit

## Finding and change

`joint_workflow.rs` (shared two/three/four/five-sample and bounded indel finalization) and `distinct_joint.rs` (two-sample different-ALT finalization) already rejected each SB contribution with total <=2 **before** pooling. Consequently the artificial-profile FS defect fixed in 817589d was not demonstrated as an accepted native input bug. Do not claim those CLI outputs were previously wrong.

Both paths now retain each count array until `annotations_by_sample` computes the separate Fisher and SOR pools. Existing <=2 per-sample refusal remains. Validation sums now use checked addition, avoiding unchecked integer arithmetic on parsed counts. The bounded total <=200, contributor counts, native source/FORMAT/GT/AD contracts, QD limits and output semantics remain. This is a shared-code hardening change without widening native admission.

For admitted contributors (>2 each), both threshold pools are identical to the previous pooled counts. Twenty-five numeric pairs verify exact equality with the old helper. Checked overflow and bounds are also tested; this unit is compiled through two module instances, not 50 independent cases.

## Original numeric comparison

Nine pure positive-count arrays call pinned GATK 4.7.0.0 `FisherStrand.annotate` and `StrandOddsRatio.annotate` with fixed nominal allele labels, without sequence/read/variant files. Every FS/SOR string matches Rust. Cases include individual totals 1/2/3, all-low contributors, low+admitted mixtures, strand reversal and 3/4/5 contributors. The original JAR hash is checked before running.

FS excludes samples at total <=2, whereas SOR includes positive counts. Source contracts: [FisherStrand](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/FisherStrand.java), [StrandBiasTest](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java), [StrandOddsRatio](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.java). Existing Apache-2.0 attribution remains; no dependencies or copied upstream code added.

The helper still requires pooled total >=3 and <=200. Numeric comparison of low contributions does not authorize them in native CLI inputs.

## Installed-file coverage and omissions

Fresh `cargo install --path . --locked --offline` into `tests/work/native-strand-install` was used from outside the repo with empty PATH. The two retained, positive-depth, single-SNP region cases (SR/RS) match every frozen final data row and preserve existing output on repeat invocation. Input data rows and reference hashes are verified; no producer metadata is rewritten.

The harness also inspects saved candidate rows from three-sample, four/five-sample and single/dual insertion/single deletion manifests. **31 candidate files contain zero-depth reference evidence and were not executed**, respecting this round's prohibition. Their records were neither trimmed nor rewritten to evade that boundary. This means fresh full-file regression for those branches, including INDEL, remains unverified this round. Their guards are unchanged; only numerical equivalence within their already-admitted >2-count domain and compilation are checked.

The separate `cohort_distinct_joint.rs` 3–5-sample different-ALT developer path still pools counts. It is not dispatched by the installed GenotypeGVCFs CLI and was not changed or revalidated here. Low-count behavior there remains a specific follow-up gap, not a claim of compatibility. Its existing schema/admission rules were not relaxed. No new low-count native fixture or inferred producer identity was manufactured.

[Full numeric values, actual installed commands, final rows and skipped-file reasons](native-strand-audit-results.json).

```sh
python3 scripts/strand_threshold_numeric_audit.py --out tests/work/native-strand-numeric
./scripts/cargo-local install --path . --locked --offline --root tests/work/native-strand-install
python3 scripts/native_strand_regression.py --bin tests/work/native-strand-install/bin/gatkrs --out tests/work/native-strand-regression
./scripts/cargo-local test --offline --locked --manifest-path tests/work/artificial-qd-high-complete/Cargo.toml native_pool_equivalence_and_checked_bounds
./scripts/cargo-local clippy --locked --offline --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

Use fresh output directories. The targeted test manifest is the retained previous artificial audit harness, but only the named pure-count test executes; no artificial file workflow is rerun. Clippy only compiles/checks targets. No BAM, Caller, multi-site, zero-depth file execution or previously refused operation occurred. No full-suite success is claimed.
