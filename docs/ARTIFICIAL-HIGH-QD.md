# Artificial single-SNP QD file chain

The **internal annotated artificial** 6/12-sample path now computes high QD from independently inferred allele-frequency QUAL, projected GT/AD, and the existing QD random stream. It validates exactly one SNP before constructing the invocation stream. No original/native producer admission, public CLI option, ordinary 3–5 sample mode, or unannotated artificial 6/12/32 mode was relaxed. It is not a new general GenotypeGVCFs implementation.

## Files and inference actually exercised

`scripts/artificial_high_qd_oracle.py` authors honestly marked `gatkrs-artificial-cohort-diagnostic` files with positive depths and nonflat likelihoods. Each file has the same sole SNP and two reference blocks on the existing 100-base artificial reference. Contributor AD is 1,1; remaining samples have ordinary positive reference evidence. PL strength 60 or 99 defines the two experiments, not a target QUAL or QD. The single-sample input QUAL is calculated from the normalized diploid likelihood probability of the reference genotype; Combine drops that field and both finalizers calculate their own site QUAL from merged PL. No input contains a QD target. Sample GQ agrees with the PL minimum gap.

Fixed original CombineGVCFs and GenotypeGVCFs run independently, one SNP per process. The Rust executable first writes a merged file. A separately launched process reads either that actual Rust file or the original merged file, validates its complete contents, and infers the final record without access to original expected results or single-sample source files. The Python harness alone compares frozen expectations. Rust processes run with empty PATH; no runtime Java/Python fallback occurs.

Four independent numeric configurations, each with forward/reverse input order, produced:

| Samples | Contributor PL strength | Final QUAL | QD |
|---|---|---|---|
| 6 | 60 | 165.03 | 27.50 |
| 12 | 60 | 337.96 | 28.16 |
| 6 | 99 | 282.03 | 25.36 |
| 12 | 99 | 571.96 | 25.36 |

These are measured outputs, not runtime lookup tables. Each high case starts a fresh invocation stream, so the matching first adjustment is expected. Shared-stream non-consumption on low QD remains covered by the previous numeric-chain tests; this round makes no multi-site claim.

## Full-row defect revealed and fixed

Before enabling high QD, the low-depth six-sample record already exposed a mismatch: Rust `FS=10.000`, original `FS=0.000`. The previous artificial path pooled every SB before applying the existing Fisher calculation, although that calculation assumed each contributing sample had more than two counts. GATK applies the FS threshold **per sample before pooling**; SOR uses positive-count contributions. New `strand_annotations::annotations_by_sample` keeps these pools separate and reuses the existing formula. When no sample passes the Fisher threshold, the empty table has p=1 and FS=0.000. It does not turn the actual sample depths into zero or erase their SOR evidence.

This helper is used only by the artificial annotated path; the existing native pooled helper is unchanged. A pure-count test covers totals 2 and 3 together, checking FS and SOR against their different pools. Source: pinned Apache-2.0 Broad Institute [FisherStrand](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/FisherStrand.java), [StrandBiasTest](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java), and [StrandOddsRatio](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.java). Existing licenses/notices remain; no dependency added.

## Acceptance and reproduction

[Complete original/Rust records, input hashes, old refusal, first difference and regression](artificial-high-qd-results.json).

* New cases: 8 complete merges and 16 independently reopened final outputs match every data field and sample column, including FS/SOR, QUAL/QD, IC, frequency and projection annotations. Original/Rust producer headers intentionally differ.
* New low/high runs: 22 refusal/no-overwrite checks, including late damage, unknown source and invalid SB schema. Failed commands leave no new output or temporary sibling.
* Existing positive-depth annotated cases: 8 merges, 16 finals, 19 guards pass unchanged.
* 14 interval/BED coordinate tests pass; targeted per-sample strand test passes in both compiled module instances. All-target Clippy and formatting pass. No full test suite was run.

```sh
python3 scripts/artificial_high_qd_oracle.py --out tests/work/artificial-qd-low --strength 60
python3 scripts/artificial_high_qd_oracle.py --out tests/work/artificial-qd-high --strength 99
python3 scripts/artificial_high_qd_audit.py --oracle tests/work/artificial-qd-low --out tests/work/artificial-qd-low-final
python3 scripts/artificial_high_qd_audit.py --oracle tests/work/artificial-qd-high --out tests/work/artificial-qd-high-complete
python3 scripts/artificial_high_qd_audit.py --oracle tests/work/cohort-annotations-v2 --out tests/work/artificial-qd-old-regression
./scripts/cargo-local test --offline --locked --manifest-path tests/work/artificial-qd-high-complete/Cargo.toml per_sample_threshold_before_pooling
./scripts/cargo-local test --locked --offline --bin gatkrs interval::
./scripts/cargo-local clippy --locked --offline --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

Use new output directory names on repetition. During final repetition disk filled with duplicate scratch builds; only this round's regenerable `target` directories were removed, preserving inputs/results. Final high audit and targeted test then passed. Earlier before/after evidence remains separate from final successful runs.

Scope stays artificial positive-depth, single-site, short-reference, 6/12 samples with the strict existing schema. Historical one-ULP RNG raw differences remain disclosed; this evidence proves exact formatted rows for these inputs, not arbitrary cross-platform bit identity. No BAM access, HaplotypeCaller, multi-site, zero-depth or previously refused workflow ran. Native high-QD admission still requires its own complete evidence and was not opened here.
