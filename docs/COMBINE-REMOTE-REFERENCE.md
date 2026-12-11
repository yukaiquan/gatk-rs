# Three-sample separated-site Combine, native Caller products

Follow-up: [the separately verified Genotype and cold three-step acceptance](GENOTYPE-REMOTE-REFERENCE.md) now consumes this narrow source. The stage-specific limits and results below describe the earlier increment.

Base `9f6c106cacc264c1d8614419defea6c37df5b110`. Only Combine is extended. The installed experimental plain path uses existing `--rust-three-sample true --rust-input-mode rust-pair`. No new flag, default change, compression support or Genotype admission.

## First difference and correction

[Before](remote-combine-before.json), both argument orders reached the old source-family rejection: the three-sample Rust route required the overlapping paired single-SNP producer. Broad independently merged the actual original Caller files successfully.

The new separate profile validates two `gatk-rust-snp-remote-reference-development-v1` single-SNP producers and one reference-only producer. Existing strict declaration templates, reference bases, diploid GT/AD/PL/SB and annotation checks, complete equal contiguous coverage, bounds and unique sample checks remain. Each SNP producer must contribute exactly one unphased SNP; positions must be distinct and at least 250 bases apart. At the other producer's SNP it must carry positive reference evidence. The reference-only sample must be covered at one SNP and explicitly zero-depth at the other. Flat missing likelihoods are not substituted for canonical zero information. Unknown, duplicated, incompatible or mixed source labels remain rejected.

The existing boundary union, reference-block splitting, reference PL projection, INFO handling and sample sorting are reused unchanged. No new probability formula or hardcoded sample/position/output rule is introduced. A new output source, `gatk-rust-native-combine-remote-reference-dev-v1`, prevents accidental reuse as the old single-SNP or separated-pair contract. Source labels are structural contracts, not cryptographic provenance authentication.

## Actual installed results

The [final evidence](remote-combine-final.json) runs Broad GATK 4.7.0.0 and installed Rust Combine independently for A-B-C and C-B-A. All 33 data rows match exactly in each order, including reference blocks, INFO, FORMAT, AD/DP/GQ/MIN_DP/PL/SB and sample-column identities. No INFO sorting or numerical tolerance is used. HTSlib independently reads each output.

Inputs are the real [previously accepted Caller products](CALLER-REMOTE-REFERENCE.md), whose complete data rows are rechecked against the locked report and whose full-file hashes are recorded. Broad uses only its own Caller products; Rust uses only its own. This round reruns Combine, not Caller or accepted final genotyping. The jar remains the fixed 4.7.0.0 artifact.

At the left SNP, A contributes AD=12,12,0 and PL=465,0,465,501,501,1002; B and C have reference depth 24 with projected PL=0,72,1074,72,1074,1074. At the right SNP the contributor is B; A has reference evidence and C has DP/GQ/MIN_DP=0 and six zero PLs. Site INFO DP changes from 72 to 48. These are measured results, not implementation constants. Combined GT values are intentionally unassigned (`./.`), as in Broad Combine; they must not be described as final called genotypes.

Thirteen negative checks reject missing/wrong/duplicated source, late invalid END, wrong REF, truncated PL, duplicate sample, phase fields, absent mode/experimental flags, the reference track being uncovered at both sites, existing output and attempted unchanged Genotype consumption. Failures leave no new result; existing bytes are preserved. The last check explicitly verifies that Genotype remains unsupported for this merged source.

Old regressions pass with the same installed binary: [two-sample overlap cold chains](remote-combine-old-two.json), [three-sample single SNP](remote-combine-old-three.json), [five-sample single SNP](remote-combine-old-five.json), and [separated two-SNP pair](remote-combine-old-separated.json). Full project tests: 421 passed, 0 failed, 8 existing ignored. Strict all-target Clippy passed.

## Reproduce

From the existing source checkout, choose a new output directory:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_combine.py \
  --require-match \
  --case ../evidence/remote-reference-caller-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-remote-combine-v2/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/remote-combine-rerun
```

The result records exact command lines and hashes; `$ROOT` is the local parent directory in committed evidence. Missing fixtures or any mismatch fail. All data are entirely artificial and non-pathogen, retained locally; the patch contains no raw BAM, reference or jar. No push or deployment.

Remaining boundary: independent Genotype for this two-contributor/two-site three-sample source has not been enabled or validated. Other site/sample counts, different source families, phase, indels, alternate coverage layouts and compressed transport remain outside this acceptance.

A separately validated five-sample extension is documented in [FIVE-REMOTE-REFERENCE.md](FIVE-REMOTE-REFERENCE.md); the original three-sample acceptance above remains unchanged.
