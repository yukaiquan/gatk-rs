# Three-sample single-SNP joint calling with explicit zero information

Base 4bb32907. The installed experimental plain commands now accept the tested diploid SNP + covered reference + canonical uncovered-reference profile. `--rust-three-sample true --rust-input-mode rust-pair` selects the checked overlapping-SNP Rust producer plus two reference producers. The existing original-input three-sample mode also handles this zero-information shape. No default, five-sample, mixed-ploidy, multi-site or compressed path is enabled by this change.

## Actual root cause and correction

The initial integration correctly merged all 45 rows and preserved GT/AD/DP/GQ/PL, AN and every annotation, but final QUAL differed: Rust 468.57, Broad 468.63. [First difference](three-zero-first-difference.json) records the unsuccessful local trial, not an accepted result.

An independent call to the pinned Broad 4.7.0.0 AF API on the same three-sample variant measured:

| Input to AF | QUAL |
| --- | --- |
| REF, real ALT, NON_REF (six PL per sample) | 468.570613502663 |
| REF, real ALT (mapped first three PL) | 468.625659261323 |

The fixed [GenotypeGVCFsEngine.callRegion](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java) invokes reference-confidence merging with NON_REF removal before genotype calculation. The [merger](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java) maps genotype likelihood indexes; [AlleleFrequencyCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java) uses explicit likelihoods in its iterative posterior. No DP exclusion is applied to those flat PLs. The engine later excludes no-call evidence from called-allele annotations.

The fix reuses `mixed_af::calculate` with actual diploid projected PLs and the established SNP priors. It does not introduce a QUAL adjustment or change convergence/thresholds. The complete zero-information sample remains in AF; its final GT stays no-call and contributes nothing to AN, QD or ExcessHet. The two called samples reuse existing annotation functions. Existing two-sample calculation APIs are unchanged.

Schema and content validation remain mandatory: one real SNP, unique samples, complete equal coverage, real reference bases, field dimensions, canonical DP/GQ/MIN_DP=0 and PL=0,0,0,0,0,0 for the uncovered sample, one called heterozygote and one called reference. Combine validates the resulting complete merged file and this zero-depth calculation before publication. Genotype independently reopens and validates the persistent merge. Missing PL is not interpreted as all-zero PL. Known source labels are structural contracts, not cryptographic proof of BAM provenance.

## Installed acceptance

The [final evidence](three-zero-results.json) uses the same entirely artificial non-pathogen fixture. The variant and covered-reference Caller files are actual prior Rust/Broad products whose original BAM/FASTA and data lines were verified in the [clean two-sample chain](OVERLAP-COLD-CHAIN.md). This round independently regenerates the third BAM and runs both Callers. Broad Combine/Genotype rerun for P-R-N and N-P-R. Rust's native chain reads only its own Caller products and actual persistent merge. A separately labeled interoperability check reads original Broad gVCFs; it is not substituted for the native chain.

- Third Caller: all 18 data rows equal.
- Combine: all 45 data rows equal, both input orders, both native and original-input modes.
- Final Genotype: one complete data row equal in each order and each mode, without INFO sorting or numerical tolerance.
- Final fields: QUAL=468.63, AC=1, AN=4, AF=0.250, MLEAC=1, MLEAF=0.250, QD=7.81. Covered reference remains 0/0:30,0:30:90:0,90,1343; variant remains 0/1:30,30:60:99:476,0,476; N remains `./.` with absent other fields. These are observations, not implementation constants.
- HTSlib independently reads final native output, checks actual sample-column identities and N's no-call GT. Input argument order is not assumed to equal output sample-column order.

Nineteen negative cases cover malformed zero PL/GQ/MIN_DP, missing PL, called zero depth, positive flat depth, two zero-depth samples, duplicate samples/inputs, wrong source, late END/truncation, omitted experimental mode, existing files, native/original CSI bundle and compressed output. Rejections leave no new result; existing sentinels survive. Four/five-sample zero-depth input and unsupported Rust source families remain rejected.

[Old double-sample cold regression](three-zero-old-pair.json) reruns both prior overlap cases from original BAM through both implementations: Caller 10/20 rows, reference Caller 20, Combine 25/28 and one final row per order, with exact equality and 42 negative checks. The new unit regression changes sample order and distinguishes explicit zero, absent/malformed evidence and covered reference. Full project tests: 420 passed, 0 failed, 8 explicitly ignored. Strict all-target Clippy passes; ignored fixture-dependent tests are not claimed executed.

## Reproduce

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-three-zero-new
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_three_uncovered_gate.py \
 --require-match --fixture ../same-alt-low \
 --case ../evidence/overlap-cold-chain-v2/conflict-cold \
 --reference-bam ../evidence/public-forward-reference-v1/FWD.bam \
 --binary ../install-three-zero-new/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/three-zero-new
```

Actual native commands use `--rust-experimental true --rust-three-sample true --rust-input-mode rust-pair`, plain `-V`/`-O`, and `--create-output-variant-index false`. Exact full commands, hashes and comparisons are in the evidence. New destinations are required. The wrapper retains the earlier diagnostic mode without `--require-match`; only match mode asserts compatibility.

The local AF probe reused `joint-oracle/site-qual/AfProbe.java`, filtering to three-allele variant records, and ran with Java source-file launching because `javac` was absent. Its source and captured stdout remain under the local evidence directory; no tool installation was needed. No raw fixture/BAM/JAR is included in the recovery patch. No push, upload or deployment.
