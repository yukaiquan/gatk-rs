# Checked diploid Number=G projection

Audit found repeated triangular-index calculations in native allele expansion, retained-allele projection and merged-input inverse validation. Their bounded fixed arrays did not demonstrate an overflow bug or an existing ALT-order mismatch. The change consolidates the calculation and introduces checked cardinality, mapping and resource bounds rather than claiming an observed genotype correction.

`src/number_g.rs` implements the diploid canonical ordering and a new-to-old mapping, independently authored from the documented behavior of GATK 4.7.0.0 [GenotypeIndexCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeIndexCalculator.java), specifically `newToOldGenotypeMap(2, mapping)` and `allelesToIndex`. Upstream is Apache-2.0; retained license/notices remain unchanged. This is diploid only, not general-ploidy compatibility.

The shared code is used by `allele_remap.rs`, `three_allele_projection.rs`, `merged_input.rs` and the existing `joint_genotype_projection_dev.rs` sample projection used by SNP/short-INDEL profiles. Standalone numerical modules include the same source by path to preserve existing rustc-based probes; they do not carry duplicate algorithms. The library also exports the utility. CLI admission, sample/allele limits, genotype assignment, PL normalization timing, GQ capping and tie rejection remain unchanged. No implicit sorting of allele identities is introduced.

The component requires REF at new index zero and disallows an ALT mapped to REF. A repeated source index is explicitly allowed: absent real ALT can map to the existing NON_REF likelihood. The caller still decides which index is NON_REF. This is distinct from absent PL (`None`); absent values stay absent, empty or incorrectly sized arrays fail. Three values cannot stand in for six. No likelihoods are synthesized and no normalization occurs in the utility. The 64-allele numerical budget does not expand any public input contract. Cardinality/index arithmetic uses checked operations, and allocation is bounded.

## Actual validation

```sh
python3 scripts/number_g_audit.py --out /absolute/new/scratch
./scripts/cargo-local test --locked --lib number_g::tests
./scripts/cargo-local clippy --locked --bin gatkrs -- -D warnings
./scripts/cargo-local fmt --check
```

[Results](number-g-results.json): 1,640 numerical comparisons against the hash-locked original JAR: 1,279 mapping cases (2–6 source alleles, 1–5 retained/expanded alleles), 100 actual production expansion calls, 200 actual retained projection calls, 60 actual biallelic projection calls and one retained-tie rejection. For retained projection the independent harness applies the existing minimum subtraction after Java's index mapping; it does not claim to revalidate the upstream genotype-assignment API or tie behavior. Therefore aggregate Java/Rust output hashes intentionally differ. Four unit tests cover REF retention, ALT permutation, symbolic repetition, absence versus present zeros, incorrect lengths, invalid mappings, overflow and inverse-expansion corruption detection.

The first extended numerical harness incorrectly supplied fixed GQ=80 to random PLs and was rejected by the unchanged consistency guard. It was corrected to derive GQ from those PLs; the rerun passed. This was a test-input defect, not a relaxed production check.

No VCF/gVCF/BAM files, Caller execution, multi-site processing, zero-depth records or previously denied scripts were used. Whole-file Combine/Genotype regression was deliberately not run; this delivery establishes numerical equivalence and compilation, not new end-to-end compatibility. Other fixed biallelic formulas in unrelated modules were not generalized or migrated without a separate need. No new dependency or runtime Java requirement was added.
