# Automatic real-ALT retention bridge — 2026-11-24

Based on1ac63a7. [retained_call.rs](retained_call.rs) connects the previously verified four-allele AF and retained-genotype projection components into one independently executable step. **The native different-ALT entry remains closed.** This is not a Rust full-VCF pipeline: target order still comes from the merged allele list, and final multiallelic annotations are not yet produced.

## New behavior

At the pinned default confidence30, the component automatically retains each real ALT whose absence Phred confidence reaches the threshold, preserving input allele order. It applies the corresponding projection, renormalizes retained likelihoods, and carries the selected MLE counts from the full AF inference. A site with no retained real ALT or insufficient site confidence returns no call. Missing/zero-depth evidence, nonzero NON_REF AD, invalid budgets and tied retained genotypes remain outside this slice. It validates AD before computing depth, and uses the existing bounded AF implementation. It does not silently infer annotations or write a VCF.

## Evidence

The new [harness](verify_retained_call.py) creates120 explicitly diagnostic merged records, distinct from native producer evidence: one strong ALT and a second ALT whose reference PL varies1..60, repeated with real ALT order exchanged. It runs the full original GenotypeGVCFs4.7.0.0 command, not just an API. Rust automatically chooses the same ALT set and exactly matches formatted QUAL, MLEAC, GT, capped GQ, PL and AD in every case. In this controlled family, n37 still drops the weak ALT and n38 retains it; n is an input likelihood, not an implementation threshold or hardcoded rule. Both trimmed and fully retained output branches are exercised.

Two frozen native different-ALT producer baselines also match these core fields. Their source HaplotypeCaller gVCFs remain untouched. Separately, the original full-row dual-order native verifier is rerun: both native pairs produce40 merged rows and one final multiallelic row, byte-identical across command input order, with eight AD/PL component comparisons and continued runtime rejection. [Native evidence](retained-native-verification.json) preserves every original row and command. **These full rows are original-oracle evidence, not Rust full-row parity.** The Rust automatic core comparison consumes the frozen original merged records; it does not establish a Rust native merge path.

[Core verification](retained-call-verification.json) records all120 outputs and the two native core comparisons. A final rebuild after adding the AD guard rechecks all120 recorded original comparisons and confirms nonzero NON_REF AD rejection. The full command harness reproduces this guard check. No production/runtime source changed.

## Why the native entry stays closed

Automatic real-ALT retention and projected fields are now implemented, but opening the path would still invent unverified results:

* The native merger's distinct-ALT ordering contract must be implemented independently and checked on both unmodified producer pairs; the current bridge preserves a supplied merged order.
* Final multiallelic ExcessHet is not implemented for the retained multi-ALT likelihood state, especially when another ALT is removed. Reusing the biallelic routine without comparison is not valid evidence.
* MLEAC selection is tested here, but full MLEAF/AC/AF serialization and all annotation interactions after trimming still need actual final-row comparison. QD sample-depth selection, SB/FS/SOR and remaining annotations must be integrated together without stale values.
* A safe integration must calculate every field before publication and retain high-QD and unsupported-form refusal. This component has no output-file writer and cannot bypass those guards.

Next minimal step: implement the native ordered different-ALT merge behind an isolated test adapter, feed its own ten-value likelihoods into this bridge, then add and independently verify multiallelic ExcessHet and the final retained-allele annotations. Do not enable the entry until both native pairs and trimming negatives have complete original/Rust data-row equality.

## Regression and reproduction

Existing two-site native workflow remains exact (78 intermediate and two final rows per pair), with reverse order, malformed-input and late high-QD no-partial-output checks.295 Cargo tests pass; six existing tests remain ignored. Clippy and fmt pass. Isolated bridge cases are tested separately by rustc, not counted as Cargo tests.

```sh
python3 native-gvcf-oracle/verify_retained_call.py --out tests/work/retention-new
python3 native-gvcf-oracle/verify_distinct_alt.py --prepared tests/work/distinct-alt --out tests/work/retention-native-new
python3 native-gvcf-oracle/verify_multi_snp.py --prepared tests/work/multi-snp --out tests/work/retention-regression-new
./scripts/cargo-local test --locked --all-targets
```

Pinned JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Original behavioral reference: [GATK4.7.0.0 GenotypingEngine.calculateOutputAlleleSubset](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.java) (Apache-2.0); existing [core references](FOUR-ALLELE.md) apply. New glue and synthetic harness are independently authored; no new runtime dependency, copied Java implementation or real biological dataset. Existing notices retained.
