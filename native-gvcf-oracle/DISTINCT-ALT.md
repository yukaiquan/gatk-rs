# Different ALT native gVCFs: measured blocker and remapping component

2026-11-24, based on private main cfa5b29. **Diagnostic/component milestone only. Neither native merge nor native joint admission is expanded.** Both still reject different real ALTs at one SNP before publication. No final Rust multiallelic VCF is claimed.

## Native producer evidence

The [generator](prepare_distinct_alt.py) creates two independent ordinary synthetic BAMs and runs pinned HaplotypeCaller4.7.0.0 separately. Both untouched gVCFs contain one heterozygous SNP at chr1:451 (reference T), with sample A/B supporting A/C in one case and C/A in the other. Opposite strand mixtures distinguish per-sample SB; the second case also lowers B's ALT base quality to30, producing distinct PL and QUAL. No producer VCF is edited or supplied candidate alleles.

The [verifier](verify_distinct_alt.py) runs original CombineGVCFs and GenotypeGVCFs in both input orders. All40 intermediate rows and the complete final row are byte-identical between AB and BA for each case and match the original generation run. An additional allele-identity canonical comparison checks Number=A/R/G and GT semantics across the complete records. The [evidence file](distinct-alt-verification.json) contains all rows, input hashes and exact original commands; inputs are hashed again afterward.

Observed ALT is C,A,<NON_REF> for the first case, A,C,<NON_REF> for the swapped-producer case, stable under command-line input reversal in these runs. This does not establish a general allele-order rule: do not assume lexical sorting or that the first CLI input determines order.

## Field mapping actually verified

* Number=R AD expands from3 values to4, and final removal of NON_REF leaves3. The source's absent real ALT maps to its NON_REF slot; this component accepts only source NON_REF AD=0.
* Diploid Number=G PL expands6→10 using triangular genotype indexing `b*(b+1)/2+a`. A missing real ALT maps to NON_REF likelihood, **not zero**. Final removal of the last allele retains the first6 entries in these measured cases.
* Sample A becomes GT0/2 and sample B GT0/1 under the measured target orders. Genotype identity is tested against alleles, not assumed numeric labels.
* SB remains the source sample's four counts, not a Number=R array. Both samples' SB values match their original producer records exactly in each merged order.
* Stale source MLEAC/MLEAF disappear at merge. Final AC, AF, MLEAC and MLEAF have two values aligned to the final ALT list. Observed MLEAC1,1 and MLEAF0.250,0.250 are symmetric, so these examples do **not** validate unequal per-ALT inferred-count order or a Rust multiallelic posterior.

The isolated [Rust remapper](allele_remap.rs) takes an explicit target ALT order and implements only the bounded AD/PL operation. Eight sample/order projections match original merged arrays exactly; three invalid component inputs refuse. It is not imported by the native runtime and does not generate INFO, QUAL, GT or a VCF. Diagnostic compilation/running uses rustc and an empty runtime PATH; Java is only the oracle. Existing runtime entries are exercised in both orders and refuse without any output or temporary residue.

## Exact blocker and minimum next path

The current `joint-oracle/site-qual/model.rs` hardcodes three alleles [REF,SNP,NON_REF], six diploid genotypes, one SNP pseudocount, one NON_REF pseudocount, a single no-SNP posterior and one scalar MLE count. The measured intermediate has four alleles and ten genotypes. Passing the first six PL values would reinterpret a second real SNP as NON_REF and drop remaining genotype evidence. Adding the two old scalar QUALs is not equivalent: original final QUAL is914.52 in the balanced case and794.52 in the unequal-quality case, requiring joint multiallelic inference.

Minimum implementation sequence:

1. Resolve the target-allele ordering contract from the pinned merger/engine and validate it on asymmetric retained-allele cases. Reuse tested AD/PL mapping, retaining sample SB and combining raw annotations.
2. Add an explicit four-allele/ten-genotype AF calculation with pseudocounts for both real SNPs and separate NON_REF, per-real-allele absence posteriors, converged allele counts and validated emission/subsetting. Differential-test asymmetric counts and near-threshold retention, not just the symmetric examples here.
3. Generalize sample projection to three retained alleles/six PL values, GT indexing and GQ. Then validate multiallelic ExcessHet, QD variant depth and allele-indexed MLEAC/MLEAF; do not reuse the current biallelic ExcessHet routine unchecked.
4. Only integrate after original intermediate and complete final row parity, both sample/allele orders, all rejection boundaries and late-failure no-output tests. Existing high-QD, phased, indel and resource restrictions remain.

## Reproduce and regression

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_distinct_alt.py --out tests/work/distinct-new
python3 native-gvcf-oracle/verify_distinct_alt.py --prepared tests/work/distinct-new --out tests/work/distinct-check
python3 native-gvcf-oracle/verify_multi_snp.py --prepared tests/work/multi-snp --out tests/work/distinct-old-multi
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Actual regression: both existing two-site native pairs still match all78 intermediate/two final rows and all publication/rejection checks.295 Cargo tests pass, six existing ignored; clippy passes. The isolated remap is verified by the separate executable oracle, not counted as Cargo tests. No runtime code or dependency changed.

## Provenance

Pinned GATK4.7.0.0 JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Behavioral source (Apache-2.0), commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8: [ReferenceConfidenceVariantContextMerger.mergeRefConfidenceGenotypes](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java), which delegates allele-index and genotype-index remapping. Existing Apache-2.0/MIT notices are retained. New diagnostic Rust and synthetic harnesses are independently authored; no third-party implementation, new runtime dependency or real biological data is redistributed.
