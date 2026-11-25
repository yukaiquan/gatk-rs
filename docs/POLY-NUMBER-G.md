# Numerical Number=G kernel for ploidy 2, 4 and 6

This is an independent numerical library component, **not polyploid HaplotypeCaller, CombineGVCFs or GenotypeGVCFs support**. No command calls this new interface and no user germplasm workflow changes.

`src/poly_number_g.rs` exposes checked cardinality, unphased genotype rank and integer-array projection. Diploid operations reuse `number_g` directly. Higher-ploidy cardinality is C(alleles+ploidy−1,ploidy); the rank sums the binomial contributions of sorted allele indices. Enumeration fixes the largest allele first, recursively traversing the remaining indices. Recoding preserves REF, supports ALT permutations/subsets and repeated indices for an explicit symbolic-allele mapping. It does not infer allele identity, normalize likelihoods, select genotypes or fabricate missing PL values.

Source contract: pinned Apache-2.0 GATK 4.7.0.0 [GenotypeIndexCalculator](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeIndexCalculator.java), `genotypeCount`, `allelesToIndex` and `newToOldGenotypeMap`. Implementation and probe are independently authored; existing upstream license and notices remain retained.

Bounds are explicit: only ploidy 2/4/6 and 1–64 source/target alleles. Projection additionally requires both cardinalities <=100,000, including absent PL input. Integer output requests at most 400,000 bytes; recursion depth is at most six, with a six-index stack array and no full genotype-map allocation. Binomial intermediates use checked u128 multiplication and checked conversion to usize; ranks use checked sums. The new higher-ploidy allocation uses fallible reservation; the reused diploid allocation behavior is unchanged. Count/rank queries may report counts larger than the projection budget without allocating them. These limits are numerical-library limits, not new command acceptance.

## Executed verification

```sh
python3 scripts/poly_number_g_audit.py --out /absolute/new/scratch
./scripts/cargo-local test --locked --lib number_g
./scripts/cargo-local clippy --locked --lib -- -D warnings
./scripts/cargo-local fmt --check
```

[Results](poly-number-g-results.json): **1,417** comparisons with the hash-locked original JAR (215 diploid, 397 tetraploid, 805 hexaploid). Inputs use 1–5 nominal source indices and sequential integer PL arrays; mappings include REF only, ALT deletion/permutation and repeated symbolic mappings. Rank probes cover sorted and reversed genotypes. The complete original/Rust textual outputs match. Seven unit tests (four existing diploid, three new) cover counts/order, absence, malformed lengths/mappings, budget boundary, huge arguments/overflow and the prior diploid regressions. Initial Clippy reported one collapsible conditional; it was corrected and checks passed.

No biological sequence, sample, VCF/BAM, Caller, multi-site integration or previously refused test was used. Higher-ploidy likelihood generation, allele-frequency/posterior models, genotype calling thresholds, GQ/QUAL, annotations, gVCF block semantics and complete command/file comparisons remain unverified. This kernel alone cannot establish hexaploid oat variant-calling compatibility.
