# Bounded sample-count-driven SNP workflow: four and five samples

Based on private main `c93c3ae`. `native_cohort_dev` runs the same bounded slice-based implementation for four or five samples. It does not add a fourth/fifth sample-specific algorithm, copy a final column, or extend the existing four profiles implicitly. Old two-/three-sample APIs retain their counts and behavior.

## Development boundary and invocation

```sh
cargo build --locked --example native_cohort_dev
# Existing cloud toolchain may instead use ./scripts/cargo-local.
target/debug/examples/native_cohort_dev joint REF.fa NEW.vcf A.g.vcf B.g.vcf C.g.vcf D.g.vcf
# Add E.g.vcf for five samples; use merge instead of joint for intermediate records.
```

Exactly four or five diploid native producer tracks, one biallelic SNP position, one or two same-ALT heterozygous contributors, and remaining reference-only samples. This preserves the already validated producer genotype/annotation domain; homozygous-ALT native records and three or more variant contributors are **not** newly admitted. The reference/individual-file caps remain4096 bases/1MiB, and all tracks must cover the same contiguous producer interval. Native joint depth stays1..200 per sample. Different ALT, indels, multiple sites, zero/missing/flat native evidence, low confidence, QD>=35 and unsupported counts refuse.

The output is a new uncompressed `.vcf` in an existing directory, with no existing destination or conflicting index sidecars. Merge mode contains intermediate gVCF records; joint mode contains the ordinary final variant. All computation finishes before publication. The command never invokes Java or Python; those are independent validation dependencies. No automatic fallback or formal CLI registration is added.

## Shared logic, bounded resources

The merger validates a source slice and emits sorted sample columns from that slice. It unions boundaries across all tracks, selects each track's actual evidence and sums all applicable depth/raw fields. A maximum of two variant contributors deliberately retains the verified native annotation median/SB domain. Different-ALT input still refuses rather than reusing a two-source ALT-arrival algorithm on more inputs.

AF iteration, variant-depth QD and likelihood-derived ExcessHet operate on slices through bounded four/five-sample wrappers. The existing two- and three-sample wrappers reuse the same private calculations. The final workflow derives expected AN from the admitted count and requires all diploid samples to be called; AF/MLEAF use this called AN. There are no hardcoded sample names or per-position results in runtime code. Count is capped at5 rather than claiming arbitrary cohort sizes or numerical/resource guarantees beyond the tested domain.

## Genuine producer inputs and selected orders

`prepare_cohort_native.py` independently runs pinned GATK4.7.0.0 HaplotypeCaller on ordinary nonpathogenic synthetic BAMs; no source gVCF is rewritten. A/B/C/D/E have respectively24/20/14/10/6 reads, with different read spans and reference-block boundaries. Four families deliberately move the variant contributors across output columns:

| Family | Samples | Heterozygous contributors | Original QUAL | AN | AF = MLEAF | QD | ExcessHet |
| --- | --- | --- | --- | --- | --- | --- | --- |
| four_single |A–D|A|455.75|8|0.125|18.99|0.0000|
| four_dual |A–D|B,D|569|8|0.250|18.97|0.6695|
| five_single |A–E|E|106.27|10|0.100|17.71|0.0000|
| five_dual |A–E|A,D|646.01|10|0.200|19.00|0.5115|

Each family is checked in four deliberately different orders: natural, reverse, rotated and even-index/odd-index interleaved. These are **selected permutations**, not all24/120 possible permutations. Fresh original CombineGVCFs and GenotypeGVCFs run for each order. All58 four-sample or64 five-sample intermediate records, and the complete final record, match exactly in16 comparisons. Original GenotypeGVCFs also reads each Rust intermediate with identical final output. Source hashes are checked before/after, Rust runs with empty PATH, and pysam independently checks sorted sample order, AN and AD/PL cardinality. Header descriptions/provenance are not claimed byte-identical. [Complete native rows and protection evidence](cohort-native-verification.json).

## Actual difference found and corrected

The first four_dual run matched all values but Rust wrote QUAL `569.00`, whereas the original wrote `569`. Inspection of the pinned embedded HTSJDK VCFEncoder and an independent invocation of its actual formatting method confirmed two-decimal rounding followed by removal of a terminal `.00`. The new cohort QUAL formatter implements that general rule, including decimal-half boundaries. It is not a special case for569 and does not round the underlying quality used by inference or QD. Old paths keep their pre-existing formatting to honor their contracts.

## Independent component evidence

`verify_cohort_components.py` compares actual shared Rust modules with pinned original APIs for both sample counts:

- 252 AF/MLE cases: native likelihood vectors plus deterministic unrelated vectors, with forward/reverse/rotated sample arrangements. Phred values match at nine printed decimals; MLE counts match exactly.
- 300 ExcessHet cases spanning reference, heterozygous, homozygous-alt, flat and weak likelihood components.
- 200 QD cases check both the exact original depth denominator and formatted score, including AD alternate-count restriction/fallback and reference samples excluded from denominator.
- 1012 QUAL spelling cases, including integer outputs, half-cent boundaries, the observed569 transition and the explicit formatting budget endpoints.

All match. These component diagnostics do not admit their broader genotype patterns as native producer records, and nine-decimal AF equality is not a bit-exact claim. [Component summary and trace hash](cohort-components-verification.json).

69 negative/output checks cover low confidence, high QD, phasing, malformed PL, missing SB, indels, last-sample corruption/gaps/unequal endpoints, different ALT, a third contributor, duplicates, too few/many samples, unsupported modes, existing files/sidecars, invalid suffixes and missing directories. Refusal must leave the result directory byte-identical, without partial VCF or temporary files.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_cohort_native.py --out tests/work/cohort-native
python3 native-gvcf-oracle/verify_cohort_components.py --out tests/work/cohort-components
python3 native-gvcf-oracle/verify_cohort_native.py \
  --prepared tests/work/cohort-native --out tests/work/cohort-native-final
```

Use fresh generated/verification directories. Scripts pin the original JAR hash. The older unified and three-sample regressions remain separate checks, recorded in STATUS.

## Source and licensing

AF/annotation behavior retains the existing pinned GATK4.7.0.0 Apache-2.0 references. QUAL spelling follows the embedded HTSJDK VCFEncoder contract (MIT), tested directly rather than importing its implementation. Rust slice orchestration and formatting code are independently authored. Existing notices remain; no new dependency, copied upstream implementation, real sample or biological dataset is added. Only gatk-rs changes. This remains a small synthetic-data development slice, not general cohort or complete GATK support.

A separate [three-site cohort developer example](COHORT-MANY.md) verifies multiple separated SNPs and rotating contributor sets for three/four/five samples. This single-site entry retains its original contract.
