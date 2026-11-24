# Single-base deletion covering the other sample SNP — 2026-11-24

Later bounded [pure Rust overlap joint entry](OVERLAP-JOINT.md) validates a separate star-aware mode. The historical scope and evidence below remain unchanged.

Based on private main `c3e791a`. `native_overlap_merge_dev` is a **merge-only development example**, not a Rust joint caller. It accepts two strict native producer tracks: exactly one single-base deletion in one sample and exactly one SNP at its deleted base in the other. The deletion has a two-base REF and anchor-only ALT, with unequal anchor/deleted bases. Source star alleles, longer deletions, extra events, phased calls and arbitrary overlap remain rejected. Existing producer-schema, contiguous coverage, reference, file, sample and numeric limits remain unchanged.

## Native evidence

`prepare_overlap_native.py` creates a deterministic abstract random reference and synthetic reads, then invokes unmodified GATK4.7.0.0 HaplotypeCaller with default GVCF production. No output headers or data are edited. Three cases put the deletion in sample A, in sample B, and in sample A with asymmetric forward/reverse support in both samples. They share one locus but exercise contributor-role exchange and strand-sensitive annotations. This is a narrow native fixture family, not broad genomic evidence.

At451 the original sources represent `TC→T`; the other sample represents `C→A` at452. Rust emits the original complete intermediate sequence, including the451 deletion anchor and452 `REF=C, ALT=A,*,<NON_REF>`. Source AD/PL are remapped to four alleles / ten diploid genotypes. The deletion carrier's concrete ALT becomes star at452, while missing real alleles use source NON_REF likelihoods. FORMAT/SB remains attached to each source sample. INFO at452 is calculated from the event beginning there; pooled DP still includes both active records. The deletion annotation is not incorrectly contributed a second time at its interior.

`verify_overlap_native.py` independently runs original CombineGVCFs in both input orders for all three cases. All41 intermediate data rows match exactly in each of six comparisons. Original GenotypeGVCFs then reads the Rust intermediate; both complete final data rows match the original pipeline. The final452 record retains `A,*`, while451 remains the anchored deletion. These comparisons cover every emitted data column, including GT/PL/AD and all INFO annotations, not just selected fields. Header provenance/descriptions intentionally differ; header byte identity is not claimed. Source hashes are checked before and after. Rust merge runs with empty PATH, without invoking Java.

**Java downstream is an independent interoperability oracle, not a Rust implementation of the final step.** The existing isolated-deletion Rust joint entry rejects all six overlapping inputs. Its special handling of a star-only interior row is not valid for a row containing a real SNP plus star. The remaining work is star-aware site inference/retention and downstream annotation validation; the existing generic different-ALT path must not be assumed equivalent. No new Rust final-genotyping admission is made.

## Safety and regression

29 checks cover existing outputs, old-joint rejection, source-star input, multi-base deletion, phasing, unknown INFO, missing SB, malformed PL, trailing corruption, duplicates, loss of the required deletion, duplicate sample names, unsupported suffixes and index-sidecar conflicts. Byte snapshots of the entire result directory must remain unchanged on rejection. Computation completes before the existing staged no-overwrite single-file publisher is invoked. The merge output uses a new plain `.vcf` pathname but contains intermediate gVCF records; it is not a final variant call file.

Old isolated deletion tests still verify that its pure-star interior row does not become an independent variant:4 native plus8 separately labeled modified reference-block comparisons,56 protection checks. Old insertion regression passes46 protection checks; mixed multi-SNP regression and all-target Rust checks are recorded in STATUS. No production CLI, dependency, general spanning-deletion support or unrelated repository changes.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_overlap_native.py --out tests/work/overlap-native
python3 native-gvcf-oracle/verify_overlap_native.py \
  --prepared tests/work/overlap-native --out tests/work/overlap-verify
# The two output directories must be fresh. Java and pysam are oracle/generator dependencies.
target/debug/examples/native_overlap_merge_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
```

[Recorded complete rows and refusals](overlap-native-verification.json). Fixture hashes and pinned original JAR SHA256 are included. Generation artifacts remain ignored.

## Sources and licensing

Behavioral reference remains GATK4.7.0.0, source commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, especially `ReferenceConfidenceVariantContextMerger` and CombineGVCFs/GenotypeGVCFs. The independently authored Rust changes reuse existing remapping and native annotation code; GATK Apache-2.0 and existing HTSJDK MIT attribution remain in NOTICE and third-party records. No upstream implementation, new dependency or real biological dataset is copied into this milestone.
