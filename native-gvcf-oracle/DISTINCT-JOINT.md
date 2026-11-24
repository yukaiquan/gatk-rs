# Full-retention native different-ALT joint development entry

2026-11-24, based on private main0e71b3d. New `native_distinct_joint_dev` performs **Rust native merge → Rust inference/projection → ordinary final VCF**, without Java or Python at runtime. It connects the previously verified four-allele AF/retention and three-allele projection cores to existing depth, strand, formatting and exact heterozygosity components. It does not invoke original GATK to generate results. Original Java is exclusively a validation oracle.

## Deliberately narrow contract

Two diploid samples, a single shared SNP, one different real ALT contributed by each sample, both ALTs retained at the fixed confidence30 threshold. Each projected genotype must be reference/its unique ALT, with no depth assigned to the other ALT. Both samples have positive depth <=200 and the existing strict native producer schema, reference-block coverage and resource bounds. Output is a new plain `.vcf`, never gVCF/compressed output, never overwrites a file or an existing index sidecar.

Trimming either real ALT, no-call/low-confidence states, ambiguous projected genotypes, non-reference/non-reference genotypes, high QD>=35, unvalidated native forms, indels, more samples/sites and unknown annotations remain refused. Every calculation and validation completes before the shared no-clobber publisher runs. Existing native joint/merge entry defaults are unchanged and continue rejecting different ALTs; this explicitly named developer example is separate. No main CLI or general clinical/real-data compatibility is claimed.

## Field semantics

- ALT/Number=R AD/Number=G PL/GT preserve the Rust merger's independently determined order. Removing NON_REF retains three AD values and six PL values. GQ is inferred from retained likelihoods and capped99.
- AC/AF derive from projected genotypes in retained-ALT order; AN=4 is enforced by the two called diploid inputs. MLEAC/MLEAF come from the existing four-allele AF model and the selected allele indices, not copied AC or stale input MLE fields.
- Per-sample SB is not an allele-depth vector. Both validated four-count contributions are pooled for the shared FS/SOR implementation.
- QD uses summed retained AD for each variant sample and the existing alternate-depth>1 selection rule. The unique-ALT contract permits reuse of the validated two-bin depth calculation without changing sample identity or dropping allele depth. High-QD randomization remains explicitly refused.
- ExcessHet is recomputed. For these reference-containing genotypes, the original GenotypeUtils multiallelic rule chooses the best supported ALT, extracts ref/ref, ref/ALT, ALT/ALT likelihoods, renormalizes and rounds contributions. The existing exact-test component then computes the result. Input ExcessHet is not propagated. Genotypes without reference alleles are outside this entry's contract.
- MQ derives from merged RAW_MQandDP moments. Optional RankSum fields use the merger's upper-median values and existing Java-compatible VCF formatting. All14 supported INFO fields are serialized in original order. No omitted annotation is replaced with a fabricated value.

## Executed evidence

[Harness](verify_distinct_joint.py) and [results](distinct-joint-verification.json) compare complete final data rows, not just core fields:

1. Two **untouched** frozen original HaplotypeCaller4.7.0.0 producer pairs, both input orders: every40 intermediate rows and complete final SNP row match. Asymmetric source quality gives QUAL914.52 vs794.52 and preserves the appropriate allele-specific PL/AD.
2. A separately labeled modified equal-start diagnostic changes ALT order on input reversal; all22 intermediate rows and both complete final rows match. GT/AD/PL change consistently with allele identity.
3. Two explicitly modified depth diagnostics exercise QD restricted versus fallback depth (14.45 vs7.23), raw MQ50.99, negative BaseQRankSum, ReadPosRankSum half-up formatting and stale input ExcessHet17.125. Original and Rust complete rows match, with freshly computed ExcessHet1.7609.
4. A modified diagnostic gives both contributors the same strand imbalance, verifying nonzero FS and changed SOR. Both input orders match full rows; this is distinct from the original opposed-strand producer pairs.

That is12 full-command comparisons across six pairs. Every Rust run uses an empty PATH. Original GenotypeGVCFs also reads each Rust merged intermediate, independently reproducing the final row. Pysam reads the final VCF headers and verifies two ALTs and AD/PL cardinalities. Header byte identity is not claimed: source/provenance and descriptions differ.

Ten refusal cases cover trimming, low confidence, high QD, four output suffixes and three sidecars; successful destinations are also retried to prove non-overwrite. Directory snapshots check that refusals leave no newly published file or temporary residue. Original trimming/no-call behavior is checked independently; this entry intentionally refuses those branches instead of silently emitting partial/subset output.

Regression: existing two multi-SNP pairs, three same-ALT dual-contributor pairs and five single-contributor paths retain exact full rows and their refusal/output checks, including2205 FS/SOR table comparisons. Cargo306 tests pass, six pre-existing ignored; all-target Clippy with warnings denied and fmt pass. The added Cargo count includes shared modules tested through the new example, not ten new independent algorithms.

The native examples all have one strong unique ALT per sample: their inferred MLE counts happen to equal hard counts. Unequal MLE versus hard-count cases remain independently verified in the previously recorded AF component tests; these native rows do not establish broader allele-count/trimmed-annotation compatibility. General multiallelic ExcessHet, weak/missing samples, allele trimming and arbitrary annotations are still out of scope.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_distinct_alt.py --out tests/work/distinct-new
python3 native-gvcf-oracle/verify_distinct_joint.py --prepared tests/work/distinct-new --out tests/work/distinct-joint-new
target/debug/examples/native_distinct_joint_dev REF.fa A.g.vcf B.g.vcf NEW.vcf
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Pinned GATK4.7.0.0 JAR SHA256882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Existing fixture preparation and dependency setup apply. Generated BAM/gVCF/JAR files are not committed.

## Sources and licenses

New bounded orchestration and validation code is independently authored. Behavioral baseline is GATK4.7.0.0 commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8, Apache-2.0. In particular, [GenotypeUtils.computeDiploidGenotypeCounts](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/GenotypeUtils.java) defines the multiallelic best-ALT likelihood selection. Existing provenance in [DISTINCT-MERGE.md](DISTINCT-MERGE.md), [FOUR-ALLELE.md](FOUR-ALLELE.md), [RETAINED-CALL.md](RETAINED-CALL.md), [DEPTH-ANNOTATIONS.md](DEPTH-ANNOTATIONS.md) and [FINAL-INFO.md](FINAL-INFO.md) applies. Retain all original Apache/MIT notices. No upstream Java code, new dependency, or real biological dataset is redistributed.
