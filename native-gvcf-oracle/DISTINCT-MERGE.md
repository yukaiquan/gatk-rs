# Native different-ALT merge development entry — 2026-11-24

Based on private main deaeeba. `native_distinct_merge_dev` is an independent, pure Rust **merge-only** development command. It uses the existing strict native parser, reference-block merger and staged no-overwrite writer, and integrates the verified AD/PL remapper. Existing native merge and native joint commands retain their different-ALT refusal; no main CLI or multiallelic Rust final VCF is released.

## Contract and implementation

Exactly two distinct diploid samples, one shared SNP position, one different real A/C/G/T ALT per sample, each source heterozygous 0/1 with NON_REF AD zero. All existing producer-schema, reference, contiguous-coverage, one-contig (<=4096 bases), file-size (<=1 MiB), annotation and quality constraints remain. Inputs and output are ordinary local text; output must be a new `.g.vcf`, without existing idx/tbi/csi sidecars. No indels, phasing, additional sites, broader cohorts or unknown annotations. Computation completes before publication; failures must not leave a partial output or overwrite existing files. This is a narrow tested synthetic-data slice, not general CombineGVCFs compatibility.

ALT order follows the two input record streams, including their reference blocks. The bounded implementation reproduces the two-source HTSJDK start-ordered priority queue: after consuming a source, an equal-start record already in the queue precedes that source's advanced head. Initial ties follow input iterator order. CombineGVCFs closes pending contexts in reverse arrival order; the resulting real ALTs precede NON_REF. It is neither lexical sorting nor unconditional sample-name order.

AD expands 3→4 and diploid PL 6→10 using the existing remapper; an absent real ALT uses source NON_REF likelihoods. SB remains each source's four strand counts. Raw MQ components and DP are summed, scalar annotation upper medians and reference-block union behavior reuse the existing validated code. Intermediate GT stays no-call, matching original CombineGVCFs. Source MLEAC/MLEAF are not propagated as final inferred values.

## Actual evidence

[Verifier](verify_distinct_merge.py) and [recorded results](distinct-merge-verification.json): two frozen **unmodified** original HaplotypeCaller4.7.0.0 gVCF pairs, both input orders. All40 intermediate data rows per run are byte-identical to freshly run original CombineGVCFs, including ALT, complete AD/PL/SB, raw MQ, RankSum, DP/MIN_DP/GQ and reference blocks. Input hashes are verified before and after. Original GenotypeGVCFs reads each Rust output and produces the complete expected final row. Rust runs with an empty PATH; Java is only the independent oracle/downstream interoperability test. Header identity is not claimed: command provenance headers differ.

A separately labeled **modified diagnostic** copies one producer's reference-block partition into the other sample while retaining its own SNP. This exercises equal-start source ties. AB produces C,A,NON_REF and BA produces A,C,NON_REF. All22 intermediate rows and each downstream original final row match in each order. This falsifies a hardcoded allele/sample ordering rule; it is not passed off as untouched producer evidence.

Nine refusal shapes cover same ALT, indel, missing SB, unknown annotation, reversed record order, phased genotype and three pre-existing sidecars. Existing output bytes and directory contents are preserved. Old native joint refuses the different-ALT inputs in both orders. Old regressions pass: two multi-SNP pairs (78 intermediate/two final rows each), three same-ALT dual-contributor pairs and five single-contributor strand paths, including their rejection/no-clobber checks and2205 exact formatted FS/SOR tables. Cargo:296 passed, six existing ignored; fmt and all-target Clippy with warnings denied pass.

## Reproduction

```sh
./scripts/cargo-local build --locked --examples
python3 native-gvcf-oracle/prepare_distinct_alt.py --out tests/work/distinct-new
python3 native-gvcf-oracle/verify_distinct_merge.py --prepared tests/work/distinct-new --out tests/work/distinct-merge-new
target/debug/examples/native_distinct_merge_dev REF.fa A.g.vcf B.g.vcf NEW.g.vcf
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
```

Pinned oracle JAR SHA256:882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365. Existing generator setup and dependencies are documented in [DISTINCT-ALT.md](DISTINCT-ALT.md).

## Remaining work and provenance

Rust final different-ALT joint genotyping remains closed. The isolated AF/retention/projection components still need complete multiallelic final annotation integration and full-row validation, including allele trimming, ExcessHet and QD interactions. Original downstream success here does not mean Rust performed that joint step. Historical diagnostic documents retain their original milestone scope; this document supersedes the earlier merge blocker only.

Behavioral research consulted GATK4.7.0.0 at commit0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8 (Apache-2.0):

- [CombineGVCFs.endPreviousStates](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/CombineGVCFs.java)
- [ReferenceConfidenceVariantContextMerger](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.java)
- [MultiVariantDataSource](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/engine/MultiVariantDataSource.java)
- [HTSJDK5.0.0 MergingIterator](https://github.com/samtools/htsjdk/blob/5.0.0/src/main/java/htsjdk/samtools/util/MergingIterator.java) (MIT).

The Rust two-source simulation and harness are independently authored; no Java implementation is copied or linked. Existing Apache/MIT license notices remain, no dependencies or real biological data are added.
