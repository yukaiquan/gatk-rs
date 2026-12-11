# Restricted overlapping paired SNP Genotype

Follow-up: [clean three-stage cold regression](OVERLAP-COLD-CHAIN.md) now reruns both implementations from the original synthetic BAMs in new directories.

Base e84699ff. The installed experimental GenotypeGVCFs accepts the separately validated overlapping-paired single-SNP merge plus a covered reference sample in explicit `rust-pair` mode. This is a plain-file, two-diploid-sample profile. Defaults, scientific formulas and other profiles are unchanged.

The exact merged source is `gatk-rust-native-combine-overlapping-snp-dev-v1`. Admission validates the complete schema, reference/contig, distinct samples, continuous reference blocks, one heterozygous SNP contributor, covered reference, field cardinalities, depths and annotations before calculation/publication. It reuses the existing joint kernel; it does not infer results from Broad output. Unknown, conflicting or duplicate sources are rejected. These are structural provenance checks, not cryptographic authentication of the original BAM: a VCF alone cannot prove mate geometry.

## Actual installed comparison

All inputs are artificial and non-pathogen. Caller and Combine inputs are the persisted, verified products of the preceding [Combine acceptance](COMBINE-OVERLAPPING-SNP.md). This round reran Broad 4.7.0.0 Genotype on its independently generated merged files and installed Rust Genotype on the actual Rust merged files, for both sample input orders. It did not rerun BAM-to-Caller this round. Broad files are comparison-only.

[Before](overlap-genotype-before.json): the previous installed binary rejected all four requests at source admission. [After and exact commands](overlap-genotype-results.json): all four final data rows match byte-for-byte, including INFO ordering, alleles, QUAL, all INFO and FORMAT/sample fields. Runtime metadata/header provenance are not required to match. HTSlib reads every final Rust VCF and checks sample identities.

| Synthetic case | Final rows per order | QUAL | INFO DP | Variant GT / AD / DP / GQ / PL |
| --- | --- | --- | --- | --- |
| Sparse agreeing overlap, six fragments | 1 | 103.91 | 42 | 0/1 / 6,6 / 12 / 99 / 112,0,112 |
| Conflict-quality overlap, thirty fragments | 1 | 467.91 | 90 | 0/1 / 30,30 / 60 / 99 / 476,0,476 |

Both have AC=1, AN=4, AF=0.250. The reference sample remains 0/0, AD=30,0, DP=30, GQ=90, PL=0,90,1343. These are measured results, not implementation constants. The full acceptance took 7.58 seconds.

There are 32 negative checks across the two cases: missing/duplicate/unknown/conflicting source, malformed PL, duplicate sample, wrong record REF, wrong reference, late invalid END/truncation, existing output, missing opt-in or explicit mode, and rejected compression/CSI/bundle requests. New outputs are absent on rejection; existing sentinel contents are preserved.

[Old nonoverlap paired Genotype](overlap-genotype-old-paired.json) still matches both orders (3.08 seconds). [Separated native compressed three-step regression](overlap-genotype-native.json) passes complete rows, 54 Rust CSI and 54 Broad TBI queries, negative checks and a single-winner publication race (9.73 seconds). Library tests: 195 passed. Strict all-target Clippy passed. Full `cargo test --offline --locked` passed: 419 passed, 8 explicitly ignored; ignored fixture-dependent tests are not claimed as executed. Results are retained in the local evidence log.

## Reproduce

From the source checkout, with existing synthetic fixtures and pinned Broad jar:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --root ../install-overlap-genotype-new
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_overlap_genotype.py \
 --fixture ../same-alt-low --case ../evidence/overlap-combine-v3 \
 --binary ../install-overlap-genotype-new/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/overlap-genotype-new
```

Use new installation/result directories. The wrapper verifies parent/child acceptance records and reuses the existing paired Genotype runner, which checks input hashes and pinned jar. Missing inputs fail; `--expect-blocker` records the old binary rejection. Committed JSON uses `$ROOT` for the checkout parent. It contains commands/results, not raw BAM/reference fixtures.

Actual command pattern (also recorded with exact arguments in JSON):

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-input-mode rust-pair \
 -R REF.fa -V VERIFIED-MERGED.g.vcf -O NEW.vcf \
 --create-output-variant-index false
```

Not validated or enabled: arbitrary overlap geometry, multiple SNPs/indels, multiple contributors, other ploidies, uncovered reference at the variant, paired BGZF/CSI input/output, larger budgets or general GATK compatibility. No new flag, production default, push, upload or deployment.
