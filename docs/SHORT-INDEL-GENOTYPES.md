# Short-indel genotype filtration and no-call workflow

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [bounded short-indel unused-ALT removal](SHORT-INDEL-ALT-REMOVAL.md) is now verified, including FT/no-call and the native workflow. Earlier rejection descriptions below are historical for that operation.

The bounded final-VCF genotype filtration path now accepts the same anchored biallelic 1–20-base insertion/deletion shape as sample subsetting, alongside SNP records. It uses a common allele-shape check rather than a separate, potentially drifting indel definition. This is processing of already called final VCF records, not BAM indel detection, gVCF generation or joint calling.

## Commands and limits

```sh
gatk-rust RustVcfWorkflow -V final.vcf.gz -O new-results \
  --sample A --sample C \
  --genotype-filter-expression 'DP < 10' --genotype-filter-name LowDP \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name LowGQ \
  --set-filtered-gt-to-nocall true --show-filtered
```

The workflow filters genotypes on the full input, selects samples/intervals with optional no-call conversion, optionally applies site filters, indexes, validates and exports. The existing no-replace directory publisher is unchanged. A plain VCF or supported indexed BGZF input is accepted; runtime Rust is tested with an empty PATH. Java/Python remain test dependencies only.

Accepted indels have one ALT, uppercase A/C/G/T alleles, a shared first-base anchor, exactly one allele of length one and 1–20 added/deleted bases. SNP and indel records may coexist. A record with multiple ALT, symbolic/star alleles, changed anchor, MNP/complex replacement or longer indel is rejected in genotype filtration. Existing 1–128-sample diploid GT/AD/DP/FT/GQ/PL and bounded header/numeric rules remain. Selection requires a proper subset of 2–128 samples. No allele normalization or sequence changes are introduced.

Expressions remain DP/GQ spaced integer comparisons and `isHet == 1`, not array JEXL. Standalone VariantFiltration inversion, missing-value and site-clearing policies retain their tested semantics; workflow genotype policy remains its previous defaults. Existing FT is retained; new matching tags are added. Missing and partially missing GT and missing array values are tested. Whole no-call genotypes skip new filters, while partial calls can still match numeric predicates.

`SelectVariants --set-filtered-gt-to-nocall true` changes filtered selected GT to `./.` but preserves AD, DP, FT, GQ and PL. It does not normalize PL or invent new GQ. AC/AN/AF and site DP follow the existing original-equivalent subset rules, including absent count fields when conversion leaves no called selected genotypes. Complete VCF and TSV comparisons include those cases, rather than merely comparing GT.

**No-ALT and failure behavior:** a standalone subset may validly emit no-call records that later fail ALLELES validation. The workflow keeps its validator enabled; if selected unfiltered evidence no longer supports an ALT, it fails and publishes no directory. Success fixtures retain an independent called ALT sample. No implicit ALT removal is performed. Indel `--remove-unused-alternates` remains explicitly unsupported, including combinations with FT/no-call; multi-ALT indels are not enabled.

## Evidence

```sh
cargo build --locked
python3 scripts/indel_genotype_audit.py --out tests/work/indel-ft-new
```

[Acceptance](short-indel-genotype-results.json) compares hash-pinned GATK 4.7.0.0 complete ordered headers/data with Rust. Six synthetic records include insertion, deletion, SNP, 20-base limits and a three-base insertion; genotypes include phase, partial/no-call, missing AD/PL/GQ and pre-existing FT. Eight filter profiles × plain/BGZF yield 16 exact complete VCF comparisons. Two complete FT→subset→table chains test no-call false/true; four native workflows include optional later site filtration. Thirty-eight guards cover malformed payloads, late unsupported allele records, unvalidated ALT-removal composition, existing outputs and mandatory validation. Four concurrent native publisher tests verify one winner and its complete original-equivalent VCF.

[Regression](short-indel-genotype-regression.json) records the old SNP AD/PL workflow and unfiltered short-indel workflow, all Rust targets, Clippy and formatting. Historical SNP-only and indel-genotype rejection descriptions in earlier milestone evidence describe their baseline; this page supersedes those genotype restrictions only. Other bounds remain unchanged.

All inputs are synthetic and nonpathogenic. This implementation and audit are independently authored; no dependencies or copied upstream implementation were added. Existing source/license attribution remains. No pending BAM/joint integrations or other repositories were modified.
