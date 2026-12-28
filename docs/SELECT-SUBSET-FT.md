# SelectVariants: filtered genotype statistics and FORMAT/FT

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current update: [FT/no-call/ALT-removal combinations](SELECT-SUBSET-COMBINATIONS.md) supersede the earlier one-ALT, FT-combination and missing-GT removal restrictions below. Historical evidence is retained.

Update: bounded no-call conversion is now implemented separately; see [current contract](SELECT-SUBSET-NOCALL.md). Earlier refusal evidence below is historical; conversion-plus-removal remains refused.

Baseline private main `dd6778c`. Existing sample subsetting now supports FORMAT/FT on ordinary biallelic SNP records. This preserves the selected genotype and its other fields while excluding filtered genotypes from recomputed AC/AN/AF/DP. No conversion to no-call and no unused-ALT removal is enabled.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn A -sn B -OVI false --add-output-vcf-command-line false
```

The existing proper-subset,2–128-input-sample, plain-VCF and known-field contracts remain. FT-bearing records must be biallelic; the existing two-ALT path without FT is unchanged. Original-count flags can be combined with FT.

## Requested three-row original witness

Input has A/B/C, INFO/DP=99, FORMAT=GT:DP:FT; unselected C is1/1:20:Other. A is0/1:17:LowGQ in all three rows. Actual pinned GATK4.7.0.0 and Rust results for selecting A+B:

| B input | Output INFO | A output | B output |
|---|---|---|---|
| 0/0:5:PASS | AC=0;AF=0.00;AN=2;DP=5 | 0/1:17:LowGQ | 0/0:5:PASS |
| 0/0:.:. | AC=0;AF=0.00;AN=2;DP=99 | 0/1:17:LowGQ | 0/0:.:PASS |
| 0/0:0:. | AC=0;AF=0.00;AN=2;DP=0 | 0/1:17:LowGQ | 0/0:0:PASS |

All three output FORMAT fields are GT:DP:FT. A's depth17 remains in its genotype, but contributes no INFO/DP. Missing eligible depth causes original INFO/DP fallback; eligible zero depth is present and produces zero.

Selecting B alone outputs GT:DP, GT, GT:DP respectively, with genotype0/0:5,0/0,0/0:0 and the same three INFO results. FT is absent from the row's FORMAT when no selected sample is filtered; the declared FT metadata line remains. Unselected filtered C cannot force FT into the output row.

## Exact behavior and bounds

* Only filtered selected genotypes are excluded from counts/depth. Unfiltered no-calls still contribute present DP; partial no-calls contribute their called alleles. All-filtered selection emits AC=0/AF=0.00/AN=0 and uses original DP if present. With no original DP and no eligible depth, no DP is fabricated.
* GT, AD, DP, GQ and PL output still follows the existing writer semantics, even for filtered/no-call genotypes. Filtered GT is not rewritten to no-call.
* FT is emitted if at least one selected genotype has a filter. Other selected samples receive PASS, whether their input was PASS, dot or a missing trailing value. Internal missing DP before FT remains dot. Without selected filters FT is omitted.
* Distinct filter identifiers may be joined by semicolons and are sorted lexicographically. Accepted identifiers start with an ASCII letter and contain letters, digits, underscore or hyphen. Dot, PASS and absent trailing FT mean unfiltered. Duplicate/empty labels, mixed PASS/dot lists, numeric-only or other syntax are refused rather than guessed.
* FT must have Type=String and Number=1 or Number=.. The original repairs Number=1 to Number=. with Description="Genotype-level filter". An already standard Number=. declaration preserves its description. Both forms are tested, including full metadata equality; rewriting every FT description would be incorrect.
* Filtered and unselected samples still undergo validation. Invalid GT/DP/arrays cannot hide behind FT or site filters. Unsupported multiallelic FT, no-call conversion and ALT removal reject before publishing. Failure preserves old output and leaves no partial output/temp file; successful replacement is unchanged.

## Reproduction and validation

```sh
python3 scripts/select_subset_ft_audit.py --out tests/work/ft-fresh
python3 scripts/select_subset_ft_audit.py \
  --reuse tests/work/ft-fresh --out tests/work/ft-repeat
```

[Recorded evidence](select-subset-ft-results.json):27 actual original CLI comparisons,270 complete data rows, exact sample headers and complete metadata lines (metadata order ignored). Six newly authored synthetic inputs cover2/3 samples, reverse input/request order, GT:DP:FT and reordered full FORMAT, no original INFO, both FT declaration forms, no-call/partial/phased GT, all-filtered and PASS/dot/missing FT, sorted compound labels and original-count flags. Rust runs with empty PATH; original Java is only an independent oracle.

26 guard executions (fresh and existing output) cover malformed labels, invalid filtered/unselected DP/GT, hidden bad later rows, wrong/absent FT schema, valid two-ALT input with FT, and the two explicitly unsupported transformations.

Regression:24 retained-two-ALT comparisons/244 rows and38 guards (plus two original-only removal diagnostics),17 cohort comparisons/32,832 rows and20 guards,26 FORMAT comparisons/36 guards,43 GT/DP comparisons/37 guards,13 synthetic sample edges,20 selection safety cases,64 NON_REF comparisons/9 guards,36 indel-size comparisons/12 guards.487 Rust tests pass, six ignored; strict Clippy/fmt pass. After the final FT header refinement, the GT/DP and two-ALT regressions were repeated successfully.

Pinned original JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`; [SelectVariants source provenance](select-variants-source.json). Existing GATK Apache-2.0/HTSJDK MIT notices retained. Code and ordinary synthetic fixtures independently authored; no upstream implementation, biological data or new dependencies redistributed. Both pending BAM/joint integrations and other repositories unchanged.
