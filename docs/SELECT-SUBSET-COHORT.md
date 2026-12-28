# SelectVariants sample subsets through 128 input samples

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current allele extension: [retained two-ALT SNPs](SELECT-SUBSET-MULTIALLELIC.md) supersedes the historical biallelic-only bound below; no unused-ALT removal is enabled.

Baseline private main `f164327`. The formal `-sn` path now admits 2–128 input samples and selects 1–127 of them, always a proper subset. The 128-sample bound limits per-record decoding work; the existing 64 MiB selected-output limit remains. This is a bounded implementation, not an arbitrary-cohort claim.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V cohort.vcf -O selected.vcf \
  -sn sample20 -sn sample03 --keep-original-ac --keep-original-dp \
  -OVI false --add-output-vcf-command-line false
```

Both input sample-column order and argument order can vary. Selected columns are emitted in lexicographic sample-name order, as in the original for the supported ASCII names. Each output genotype remains attached to its actual input sample. Duplicate/unknown names in the input/request contract still fail as documented: duplicate input names and absent requested names reject. Repeated requests identify a set. Omitting `-sn` keeps the old unchanged-column path and its sorted-header requirement.

## Counts, formatting and unchanged bounds

AC/AN/AF and DP retain the verified subset semantics, including partial no-calls, no selected DP fallback, and original-count flags. AD/GQ/PL are decoded and re-encoded using the established rules, not used to guess GT or substitute depth.

The small-cohort AF formatter was insufficient for larger AN. This change reuses the existing pinned-writer-compatible numerical helper without modifying caller logic. Original AF `1/16` writes `0.063`, not Rust's default ties-to-even `0.062`; AF below 0.01 uses scientific notation, e.g. `1/254` writes `3.937e-03`. At the supported limit all nonzero AF values are at least 1/254. Every possible integer AC/AN pair for AN=0–254 was exercised through the actual SelectVariants command, not just a formatting unit test.

Plain VCF, diploid biallelic A/C/G/T SNPs, GT/AD/DP/GQ/PL and AC/AF/AN/DP-only INFO remain required. Names remain unique ASCII alphanumeric/underscore/hyphen. Selecting all samples, more than128 input samples, multiallelic/symbolic/indel records, unknown fields, alternate removal and compressed subset I/O still reject. Nonnegative signed-32-bit depth and checked depth sums remain; overflow is not allowed to wrap. Other field/header contracts in [sample subsetting](SELECT-SAMPLE-SUBSET.md) and [FORMAT encoding](SELECT-SUBSET-FORMAT.md) remain except their historical small-sample/sorted-input limits.

All samples/rows are checked before filters. Failure leaves existing outputs intact and produces no partial output or temp file. Successful output replacement is unchanged. Both pending caller integrations and other repositories are untouched; no new dependencies.

## Actual original CLI validation

```sh
python3 scripts/select_subset_cohort_audit.py --out tests/work/cohort-fresh
python3 scripts/select_subset_cohort_audit.py \
  --reuse tests/work/cohort-fresh --out tests/work/cohort-repeat
```

[Evidence](select-subset-cohort-results.json): 17 original GATK4.7.0.0 comparisons, 32,832 complete data rows, exact sample headers and complete metadata lines compared ignoring metadata order only. The report stores input/output hashes and first differences rather than embedding tens of megabytes; the harness generates all inputs and retains the original/Rust files. Reuse verifies original-file and input hashes.

* 4,5,9,16,64,128 samples, ascending and reversed input/request orders.
* Independent crossed input/parameter orders at128, plus sparse five-sample and single-sample selections from128.
* The cohort fixture uses12 records with sparse/missing fields, phased/partial/full no-call genotypes, AD/DP/GQ/PL, differing contributors, zero depth, absent depth and original annotations.
* One128-input,127-selected VCF enumerates all32,640 pairs `0<=AC<=AN<=254` with explicit diploid/partial/missing genotypes. Every full output row is compared with the original, including AF rounding and threshold boundaries.
* 20 fresh/existing-output guards:129-sample budget, all-selected request, duplicate/unknown sample, late multiallelic/unknown FORMAT, unselected malformed PL (also hidden behind a filter), selected depth overflow, and unchanged refusal of unsorted input without `-sn`.

All materials are ordinary, newly authored synthetic VCFs; no biological datasets. Rust runs with empty PATH, original Java only as an independent oracle. Original unmodified JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. [Source provenance](select-variants-source.json); HTSJDK VCFEncoder.formatVCFDouble semantics inspected in that pinned artifact. Existing GATK Apache-2.0 and HTSJDK MIT notices retained.

Regression:26 FORMAT comparisons/36 guards,43 GT/DP comparisons/37 guards,13 synthetic sample edges,20 selection safety cases,64 NON_REF comparisons/9 guards,36 indel-size comparisons/12 guards,487 Rust tests passed (six ignored), strict Clippy/fmt passed.
