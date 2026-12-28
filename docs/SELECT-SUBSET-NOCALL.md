# SelectVariants: filtered GT to no-call

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Current update: [FT/no-call/ALT-removal combinations](SELECT-SUBSET-COMBINATIONS.md) supersede the earlier one-ALT, FT-combination and missing-GT removal restrictions below. Historical evidence is retained.

Baseline private main `56a54df`. The formal `SelectVariants` command supports `--set-filtered-gt-to-nocall [true|false]` in the existing proper-sample-subset path. Default false preserves previous behavior. This increment concerns existing VCF records only; pending BAM/joint integrations are unchanged.

```sh
./scripts/cargo-local build --locked --bin gatk-rust
./target/debug/gatk-rust SelectVariants -V input.vcf -O selected.vcf \
  -sn A -sn B --set-filtered-gt-to-nocall \
  -OVI false --add-output-vcf-command-line false
```

## Verified behavior

* Filtered GT becomes `./.` or `.|.` according to its original separator. FT, AD, DP, GQ and PL remain under the existing writer rules (including GQ capped at 99 and unchanged PL). PASS, dot or absent FT does not trigger conversion. Filter identifiers remain sorted.
* Filtered samples contribute neither called alleles nor INFO depth. Unfiltered no-call samples can still contribute DP. Missing eligible depth preserves input INFO/DP; a measured zero replaces it with zero. Original-count options retain the input AC/AF/AN/DP values.
* When a selected filtered GT with at least one called allele actually changes and no called alleles remain, AC/AF/AN disappear. If selected samples were already completely no-call and nothing changes, zero AC/AF/AN remain. The oracle distinguishes these branches; merely setting the flag is insufficient. An empty INFO is written as `.`.
* FORMAT/FT is omitted if no selected sample has a filter; otherwise unfiltered selected samples encode PASS. Existing header repair (FT Number=1 to Number=.) and preserved standard FT declarations are unchanged.

## Boundaries and output

Requires plain VCF, a proper subset of 2–128 input samples, explicit diploid GT, one distinct A/C/G/T ALT and the existing known INFO/FORMAT schema. The original 64 MiB resource bound remains. True plus unused-ALT removal is explicitly rejected, as are multiallelic records, star/symbolic/indel/no-ALT records and unknown schema. Sites-only and nonvariant-exclusion combinations remain unsupported. False retains the previous one/two-ALT and removal contracts. No promise of full SelectVariants compatibility.

Every sample and later row is validated, including unselected malformed genotypes and rows excluded by site filters. On failure the command leaves no new output or temporary file and preserves existing output. Successful publication retains the established atomic replacement behavior; it is not a no-overwrite command.

## Evidence and reproduction

```sh
python3 scripts/select_subset_nocall_audit.py --out tests/work/nocall-new
```

Pinned original GATK 4.7.0.0 JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. The harness uses ordinary synthetic VCF only. It executes the actual Rust CLI with empty PATH (no Java/Python fallback), and independently runs the original CLI. It compares the complete metadata multiset, exact column header and every complete data row. Metadata order is normalized; values and row order are not. Original command provenance and output indexes are explicitly disabled in both commands.

32 comparisons / 384 data rows match. Cases include phased and partial GT, already no-call, all selected filtered, absent INFO, absent/zero DP, mixed FORMAT fields, FT declarations, reversed input/sample selection order, original counts and explicit false. 34 rejection/output-protection checks pass. Two original-only star/no-ALT diagnostics are recorded separately and are **not** enabled Rust compatibility. [Machine-readable results](select-subset-nocall-results.json).

Regression: prior removal (30 comparisons/22 guards), FT (27/26), retained multiallelic (24/38 plus original-only diagnostics), cohort (17/20), FORMAT (26/36), GT/DP (43/37), non-reference type (64/9), indel size (36/12), synthetic sample edges (13), and selection safety (20). Rust all-target tests: 487 passed, 6 ignored; strict Clippy and fmt checks passed. No new dependency or license change; behavior attributed to GATK/HTSJDK under existing notices.
