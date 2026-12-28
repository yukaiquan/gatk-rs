# VariantFiltration scalar policy batch

> Working record. The limits below on alleles, ploidy, fields, samples, expressions, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: the later [FILTER enumeration correction](FILTER-ENUMERATION.md) resolves the tested table tag-order differences. Historical evidence below remains unchanged.

The independent Rust CLI now supports three site-filter policy switches in combination with its existing numeric hard filters:

```sh
gatk-rust VariantFiltration -V input.vcf.gz -O filtered.vcf.gz \
  --filter-expression 'QD < 2.0' --filter-name lowQD \
  --filter-expression 'FS > 60.0' --filter-name highFS \
  --invalidate-previous-filters true \
  --missing-values-evaluate-as-failing true \
  -OVI false --add-output-vcf-command-line false
```

All three switches default to false and accept bare presence or an explicit lowercase `true`/`false`:

- `--invalidate-previous-filters`: clears old record FILTER tags, while retaining their header declarations. In pinned GATK 4.7.0.0, a record with no newly matching filter then receives `.` (not `PASS`). Without this switch, old tags are unioned with new tags, and an empty union receives `PASS` even if the input was `.`.
- `--missing-values-evaluate-as-failing`: an absent INFO attribute makes that scalar expression true. An explicit `QD=.` is not an absent attribute; it remains an error. This flag does not repair malformed, array-valued or nonfinite annotations. Missing QUAL follows the existing QUAL getter semantics, not the INFO missing-value rule.
- `--invert-filter-expression`: negates each expression result after applying the missing-value policy. Thus missing-fails plus inversion does not add a tag for that missing attribute. New FILTER descriptions are prefixed with `Inverse of: ` exactly as in the original.

Repeated expressions are evaluated independently and paired with names by order. Multiple matching tags are sorted/deduplicated. Duplicate policy options remain rejected. A minimum of one filter pair is required; clear-only mode is not enabled.

## Scope and output contract

Only QUAL/QD/FS/SOR/MQ/MQRankSum/ReadPosRankSum/DP with spaced `<`, `<=`, `>` or `>=` and a finite decimal threshold are supported. INFO schema must be scalar numeric. General JEXL, boolean compound expressions, integer-literal coercion, genotype filters and masks are not implemented. Existing limits (128 filters, 64 MiB staged output), sorted sample columns, supported local VCF/BGZF input and other parser guards remain unchanged. No broad JEXL claim is made.

The independent VariantFiltration command preserves its existing successful replacement contract: a valid run may replace an existing output VCF. Failures before publication preserve old output; index sidecars, aliases and malformed late records remain protected. This differs from RustVcfWorkflow's no-replace directory contract. Index creation remains separate:

```sh
gatk-rust IndexFeatureFile -I filtered.vcf.gz
gatk-rust ValidateVariants -V filtered.vcf.gz -Xtype REF -Xtype IDS
gatk-rust VariantsToTable -V filtered.vcf.gz -O filters.tsv \
  -F CHROM -F POS -F FILTER --show-filtered
```

The validation example excludes reference/known-site validation because those resources are not supplied; allele/count validation remains enabled. It does not certify all possible VCF annotations.

## Evidence

[Policy evidence](filtration-policy-results.json) uses wholly synthetic input and a hash-verified original GATK 4.7.0.0. Sixteen cases cover all eight switch combinations on plain and indexed BGZF, with present/missing annotations, boundary values, old FILTER tags, PASS and unfiltered records. Two more compare bare flags and defaults. Complete data lines and metadata definitions match (metadata ordering is compared as a multiset, not claimed byte-identical). The test also checks eleven late/error rejection and output-preservation cases. Unsupported dot/text/array/nonfinite inputs are not swallowed by the new flags.

The actual filter → index → allele/count validation → table chain runs separately in Rust and the original. Rust execution has an empty PATH. Final table FILTER values are compared as sets: multi-tag table ordering is an existing independent difference, so exact TSV bytes are not claimed. QUAL spelling and general INFO/header reordering remain existing differences outside this fixture's exact-record scope.

Reproduce after `cargo build --locked`:

```sh
python3 scripts/filtration_policy_audit.py --out tests/work/policy-new
```

The auditor requires Python and Java; the Rust commands do not. [Regression evidence](filtration-policy-regression.json) records full Rust and prior scalar safety checks. This batch adds no dependencies, uses existing Apache/source attribution, and leaves pending BAM/joint integrations and other projects unchanged.

## Subsequent workflow integration

The [optional native workflow stage](WORKFLOW-FILTERING.md) reuses these policies and now sorts VariantFiltration metadata using the verified shared rule. Historical policy evidence above compares definitions as a multiset; new workflow evidence compares complete ordered VCF. The table tag-order difference remains.
