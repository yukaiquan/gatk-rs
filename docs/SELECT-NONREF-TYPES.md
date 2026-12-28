# SelectVariants: ignore NON_REF only in type selection

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Baseline: private main `26c2ca2`; original GATK 4.7.0.0. This extends the existing formal SelectVariants command, not a caller example.

```sh
./scripts/cargo-local build --locked
./target/debug/gatk-rust SelectVariants -V input.vcf -O snps.vcf \
  -select-type SNP --ignore-non-ref-in-types true \
  -OVI false --add-output-vcf-command-line false
```

Before this change, Rust rejected the original option. With default false, both implementations classify `A -> C,<NON_REF>` as MIXED. With true, type selection sees SNP and retains the entire original record, including both ALT alleles, GT and AC/AN/AF. This is not sample subsetting or allele removal; statistics are not recomputed. Bare boolean syntax is also supported.

The original type predicate skips both `<NON_REF>` and `<*>`. If no other ALT remains, the selection type is NO_VARIATION. Literal `*` is not the same as `<*>`: for a one-base REF it still contributes SNP type, matching pinned HTSJDK. Other symbolic alleles remain symbolic. ALT order does not change this classification.

Allele-count restrictions and indel-size filters continue to inspect the original allele set. For example, `C,<NON_REF>` is not BIALLELIC, and `--max-indel-size 0` can reject it even when the type-only predicate selects SNP. Type inclusion/exclusion, empty final type-set behavior and FILTER selection retain existing semantics. Default false is unchanged.

## Reproducible verification

```sh
python3 scripts/select_nonref_types_audit.py --out tests/work/nonref-fresh
# Or rerun Rust against a previously recorded original result, checking input/JAR hashes:
python3 scripts/select_nonref_types_audit.py \
  --reuse tests/work/nonref-fresh --out tests/work/nonref-repeat
```

All fixtures are newly authored ordinary synthetic VCFs. No biological datasets are used. Two input shapes (sites-only and two sorted samples), 15 allele shapes and 16 profiles produce 32 real original CLI runs and 64 exact complete-data-row comparisons (Rust plain and BGZF output). Both ALT orders, pure placeholders, SNP/MNP/indel/mixed/symbolic/no-variation types, false/bare flags, restrictions, FILTER and original indel bounds are covered. INFO AC/AN/AF and genotype columns are compared as part of the complete rows. Rust execution uses an empty PATH: Java is only an independent oracle.

[Recorded results](select-nonref-types-results.json): all 64 comparisons and nine failure guards pass. Invalid/duplicate booleans, unsupported sample rewriting, late malformed input, path alias and stale sidecar failures preserve existing files and create no partial output or temporary file. Existing destination replacement on successful selection remains the established formal-tool behavior. Rust headers are preserved exactly; header equality with original's regenerated metadata is not claimed.

Existing regressions: 36 indel-size CLI comparisons, 12 associated guards, 20 SelectVariants safety cases; 487 Rust tests pass, six ignored; strict Clippy and fmt pass. No caller, paired-writing, two-site joint, dependency or other-repository changes.

## Limits and provenance

The existing bounded local VCF contract remains: sorted ASCII sample columns, explicit index/provenance disabling, output size limit, supported plain/indexed BGZF input. No new sample subsetting, genotype rewriting, JEXL, breakend handling or output-index creation. This option is type selection, not a general gVCF transformation or compatibility claim for all GATK tools.

Behavior checked using the pinned JAR SHA256 `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`: SelectVariants.makeVariantFilter, VariantTypesVariantFilter.test, HTSJDK VariantContext.determinePolymorphicType(boolean), and SimpleAllele.isNonRefAllele. Original GATK Apache-2.0 and HTSJDK MIT notices already retained; see [SelectVariants source provenance](select-variants-source.json) and [quality getter provenance](quality-field-source.json) for VariantContext. Implementation and fixtures independently authored; no new dependency or redistributed upstream implementation.
