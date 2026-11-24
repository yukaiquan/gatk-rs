# Practical VariantsToTable export

Ordinary `-F` and `-GF` fields, ordered columns, sorted sample names, missing data, FILTER handling and local plain/indexed-BGZF input were already supported. This increment adds the specific missing `-ASGF AD -SMA` behavior.

```sh
./scripts/cargo-local build --locked
# One row per input record: preserve complete AD arrays.
./target/debug/gatk-rust VariantsToTable -V selected.vcf.gz -O variants.tsv -F CHROM -F POS -F REF -F ALT -GF GT -GF AD -GF DP -GF GQ
# One row per ALT: export ref,that_ALT depth pairs.
./target/debug/gatk-rust VariantsToTable -V selected.vcf.gz -O alleles.tsv -F CHROM -F POS -F ALT -GF GT -GF DP -ASGF AD -SMA
```

For ALT `C,G` and AD `10,4,6`, the second command emits `10,4` on the C row and `10,6` on the G row. These are tab-delimited tables; the comma separates the two depths within one cell. GT still displays the original full genotype (for example C/G on both rows), not a projected biallelic genotype. This is export, not variant normalization or genotype rewriting.

`--asGenotypeFieldsToTake AD` and `--split-multi-allelic true` are equivalent long options. Site `-F` columns retain request order. Samples are sorted by name; each sample has ordinary `-GF` columns followed by requested ASGF AD columns, even when flags were interleaved. Repeated field requests remain repeated columns. Default excludes site-filtered rows; `--show-filtered` includes them. Missing AD becomes NA per emitted row; `--error-if-missing-data` fails. Zero ALT yields no split data rows. Ordinary `-GF AD -SMA` keeps its existing runtime list behavior and is not silently converted to allele-specific AD.

## Explicit boundaries

Only AD is supported for ASGF. It requires split-multi-allelic enabled and rejects moltenize combination. ASF and other ASGF fields remain unsupported. Decoded present AD must have exactly one reference depth plus one depth per ALT; malformed length is explicitly rejected even though some original cases repeat arrays instead. Missing/undecodable AD follows the existing genotype parser's missing-value behavior. This is not a complete FORMAT schema validator. Existing table input/field, breakend, index and 64 MiB output limits remain. Standard BGZF requires adjacent structurally valid TBI; traversal is sequential, and stale-index association is not certified. No ordinary gzip or Java runtime fallback.

Validation is buffered before opening output: invalid input, unsupported arguments and late failed records leave no new TSV and preserve an existing destination. Existing successful table commands overwrite their destination. Disk/write errors after opening can still leave partial output; this change does not claim atomic publication or alter that existing contract.

## Select → validate → export

Update: the subsequent [ordered workflow milestone](VCF-WORKFLOW.md) fixes the metadata-order difference described by this historical audit. See its full ordered-VCF evidence; the original audit below remains a record of the prior result.

```sh
./target/debug/gatk-rust SelectVariants -V cohort.vcf -O selected.vcf.gz -sn z -OVI false --add-output-vcf-command-line false
./target/debug/gatk-rust IndexFeatureFile -I selected.vcf.gz
./target/debug/gatk-rust ValidateVariants -V selected.vcf.gz -Xtype REF -Xtype IDS
./target/debug/gatk-rust VariantsToTable -V selected.vcf.gz -O selected.tsv -F CHROM -F POS -F ALT -GF GT -GF DP -ASGF AD -SMA
```

This recipe uses the existing bounded sample-subset contract and deliberately excludes reference/dbSNP validation. Supply the previously documented `-R` / `--dbsnp` options when those checks are needed. The audit runs both original and Rust chains from the same synthetic cohort: selected VCF data and metadata values agree, and the entire final TSV agrees byte-for-byte. SelectVariants preserves non-count header metadata order in Rust while original sorts it in this fixture; **full selected VCF byte equality is not claimed**. The header-order difference is recorded, not normalized away as an exact match.

## Reproducible validation

`python3 scripts/table_ad_audit.py --out tests/work/table-ad-fresh` asserts the pinned GATK 4.7.0.0 jar hash, generates only ordinary synthetic VCFs and invokes real CLIs. Rust commands use empty PATH; Java is only the independent oracle. `--reuse` checks input hashes and arguments before reusing captured oracle cases. [Evidence](table-ad-results.json): 20 comparisons include ordinary F/GF, AD splitting, order/repeats, phase/partial GT, missing values and errors, filter default/override, empty/no-ALT, sample reordering, aliases and BGZF. Successful complete TSV bytes and exits/stdout match; failure exits match but Rust deliberately leaves no table while original may leave a header/partial table. Ten guards verify new-output absence and old-output preservation on unsupported options, malformed/late AD length, missing required field and late GT errors.

[Regression](table-ad-regression.json) records existing ordinary/genotype/split table audits, output guards and Rust tests. No new dependency, real sample data or other project changes; NOTICE retains upstream license attribution. Pending BAM/joint integrations are untouched.
