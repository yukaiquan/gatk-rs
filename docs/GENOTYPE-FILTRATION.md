# Bounded genotype filtering to FT

> Working record. The limits below on alleles, ploidy, fields, samples, expressions, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [short-indel FT/no-call support](SHORT-INDEL-GENOTYPES.md) extends the bounded genotype path and native workflow. Historical SNP-only genotype restrictions below are superseded for that exact scope; indel unused-ALT removal remains rejected.

Update: [AD/PL payloads and native workflow](GENOTYPE-ARRAYS-WORKFLOW.md) are now supported in the bounded biallelic scope. The original milestone below describes the earlier four-field restriction.

VariantFiltration now supports an independent genotype-filter path, followed by the already implemented SelectVariants FT/no-call handling:

```sh
gatk-rust VariantFiltration -V input.vcf -O genotype-filtered.vcf \
  --genotype-filter-expression 'DP < 10' --genotype-filter-name LowDP \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name LowGQ \
  -OVI false --add-output-vcf-command-line false

gatk-rust SelectVariants -V genotype-filtered.vcf -O subset.vcf \
  -sn A -sn C --set-filtered-gt-to-nocall true \
  -OVI false --add-output-vcf-command-line false
```

The filtration command alone marks genotypes with FT; it does not change their GT or recompute site AC/AN/AF/DP. The subsequent subset/no-call command performs its own verified transformation and count updates. Without the no-call flag, selected filtered GT remains present and the existing filtered-genotype statistics semantics apply. This is a separate CLI chain; RustVcfWorkflow has not gained genotype-filter options in this batch.

## Verified contract

- One-ALT A/C/G/T SNPs, 1–128 sorted ASCII sample names, local plain or supported BGZF input. Genotype fields are limited to declared GT/DP/GQ/FT. AD/PL and other FORMAT fields are explicitly rejected in this new path, not discarded.
- GT is diploid using 0/1/missing allele indices; phase and partial missing calls are retained. A single `.` is supported by filtration, but the existing SelectVariants subset path requires explicit diploid missing GT (`./.`). No input is rewritten to disguise that distinction.
- DP/GQ accept `<`, `<=`, `>` or `>=` against nonnegative integer literals; `isHet == 1` is the supported GT predicate. Tokens require whitespace. General JEXL, string GT comparisons, compound boolean conditions and other genotype predicates are rejected. Up to 128 unique named genotype filters can be combined; site and genotype names must not collide.
- DP is a nonnegative i32; GQ is restricted to 0–99. Negative sentinels, nonnumeric values and higher GQ are rejected rather than approximating normalization/capping. Missing numeric fields use `.` or omitted trailing values.
- Existing FT tags are retained and unioned with matching names, with lexical tag order. Fully no-call genotypes skip new filters but preserve existing FT. Partially missing genotypes can receive numeric filters; `isHet` requires two different called alleles.
- Missing genotype DP falls back to declared scalar Integer INFO/DP when present; otherwise the shared `--missing-values-evaluate-as-failing` policy applies. Missing GQ evaluates as -1, so `GQ < 20` matches called genotypes even with the default missing policy. INFO/DP flags, dots, duplicate values or unsupported schema fail explicitly.
- `--invert-genotype-filter-expression true|false` negates genotype matches; the missing-value policy also participates. `--invalidate-previous-filters` clears site FILTER only, leaving genotype FT intact. The existing site inversion is independent. Standalone genotype inversion requires an explicit boolean and at least one genotype expression.

Original FORMAT rendering is matched in this scope: GT first, other present fields ordered DP/FT/GQ, FT omitted from a record if no genotype is filtered, missing trailing values trimmed, and the standard FT header uses Number=., Type=String. Site FILTER retains the existing PASS versus unfiltered-dot behavior. Filtration output can replace an existing VCF only after a fully successful run; malformed late input preserves prior output. This is the existing standalone publisher contract, not the workflow's no-replace directory contract.

## Evidence and limitations

[Original comparisons](genotype-filter-results.json) use hash-pinned GATK 4.7.0.0 and wholly synthetic samples. Twenty complete ordered VCF comparisons cover plain/BGZF, DP/GQ/isHet, multiple expressions, missing/inverted policies, site clearing and combined site/genotype filtering. Additional low/high INFO/DP examples distinguish fallback from ignoring missing sample depth. Two complete filtration → subset → table chains compare VCF and TSV exactly, with and without no-call conversion. Eighteen unsupported-input/old-output guards pass.

[Regression](genotype-filter-regression.json) covers the unchanged scalar-site path, existing safety cases, all Rust targets and Clippy/fmt. Runtime Rust calls have an empty PATH; Java/Python are audit dependencies only. No general JEXL, arbitrary VCF schema or full genotype-filter compatibility is claimed. Old site-only behavior remains unchanged, including its own threshold syntax; no-filter invocation still requires an explicit filter pair.

```sh
cargo build --locked
python3 scripts/genotype_filter_audit.py --out tests/work/genotype-filter-new
```

No dependencies or copied upstream implementations were added. Existing source/license attribution remains; no pending BAM/joint integration or other project was modified.
