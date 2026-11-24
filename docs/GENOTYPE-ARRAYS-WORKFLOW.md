# Genotype filtering with AD/PL and a native workflow

Update: [short-indel FT/no-call support](SHORT-INDEL-GENOTYPES.md) extends the bounded genotype path and native workflow. Historical SNP-only genotype restrictions below are superseded for that exact scope; indel unused-ALT removal remains rejected.

The bounded VariantFiltration genotype path now accepts standard **AD (Number=R, Integer)** and **PL (Number=G, Integer)** on its existing diploid biallelic SNP input. Arrays are data payloads, not new expression operands: the supported predicates remain DP/GQ integer comparisons and `isHet == 1`.

AD must contain two nonnegative i32 values; PL must contain three. A whole missing array (`.` or omitted trailing value) is supported. Partial missing elements, wrong cardinality, negative/overflow values and incorrect header types/numbers are rejected. Genotype filtering retains the values, including PL with a nonzero minimum; it does not normalize PL or infer GT/GQ from it. Per-record FORMAT fields are present when at least one sample has the value; columns are ordered GT/AD/DP/FT/GQ/PL with missing trailing values omitted. Existing GT/DP/GQ, sample, reference/ALT and resource bounds remain unchanged.

## Actual no-call semantics

The original and Rust complete-chain comparisons show that `SelectVariants --set-filtered-gt-to-nocall true` changes a filtered selected GT to `./.` **while retaining its AD, DP, FT, GQ and PL payloads**. Counts/depth annotations are then based on the subset's existing valid-genotype rules. They are not blindly copied from the input, and are not necessarily always present when no valid calls remain. No extra cleanup or PL normalization is invented. The [recorded VCF and TSV](genotype-arrays-results.json) preserve these edge cases, including partial calls, all-missing arrays and nonzero PL minima.

## One command

```sh
gatk-rust RustVcfWorkflow -V cohort.vcf.gz -O new-results \
  --sample A --sample C --interval chr1:1-100 \
  --genotype-filter-expression 'DP < 10' --genotype-filter-name LowDP \
  --genotype-filter-expression 'GQ < 20' --genotype-filter-name LowGQ \
  --set-filtered-gt-to-nocall true --show-filtered
```

The explicit sequence is now:

1. If genotype filter pairs are supplied, filter the **full input** into a staged BGZF VCF and create its TBI.
2. Select requested samples/intervals, optionally converting filtered GT to no-call.
3. Apply optional existing **site** hard filters to the selected records.
4. Index, validate and export the final selected VCF.
5. Remove intermediate genotype VCF/index and publish the complete result directory exclusively.

Genotype filtration precedes sample selection; INFO/DP fallback therefore sees the original input's site depth, while a later site filter sees the selected depth. This is intentional and is not equivalent to swapping stages. All input records must satisfy the bounded genotype path, including records outside the requested interval. Genotype filtering on unsupported records is not silently skipped.

The new workflow options are repeatable `--genotype-filter-expression` / `--genotype-filter-name` and explicit `--set-filtered-gt-to-nocall true|false`. No-call requires genotype filters in this entry. Genotype inversion and missing-value-policy switches remain available only through standalone VariantFiltration; the existing workflow site-policy flags continue to affect only the later site stage. Unknown options/array expressions are refused. Without the new arguments the previous workflows and outputs remain unchanged.

Published products are still `selected.vcf.gz`, its TBI, `alleles.tsv` and `run.txt`. AD is available in the existing per-ALT table output; PL and all other retained values remain in the final VCF. Use the independent table command with `-GF PL -GF FT` to export them explicitly. No Python or Java is called at runtime.

## Validation and protection

The existing validation stage remains enabled. If no-call conversion removes all supporting ALT genotypes and ALLELES validation fails, the workflow fails without publishing; it does not disable validation to manufacture a successful result. For success fixtures, a separate called ALT carrier remains. The same destination directory must not exist; ordinary failures clean staging, and concurrent writers cannot overwrite each other. Linux/atomic-visibility versus crash-durability limitations are unchanged.

[Acceptance](genotype-arrays-results.json) compares 12 complete filtration VCFs, two complete FT/subset/table chains and four native workflows to pinned GATK 4.7.0.0. It covers plain/BGZF, retained/missing arrays, boundary GT/qualities, input sample selection order, no-call false/true, and optional later site filtration. The audit records malformed-array and workflow errors, pre-existing-file/directory preservation, validation failure and concurrent publishers. [Regression](genotype-arrays-regression.json) includes the prior scalar-only genotype, unfiltered workflow and site-filter workflow suites, as well as all Rust targets and static checks.

```sh
cargo build --locked
python3 scripts/genotype_arrays_audit.py --out tests/work/genotype-arrays-new
```

All fixtures are wholly synthetic. This adds no AD/PL JEXL, multiallelic or indel genotype filtering, arbitrary FORMAT support or BAM/joint calling capability. No pending integrations or other repositories changed; no new dependency or copied upstream implementation was added.
