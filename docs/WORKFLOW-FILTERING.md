# Optional hard filtering in RustVcfWorkflow

Update: [pinned FILTER enumeration](FILTER-ENUMERATION.md) now resolves all four TSV ordering differences below; all ten VCF and TSV comparisons match. The historical findings below describe the prior milestone.

The native extension can now compose existing Rust commands in this order:

**SelectVariants → optional VariantFiltration → IndexFeatureFile → ValidateVariants → VariantsToTable.**

```sh
gatk-rust RustVcfWorkflow -V cohort.vcf.gz -O new-results \
  --sample a --sample z --interval chr2:8-21 --interval chr1:9-30 \
  --filter-expression 'QUAL < 40.0' --filter-name lowQual \
  --filter-expression 'DP > 40.0' --filter-name highDepth \
  --invalidate-previous-filters true --show-filtered
```

Repeated `--filter-expression` and `--filter-name` enable the stage and map directly to the existing bounded filter implementation. Policies `--invalidate-previous-filters`, `--missing-values-evaluate-as-failing` and `--invert-filter-expression` require explicit `true`/`false` values in the workflow, plus at least one complete filter pair. Unlike the standalone command, bare policy switches are not accepted here. Unknown options, unpaired filters, collisions, duplicate policies and unsupported expressions fail without publishing a result directory.

Filtering acts **after** interval/sample selection. In particular INFO/DP is the selected-sample value computed by SelectVariants; this is not equivalent to filtering before selecting samples. Input support is the intersection of the stages: the workflow's bounded sample-subset schema has not expanded to arbitrary QD/FS/SOR annotations just because standalone VariantFiltration can filter those fields. The original synthetic end-to-end cases exercise QUAL and selected DP. Missing other declared/undeclared fields follow existing scalar policies, subject to upstream selection acceptance. No general JEXL or new biological calling capability is implied.

When filtering is enabled, `selected.vcf.gz` is the final **filtered** selected VCF. Its TBI, `alleles.tsv` and `run.txt` are published together; the intermediate plain selection is deleted inside staging. Filters annotate records rather than delete them. Unless `--show-filtered` is supplied, the table omits filtered records as before. Without filter arguments, the old code path and products remain unchanged; the Python orchestration entry is unchanged and has no new optional filter stage.

Linux exclusive directory publication, ordinary-failure staging cleanup and non-overwrite guarantees are unchanged. A failure after selection still removes the unpublished stage. Existing output directories win over new runs; simultaneous publishers cannot replace each other. Crash durability is not promised. No subprocesses or runtime Python/Java fallback were introduced.

## Ordering findings and limits

VariantFiltration now reuses the already original-verified metadata ordering routine: UTF-16 textual ordering, with contig dictionary order preserved. The new complete VCF comparisons include header order, record order, FILTER spelling, INFO and samples; they are not normalized before comparison. Standalone filtering also uses this header rule. General QUAL/INFO rewriting remains outside this change.

The table difference is separate: Rust's existing VariantsToTable uses lexically sorted unique tags. The pinned original's observed multi-tag order is not lexical. For example original emits `a,b,LowQ` where Rust emits `LowQ,a,b`; original `lowQD,highFS` differs from Rust `highFS,lowQD`. These values contain identical tags. This batch does **not** infer or emulate a universal original collection-order algorithm from those examples, nor change default table output. Thus complete TSV identity is only claimed for the cases explicitly marked exact. Multi-tag counterexamples remain recorded rather than hidden by sorting the evidence.

## Acceptance

[Results](workflow-filter-results.json) contain ten full original GATK 4.7.0.0 chain comparisons over plain/BGZF, retained/cleared tags, inverted expressions and table inclusion modes. All ten complete VCFs match. Six complete TSVs match; four expose only the documented FILTER-cell order difference, with exact non-FILTER cells and identical tag sets. The clear-old-tag, nonempty multi-tag table case is included, so equality is not based solely on empty tables. Eleven failure/protection cases and six actual concurrent publishers verify publication safety.

[Regression](workflow-filter-regression.json) records the previous non-filter workflow's 18 native/Python/original comparisons, 10 guards, eight races and optional REF/IDS case; the 18 standalone filter-policy comparisons and 11 guards; full Rust tests and static checks. All inputs are synthetic. Original Java is an audit oracle only; Rust process environment has an empty PATH.

```sh
cargo build --locked
python3 scripts/workflow_filter_audit.py --out tests/work/filtered-workflow-new
```

No changes to pending BAM/joint integrations, other repositories or dependency licenses.
