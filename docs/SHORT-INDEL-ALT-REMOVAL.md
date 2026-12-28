# Short-indel unused ALT removal

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

The existing SelectVariants projection logic now accepts unused-ALT removal for its bounded biallelic anchored 1–20-base final-VCF insertions/deletions. No new genotyping or normalization algorithm is introduced. RustVcfWorkflow exposes the same operation through explicit `--remove-unused-alternates true|false`, omitted by default.

```sh
gatk-rust SelectVariants -V final.vcf.gz -O subset.vcf \
  -sn A -sn C --remove-unused-alternates true \
  --set-filtered-gt-to-nocall true \
  -OVI false --add-output-vcf-command-line false

gatk-rust RustVcfWorkflow -V final.vcf.gz -O new-results \
  --sample A --sample C --reference ref.fa \
  --genotype-filter-expression 'GQ < 35' --genotype-filter-name LowGQ \
  --set-filtered-gt-to-nocall true --remove-unused-alternates true --show-filtered
```

The second command retains mandatory allele/count/optional-reference validation. It may fail if filtering leaves a retained ALT unsupported; removal is not a workaround for that validation. Workflow no-call still requires explicit genotype filters; existing FT/no-call combinations without generating filters remain available through independent SelectVariants. The destination directory must not exist.

## Measured order and fields

Original GATK 4.7.0.0 uses **selected original GT**, including filtered and partially missing GT, to determine used ALT before filtered GT is converted to no-call. Thus filtered `0/1` or `./1` retains ALT even when its output GT becomes `./.`. Filtering does not imply automatic removal. Original count/depth rules continue to exclude filtered genotype contributions where applicable.

When no selected GT uses ALT, output ALT is `.`. POS and the entire REF string remain unchanged: a deletion that becomes REF-only still covers its original REF span. AD projects to one reference value; PL projects and normalizes to a single zero; GQ is retained in this REF-only branch. Phase/missing GT are retained except for explicit filtered conversion. AC/AF are absent on REF-only output; AN and DP follow the original subset/conversion behavior, including an absent AN after actual conversion removes all valid calls. `--keep-original-ac` and `--keep-original-dp` preserve the measured projected original annotations. No values are guessed from PL or AD.

Interval selection acts on input record overlap. A request inside a deletion can therefore return a REF-only record whose POS precedes the requested interval. Native TBI and original reader/validator checks cover that span; this is the existing full-scan interval selection contract, not a random-access performance claim or complete stale-index audit.

## Verified contract and evidence

The unchanged shape bound is one concrete ALT, uppercase A/C/G/T, common first-base anchor, exactly one allele length one and 1–20 added/deleted bases. Existing proper-subset/sample, diploidy, GT/AD/DP/FT/GQ/PL and INFO schema restrictions remain. Multiallelic indels, complex replacements, symbolic/star alleles and longer indels remain rejected. Existing one/two-ALT SNP behavior is unchanged. This capability processes final VCF; it does not detect indels from BAM or enable pending joint-calling integrations.

```sh
cargo build --locked
python3 scripts/indel_trim_audit.py --out tests/work/indel-trim-new
```

[Acceptance](short-indel-trim-results.json) records ten complete ordered VCF comparisons (plain/BGZF × default, trim, FT/no-call, original counts and deletion-internal interval). Eight wholly synthetic SNP/indel records cover retained ALT, reference-only, phase, partial/no-call, filtered carriers and 20-base boundaries. Six complete native VCF/TSV workflows include REF validation, actual new GQ filtering followed by no-call, and deletion-internal selection. Original ValidateVariants independently reads every Rust VCF/TBI. Fifteen guards and three concurrent publishers test late unsupported shapes, validation failure, malformed/duplicate workflow options, existing outputs and complete publication. No Java/Python runtime fallback is used; Rust commands run with empty PATH.

[Regression](short-indel-trim-regression.json) records the previous SNP combinations and short-indel FT/array/compressed workflow plus all Rust targets and static checks. Earlier indel-removal rejection fixtures are updated to test still-unsupported overlong indels. Historical milestone rejection descriptions are superseded only for this verified shape; no other limits are relaxed.

No dependencies, copied upstream code or real biological test data were added. Existing source and license attribution remains. Ordinary failures clean staging; the existing Linux no-replace publication and crash-durability caveats are unchanged.
