# Final VCF short-indel workflow

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [two-ALT short-indel subsets](TWO-ALT-INDEL-SUBSETS.md) now support the documented default ALT-retaining shape. Trimming and genotype filtration of that shape remain rejected.

Update: [bounded short-indel unused-ALT removal](SHORT-INDEL-ALT-REMOVAL.md) is now verified, including FT/no-call and the native workflow. Earlier rejection descriptions below are historical for that operation.

Update: [short-indel FT/no-call support](SHORT-INDEL-GENOTYPES.md) extends the bounded genotype path and native workflow. Historical SNP-only genotype restrictions below are superseded for that exact scope; indel unused-ALT removal remains rejected.

SelectVariants sample subsetting now admits a bounded biallelic short insertion/deletion alongside the previously supported one/two-ALT SNP records. This extends processing of **existing final VCF files**, not indel discovery from BAM, gVCF production or joint genotyping.

## Scope

A supported indel has uppercase concrete A/C/G/T alleles, one ALT, a shared first-base anchor, exactly one allele of length one, and 1–20 inserted/deleted bases. Coordinates and alleles are retained verbatim: this does not left-normalize, re-anchor or merge variants. Complex substitutions, MNPs, multiallelic indels, symbolic/star alleles and longer indels are rejected. In particular a record mixing a SNP ALT with an insertion ALT is unsupported; a file mixing separate SNP and indel records is supported.

Existing proper-subset selection of 2–128 sorted samples, diploid GT/AD/DP/FT/GQ/PL and INFO AC/AN/AF/DP restrictions remain. Count/depth recomputation, missing and partially missing GT, phase, FT exclusion and original-count options reuse the existing implementation. The new differential includes no-call conversion retaining genotype payloads. Unused-ALT removal on an indel remains explicitly rejected, even if that particular request would leave its ALT present.

Genotype VariantFiltration remains SNP-only. The native workflow therefore rejects genotype-filter arguments on a file containing indels. Existing scalar **site** filtration can follow selection and is independently verified in this workflow. No-filter defaults are unchanged.

## Commands

```sh
cargo build --locked
# Input plain VCF or supported indexed BGZF VCF; result directory must not exist.
gatk-rust RustVcfWorkflow -V cohort.vcf.gz -O new-results \
  --sample A --sample C --reference ref.fa --show-filtered

# Optional bounded site filtering, after sample selection:
gatk-rust RustVcfWorkflow -V cohort.vcf.gz -O filtered-results \
  --sample A --sample C --reference ref.fa \
  --filter-expression 'QUAL < 40.0' --filter-name LowQual --show-filtered
```

FASTA needs the existing FAI/dictionary sidecars. Without a reference the workflow retains its previous explicit REF exclusion. Standard count/allele validation remains mandatory: an ALT unsupported by the selected valid calls may cause validation failure. No stage is skipped to manufacture success.

Repeated `--interval` selects overlapping records, including deletions starting before a requested interval. This is the existing indexed full-scan contract, not newly implemented random access or a stale-index certification. The result contains `selected.vcf.gz`, its native TBI, `alleles.tsv` and `run.txt`. The table's GT strings use the actual sequence alleles; AD exports reference/selected ALT pairs. No Java/Python runtime dependency is added. Publication retains the Linux no-replace directory contract and existing crash-durability limitations.

## Reproducible evidence

```sh
python3 scripts/indel_workflow_audit.py --out tests/work/short-indel-new
```

[Original evidence](short-indel-workflow-results.json) records six complete ordered VCF/TSV comparisons against hash-pinned GATK 4.7.0.0: plain/BGZF × whole input/overlapping intervals/optional site filter. Nine synthetic records cover SNP, one/three/twenty-base insertions and deletions, repeated bases, missing/partial/phased/filtered genotypes. The interval case includes internal deletion overlap and overlapping requests without duplicated records. Original ValidateVariants reads every Rust VCF/TBI with the synthetic FASTA. Two additional standalone subset comparisons cover no-call and original counts. Nineteen rejection/protection checks and three concurrent native publication races cover unsupported alleles, late errors, old outputs and mandatory REF validation failure. The initial [probe](short-indel-probe.json) identifies the previous sample-subset rejection.

[Regression](short-indel-regression.json) records existing SNP/FT/array combinations and Rust checks. Neither upstream code nor test data was copied; all fixtures and changes are independently authored. Existing licenses and attribution remain. No pending BAM/joint integrations or other repositories changed.
