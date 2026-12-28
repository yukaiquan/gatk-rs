# Two-ALT short-indel final-VCF subsets

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [bounded two-ALT indel trimming](TWO-ALT-INDEL-TRIMMING.md) now supports the measured suffix/prefix/POS transformation. Historical trimming refusal below is superseded within that scope; genotype filtration remains unsupported.

SelectVariants now supports a bounded two-ALT final record containing at least one short indel, with **all ALT retained**. The existing RustVcfWorkflow composes this with native indexing, optional reference validation, optional scalar site filters and per-ALT TSV export. No new caller, gVCF producer or joint-genotyping functionality is enabled.

```sh
gatk-rust RustVcfWorkflow -V final.vcf.gz -O new-results \
  --sample A --sample C --reference ref.fa --show-filtered

# Independent subset, including pre-existing FT conversion if desired:
gatk-rust SelectVariants -V final.vcf.gz -O subset.vcf \
  -sn A -sn C --set-filtered-gt-to-nocall true \
  -OVI false --add-output-vcf-command-line false
```

A result directory must not exist. The workflow still requires a proper sample subset and validates all retained ALTs against the selected valid calls. Selecting away the only supporting carrier may therefore produce a standalone subset that subsequently fails workflow validation; this is not bypassed. Local plain/indexed BGZF inputs and existing reference sidecars/interval semantics apply.

## Exact admitted shape

- Exactly two distinct ALT, both different from REF; all three strings contain only uppercase A/C/G/T and have length 1–21.
- At least one ALT differs in length from REF. For each length-changing ALT, the shorter allele must be a prefix of the longer: a shared-anchor pure terminal insertion/deletion, at most 20 bases.
- An equal-length ALT may differ from REF at exactly one position (a SNP padded to the record's REF length). More than one substituted base, non-prefix length changes, symbolic/star/non-DNA alleles, three ALT and longer strings are rejected.
- Previously admitted SNPs and biallelic short indels remain unchanged. Examples include `A → AT,C`, `AC → A,AT`, `A → AT,AGG`, `ACG → A,AC` and `AC → A,ACT`.

The current sample/GT/FORMAT/INFO bounds remain: proper subset of 2–128 sorted samples, diploid GT, declared GT/AD/DP/FT/GQ/PL and AC/AN/AF/DP schemas. Per-record ALT order is preserved, along with its GT allele indices, three AD entries and six PL entries. Sample selection recomputes counts/depth using existing rules. Existing FT/no-call, phase, missing/partial GT and original-count options are original-verified. This default operation does not change allele indices or claim to implement trimming-related remapping.

## Deliberately unsupported combinations

`--remove-unused-alternates true` on a two-ALT indel record fails, including when that particular input would keep both alleles. A pinned original witness shows why biallelic projection alone is insufficient: `AC → A,AT` at position 51, selecting only the `0/2` sample, becomes `C → T` at position 52 after removing the deletion allele. REF/ALT normalization, POS and span must be updated together with GT/AD/PL. This milestone retains that explicit boundary rather than writing a superficially remapped but wrong record. Existing biallelic indel and two-ALT SNP trimming continue to work.

Genotype VariantFiltration is still single-ALT only. The workflow rejects genotype-filter options when it encounters this new two-ALT shape. Existing FT can be consumed by standalone selection; scalar **site** filtration is supported and tested in the workflow. No general multi-ALT, complex-indel normalization or new JEXL support is implied.

## Reproducible evidence

```sh
cargo build --locked
python3 scripts/mixed_indel_audit.py --out tests/work/two-alt-indel-new
```

[Acceptance](two-alt-indel-results.json) uses hash-pinned GATK 4.7.0.0 and entirely synthetic VCF/FASTA. Sixteen complete ordered header/data comparisons cover two ALT orders × plain/BGZF × two-sample subset/one-sample subset/FT-no-call/original counts. Eight actual workflows compare complete VCF and TSV, including deletion-internal interval overlap and site filtering. Original ValidateVariants reads each Rust VCF/TBI against the synthetic reference. Twenty-one guards check late unsupported shapes, old-file preservation, prohibited trimming/genotype filtration and a late REF mismatch; three concurrent publishers verify one complete winner. Rust executes with empty PATH; Java/Python are test dependencies only. The report includes the original coordinate-changing trimming witness, clearly separated from supported comparisons.

[Regression](two-alt-indel-regression.json) records existing short-indel trimming workflows, SNP combinations and all Rust/static checks. No upstream implementation or biological data was copied; no new dependencies were added. Existing source/license attribution remains. Pending BAM/gVCF/joint integrations and other repositories were not modified.
