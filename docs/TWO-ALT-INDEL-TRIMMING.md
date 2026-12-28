# Bounded two-ALT indel trimming

> Working record. The limits below on alleles, ploidy, fields, samples, combined options and file size no longer hold for `SelectVariants` and `VariantFiltration`: [JOINT-VCF-FILTERING.md](JOINT-VCF-FILTERING.md) has the current ones.

Update: [bounded stable coordinate reordering](TRIM-COORDINATE-ORDER.md) closes the crossing-record refusal described historically below. Input/dictionary order and resource bounds remain explicit.

SelectVariants and the existing `RustVcfWorkflow --remove-unused-alternates true` now support trimming within the previously verified two-ALT short-indel shape. The default remains to preserve all ALT and original allele coordinates. This is final-VCF processing, not BAM indel calling or gVCF/joint integration.

```sh
gatk-rust RustVcfWorkflow -V final.vcf.gz -O new-results \
  --sample A --sample C --reference ref.fa \
  --remove-unused-alternates true --show-filtered
```

Use standalone SelectVariants for existing FT/no-call composition or original-count options. Genotype VariantFiltration still rejects two-ALT records, including the workflow genotype-filter stage. The new operation does not broaden that contract.

## Measured order

1. Select used ALT from original selected GT, including filtered and partial GT, before optional filtered-to-no-call conversion.
2. Reuse the verified allele-index mapping for GT/AD/PL, likelihood normalization, GQ and count/depth annotations.
3. For a two-ALT indel input with trimming requested and at least one retained ALT, remove common **suffix** bases first and common **prefix** bases second, keeping at least one base in every allele. Increment POS by the removed prefix length. This also runs when both ALT remain.
4. REF-only output preserves its original REF and POS/span. No cross-record merging or left alignment in repetitive reference sequence is performed.

Examples measured from the pinned original: `AC → A,AT` retaining the second ALT becomes `C → T` one base later; `AGT → A,ACT` becomes `G → C` one base later (suffix before prefix); `AAA → A,AAAA` retaining the second ALT becomes `A → AA` at the original POS. Keeping both `AC → ACT,ACG` changes it to `C → CT,CG` one base later without changing genotype indices or PL cardinality. Partial/no-call, FT, PL, AD, GQ and original-count cases are compared as full ordered VCF output.

## Coordinates, intervals and publication

Interval selection still uses the input record's overlap before allele trimming. A request for an anchor base can therefore emit a SNP one base outside the requested interval. Do not re-filter transformed output coordinates: that would differ from the original. Tests include the first record, contig-end transformation to position 500, and requests at both original and transformed coordinates.

Adjacent records may end up at equal positions; both records are retained, indexed and read independently. If coordinate movement would put a selected record before the preceding emitted record on the same contig, Rust explicitly rejects the whole operation. It does not silently sort or merge records. This is a deliberate stricter boundary: the original successfully emits the crossing example in sorted order (positions 2 then 4), while this bounded Rust path refuses it rather than implementing an unverified buffering/reordering policy. The report retains that original output and the Rust refusal. Existing non-shifting SNP/default behavior is unchanged. Standalone errors preserve previous output files, and workflow failures publish no directory.

The concrete one/two-ALT shape, 1–21-base allele bound, prefix-anchored indel/padded-single-SNP rule, diploidy, sample/FORMAT/INFO schema limits remain as documented in [default subsets](TWO-ALT-INDEL-SUBSETS.md). Complex/non-prefix changes, symbolic/star alleles, three ALT and larger alleles remain rejected. No arbitrary normalization support is claimed. Mandatory workflow validation remains enabled; a retained ALT without valid selected support can still fail ALLELES validation.

## Evidence

```sh
cargo build --locked
python3 scripts/two_alt_trim_audit.py --out tests/work/two-alt-trim-new
```

[Acceptance](two-alt-trim-results.json): ten complete VCF comparisons (plain/BGZF × trim/no-call/original counts/original anchor/transformed coordinate), six complete native VCF/TSV comparisons with FASTA validation and original reading of Rust TBI, a complete adjacent-position tie/index-read case, an explicit order-crossing refusal with original evidence, eight failure checks and three concurrent native publishers. The fixture includes contig-end and REF-only cases; successful workflows omit the one filtered sole-ALT carrier while standalone comparisons retain it to measure true FT statistics. All inputs are wholly synthetic; actual Rust commands run with empty PATH.

[Regression](two-alt-trim-regression.json) records old ALT-retaining mixed-indel workflows, biallelic trimming and SNP combinations, all Rust tests and static checks. Prior rejection fixtures now exercise still-unsupported overlong/complex alleles; no boundary is removed merely to pass a negative test.

No dependency, copied upstream implementation or biological data was added. Existing licensing/source attribution remains. Pending BAM/gVCF/joint operations and other repositories were not modified. Linux no-replace publication and existing crash-durability limitations are unchanged.
