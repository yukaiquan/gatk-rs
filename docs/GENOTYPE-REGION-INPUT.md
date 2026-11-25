# Indexed-reference Genotype: bounded region-extracted merged input

The explicit experimental `GenotypeGVCFs --rust-indexed-reference true` path
now accepts the frozen original merged output described in
[the region audit](CORE-REGION-INPUT.md), without removing its metadata or
rewriting its records. Default reference parsing and Combine remain unchanged.

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-indexed-reference true \
 -R reference.fa -V merged.g.vcf -O NEW.vcf \
 --create-output-variant-index false
```

This is deliberately a narrow profile, not general bcftools provenance admission:
original merged producer, two samples, one heterozygous SNP, and exactly five
contiguous rows (outer reference, inner reference, SNP, inner reference, outer
reference). Both outer blocks contain `./.` for the SNP contributor and positive,
nonflat evidence for the other sample. Missing remains absent; it is never decoded
as DP0 or inferred from a neighbor. Other reference evidence must have positive
MIN_DP and GQ. Both samples must have the existing validated evidence at the SNP;
explicit zero depth in this new profile is refused. Existing zero-depth profiles
and their tests are unchanged.

Extra metadata is accepted only as a complete set: exact standard PASS declaration,
`##bcftools_viewVersion=1.21 (pysam)+htslib-1.21` or the measured standalone
`##bcftools_viewVersion=1.21+htslib-1.21`, and one `view [--threads N] -r
CONTIG:START-END -Ov -o PATH.gvcf PATH.g.vcf.gz; Date=...` declaration. Optional N
is decimal 0..64. Paths use only ASCII alphanumerics and `/_.-`, and cannot start
with `-`; whitespace, quoting and shell/URL metacharacters are refused. See
[standalone acceptance](STANDALONE-REGION-INPUT.md) for actual argv and evidence. Date has the observed 24-byte ASCII non-control shape;
it is not authenticated. The command is parsed as metadata, never executed. Other
versions, commands, extra declarations, duplicate/incomplete metadata or multiple
regions are refused. Existing GATK provenance/schema validation remains mandatory.
The two inner blocks must overlap the declared extraction boundaries; outer
blocks lie outside them, and the SNP lies inside. Every row REF is fetched at its
actual absolute coordinate after the existing full reference/FAI/dictionary audit.
Metadata describes a contract; it does not cryptographically prove producer identity.

[Actual results](genotype-region-results.json): two frozen original input orders
produce exactly the complete original final data row. Seventeen negative/output
checks cover existing outputs, unchanged default rejection, unexpected schema,
PASS/version/command errors, multiple/wrong regions, missing SNP/internal evidence,
wrong absent sample, explicit outer DP0, flat evidence and a bad trailing record.
All failures leave no new output. Inputs and frozen oracle are hashed; no new
original run, region extraction, caller or BAM is used. Diagnostic negatives are
separate temporary text copies, not altered success inputs. Output header equality
is not claimed; Rust retains its own producer attribution.

```sh
cargo build --locked --bin gatkrs
python3 scripts/genotype_region_audit.py --out tests/work/NEW-genotype-region
```

Old Genotype CLI: 16 complete-row comparisons and 30 protection checks pass.
Old indexed reference diagnostics: three complete-row comparisons and nine guards
pass. Combine's unequal producer coverage and default FASTA description restrictions
remain; this is not a newly connected extraction-to-Rust-Combine workflow. No
new cohort, multi-site, paired-read or caller capability is enabled. Existing
licenses and source attribution remain unchanged.
