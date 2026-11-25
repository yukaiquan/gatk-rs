# Independent three-sample merged-file Genotype

```sh
gatkrs GenotypeGVCFs --rust-experimental true --rust-three-sample true \
 -R reference.fa -V merged.g.vcf -O NEW.vcf \
 --create-output-variant-index false
```

This explicit mode consumes **one complete merged file**, not the original three
single-sample files. After full validation it passes the unchanged merged text
to the already tested `native_three_joint` model. No re-merge, inference from
neighboring sample fields, Java fallback or producer-header rewrite occurs.

## Bounded contract

Exactly three distinct sorted sample columns, one contiguous short interval on
one simple-header ACGT reference <=4096 bases, exactly one SNP plus NON_REF, and
one or two heterozygous contributors with remaining reference-only evidence.
All samples require positive DP at the SNP; unknown/missing site evidence and
DP0 are not silently treated as reference. The existing positive-reference,
projection, AD/DP/SB, RAW_MQ/depth, confidence, QD and field budgets remain.
Missing reference AD stays `.` in the merged input. No new ploidy, allele-count,
low-confidence or extra-site behavior is enabled.

Only ordinary local `.g.vcf`/`.gvcf` to ordinary `.vcf` is admitted. This mode
rejects indexed-reference, CSI, compression and rust-pair combinations. Default
two-sample and region contracts remain unchanged. Per-file merged budget is
1 MiB, <=4096 records, <=65536 bytes per physical line; the old reference-text
budget remains 8192 bytes. The complete header and every reference/SNP record
are checked before inference and publication, including absolute REF, adjacent
record coordinates, reference block ends and complete sample cardinalities.
A missing first block alone does not prove an internal gap because no requested
interval is supplied; the validator checks continuity over the supplied extent.

The two producer forms are separate strict schemas: pinned original Combine
metadata with HaplotypeCaller/Combine declarations, and truthful native Rust
merge metadata with a caller provenance declaration for each of the three named
samples. Extra/ambiguous declarations are rejected. Metadata consistency is not
cryptographic authentication. Final headers retain Rust attribution; full header
byte equality with Java is not claimed.

## Actual saved-file validation

[Results](genotype-three-cli-results.json) cover original and Rust merged products
from the previous three-sample milestone. Two saved cases (one contributor and
two same-ALT contributors), six input permutations each, and both producer forms
yield **24 complete final-row matches** against frozen original results. Public
Rust merge hashes match the previous report; original merged records match its
frozen rows. Reference hashes and all consumed merged-file hashes are recorded.
The complete VCF rows verify GT/PL/AD alignment, AC/AN/AF, QUAL and all emitted
annotations, not just selected genotypes. Output columns stay A,B,C.

Sixty-seven guards cover old default rejection, overwrite, unexpected metadata,
producer/sample-name mismatch, unsorted header, missing DP/PL/sample, PL cardinality,
AD inconsistency, typed input GT, an internal gap, trailing corruption, mode
combinations, existing sidecars and competing publication. Missing required
fields are refused without output. A first harness attempt incorrectly treated
removing the first record as an internal gap; that test was corrected to remove
an interior block, without tightening the algorithm to fixture coordinates.

Old two-sample Genotype (16 comparisons/30 guards), region Genotype
(2/17), and rust-pair Genotype (6/17) still pass. All-target Rust tests: 562 pass,
6 ignored. Clippy with warnings denied passes. This audit executes only the Rust
binary in an empty PATH, consuming saved whole merged files; it does not read
single-sample inputs, create BAM, rerun caller/Java, or modify frozen input files.

```sh
cargo build --locked --bin gatkrs
python3 scripts/genotype_three_cli_audit.py --out tests/work/NEW-genotype-three
```

This closes independent consumption of the previously delivered three-sample
Combine products. It is not a new cold BAM-to-final workflow or support for
four/five samples, multiple sites, paired reads, region cohorts or large references.
Existing licenses/attribution and other repositories are unchanged.
