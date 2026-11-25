# Explicit three-sample original-producer Combine

```sh
gatkrs CombineGVCFs --rust-experimental true --rust-three-sample true \
 -R reference.fa -V A.g.vcf -V B.g.vcf -V C.g.vcf -O NEW.g.vcf \
 --create-output-variant-index false
```

This experimental entry accepts exactly three distinct original single-sample
producer schemas, one isolated shared biallelic SNP, one or two heterozygous SNP
contributors, and at least one entirely reference-only sample. It reuses the
existing `merge_three` implementation; no new variant inference algorithm is
introduced. Each source must have contiguous coverage with equal first/last
coordinates. All three samples must have positive DP at the SNP. Missing/zero
depth at that site, different ALTs, additional sites and unsupported schemas are
not admitted by this entry. Existing block and field contracts still apply.

Only local plain `.g.vcf`/`.gvcf` inputs and a new plain gVCF output are accepted.
The old simple-header ACGT FASTA/4096-base and per-file input budgets remain.
Region, rust-pair, CSI and compressed combinations are explicitly refused. Output
index creation stays disabled and separate. Default two-sample, region and
rust-pair behavior remains unchanged. Samples are sorted by name, not parameter
order. Missing reference AD remains missing in merged FORMAT; the code does not
invent AD or replace absent fields with zero. Native source metadata truthfully
identifies `gatk-rust-native-combine-dev` and preserves individual upstream caller
provenance; no original Combine command is fabricated.

## Evidence and the independent Genotype boundary

[Actual results](combine-three-cli-results.json) use the already saved `single`
and `same_alt` cases from `tests/work/three-native`, never regenerated or rewritten.
Their reference, three original gVCFs and original merged/final files match the
saved preparation hashes. The old preparation script and frozen verification
identify these as untouched original HaplotypeCaller products. No BAM is read or
created by this audit; no Java or caller executes.

Both cases run all six input permutations through the actual `gatkrs` command.
All 55 merged data rows per run match the frozen independent original rows;
sample columns stay A,B,C. The reference-only C evidence has DP/MIN_DP14 at the
SNP, distinguishable from A24 and B20. The report preserves complete rows and
hashes rather than comparing only selected genotypes.

For context, the existing internal merge example and internal three-sample joint
example were independently executed on the same stored inputs. Their merged and
final data rows match their frozen original oracles for all 12 cases. **That joint
example takes three single-sample inputs and merges internally; it is not an
independent merged-file Genotype entry.** The actual public GenotypeGVCFs command
was also attempted on every newly produced merge: all 12 reject with
`two distinct sorted sample columns required`, leaving no final output. We have
not changed Genotype admission, renamed the internal workflow into a public
command, or claimed the public three-step chain works.

Forty guards cover those independent Genotype refusals, overwrite, omitted/duplicate
opt-in, two/four input counts, duplicate sample, profile combinations, saved
different-ALT inputs, bad late records/metadata/coverage, existing sidecars and
concurrent publication. Only one race winner is published. Old two-sample Combine,
region and Genotype regression suites pass. Full Rust all-target tests: 562 pass,
6 ignored; Clippy with warnings denied passes. Headers are source-truthful, not
claimed byte-identical to Java.

```sh
cargo build --locked --bin gatkrs \
 --example native_three_merge_dev --example native_three_joint_dev
python3 scripts/combine_three_cli_audit.py --out tests/work/NEW-three-cli
```

The next independent step would require a separately validated three-sample
merged-record consumer, preserving provenance, missing fields, evidence and
sample order. This commit adds no new site count, ploidy, paired-read/caller,
region-cohort or long-reference scope. Existing licenses and attribution are
unchanged; BioTools and other repositories are untouched.
