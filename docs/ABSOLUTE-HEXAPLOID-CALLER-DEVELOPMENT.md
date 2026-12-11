# Restricted absolute-coordinate six-ploid Caller

This developer example reuses the audited absolute reference window and the existing
six-ploid likelihood, AF, annotation and reference-confidence implementations. It
accepts one balanced biallelic SNP (ALT dosage 3 of 6), with the existing bounded
single-M, unpaired read geometry. It does not change `gatkrs HaplotypeCaller`,
ordinary reference limits, or the diploid replay/merge/genotyping contracts.

The input BAM coordinates are never rewritten. Only bounded in-memory reference
array offsets are local; POS and END remain absolute. One Session performs the
complete FASTA/FAI/dictionary/M5 audit. The existing BAM/CSI snapshot checks and
post-operation reference identity checks remain. This is bounded BAM support, not
an unbounded cohort reader; no peak-RSS or production performance claim is made.

## Reproduction

Use the existing hash-locked `high-snp-port-v1` artificial fixture. The driver
checks every original input hash and the pinned Broad 4.7.0.0 jar before running.
It never passes Broad gVCF to the Rust producer. Each output directory must be new.

```sh
cargo build --offline --locked --examples --bin gatkrs
python scripts/high_coordinate_mixed/check_absolute_hexaploid.py \
  --fixture "$HIGH_SNP_FIXTURE" --jar "$GATK_4700_JAR" \
  --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

Python requires pysam (tested 0.23.3 / HTSlib 1.21); Java is used only for the
independent oracle. Rust runs with empty PATH. To run just the developer producer:

```sh
env -i PATH='' target/debug/examples/check_absolute_hexaploid_dev \
  "$HIGH_SNP_FIXTURE/ref.fa" "$HIGH_SNP_FIXTURE/A.bam" \
  artificialHigh:536871812-536872312 "$NEW_GVCF"
```

The verified fixture has one SNP at 536872081, on a 536872912-base artificial
contig. Compare all 22 data rows (one SNP, 21 reference blocks), including the
28-entry SNP PL, 7-entry reference PL, GT/GQ/AD/DP/MIN_DP and POS/END. Producer
metadata intentionally identifies Rust, rather than copying Broad metadata.

The example writes plain gVCF atomically without overwriting an existing file.
The driver separately uses **HTSlib** to compress, generate CSI, and query seven
boundary/empty intervals. That is not native Rust CSI generation or publication.
Missing CSI, truncated BAM, reads outside the request, a wrong reference and
existing outputs must fail without publishing a new result. The low-coordinate
six-ploid and diploid SNP/deletion regressions remain separate evidence.

Only this balanced artificial six-ploid single-SNP Caller is covered. High-coordinate
six-ploid Combine/Genotype, mixed ploidy, indels, multiple sites/windows, arbitrary
read geometry and real-species workflows remain unverified and are not admitted
by this change. Source labels are declarations, not authenticated identities.
