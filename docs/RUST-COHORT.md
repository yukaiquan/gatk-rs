# Bounded 3–5-sample pure Rust workflow

Current quality update: the single-SNP producer/joint-reference helper admit [continuous BQ20–40 with mixtures](SINGLE-SNP-QUALITY-RANGE.md). Historical Q40 evidence below remains unchanged.

From private main `3ef3a99`, the existing `rust_joint_dev` accepts three, four or five samples for one isolated biallelic SNP. Exactly one or two samples contribute the same heterozygous ALT; every other sample is reference-only. The same validated producer schemas, merge engine, AF/projection and annotations are reused. No new project, executable, algorithm copy or runtime fallback is introduced.

## Run

```sh
cargo build --locked --release --example rust_joint_dev
# Five samples: one contributor followed by four reference-only samples.
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 1 ALT.bam REF1.bam REF2.bam REF3.bam REF4.bam
# Four samples: two contributors followed by two reference-only samples.
./target/release/examples/rust_joint_dev bam ref.fa new4.vcf chr1:301-750 \
  --contributors 2 ALT1.bam ALT2.bam REF1.bam REF2.bam
# Existing three-sample syntax still defaults to two contributors.
./target/release/examples/rust_joint_dev bam ref.fa new3.vcf chr1:301-750 A.bam B.bam C.bam
# Actual Rust-produced files may be supplied in any sample order.
./target/release/examples/rust_joint_dev joint ref.fa final.vcf A.g.vcf B.g.vcf C.g.vcf D.g.vcf
./target/release/examples/rust_joint_dev merge ref.fa combined.vcf D.g.vcf C.g.vcf B.g.vcf A.g.vcf
```

BAM roles are explicit: contributors come first; omission of `--contributors` means two. No failed SNP call is retried as reference-only. BAM sample names come from read groups and final columns are sorted. File mode determines the declared producer kind through the exact Rust schema and validates corresponding records, not a fallback heuristic. Sample cardinality is checked before the respective calling/merging stage. All computation completes before one staged final output; no per-sample files are published by BAM mode.

## Retained limits

The [producer, reference-tail and publication contracts](RUST-JOINT.md) remain in force apart from sample/contributor cardinality. One ACGT contig <=2000 bases; one explicit quiet interval; scan-only composed BAM path; isolated same-position same-ALT heterozygous SNPs; Q40/MAPQ40–60; unpaired single-M reads and existing coverage/assembly limits. Contributor evidence remains <=128 records and requires at least10 observations in one allele group. Reference evidence remains <=200 records, forward exact-reference single-M30–512, with the existing per-start cap. Each file source is <=1 MiB and there are at most five sources.

Only the already validated short terminal positive-depth flat-PL reference block is allowed; it is preserved rather than treated as missing. Strict header, QUAL/PL, AD/SB/raw MQ and reference-record checks are unchanged. Unknown/original/Rust mixed sources, bad later samples, duplicate names, zero/three contributors, two/six samples, other ALT/indel/multi-site shapes and unverified low-confidence/high-QD paths reject. Header validation does not authenticate a file's author. Inputs must remain stable during invocation. No production CLI, compression or new BAI/CSI combined-caller claim is added; existing index support elsewhere remains unchanged.

The original-only native commands and old reference-only entry retain their contracts. The previous three-sample two-contributor command remains compatible. The separate `reference` helper and isolated SNP producer are unchanged.

## Reproduce

```sh
./scripts/cargo-local build --locked --examples
upstream/csi-oracle-venv/bin/python scripts/rust_cohort_audit.py \
  --previous tests/work/rust-joint-final --out tests/work/rust-cohort-new
python3 scripts/rust_joint_regression.py \
  --prepared tests/work/cohort-mixed-counts-native \
  --baseline tests/work/cohort-mixed-counts-verification --out tests/work/rust-cohort-old-new
./scripts/cargo-local test --locked --all-targets
./scripts/cargo-local clippy --locked --all-targets -- -D warnings
./scripts/cargo-local fmt --all --check
```

The new audit generates ordinary nonpathogenic synthetic BAMs and fresh unchanged original HaplotypeCaller gVCFs; prior fixtures are only for old-entry regression. Original GATK4.7.0.0 is an independent oracle, never a Rust runtime dependency. Generated data/JARs stay ignored. Existing GATK Apache-2.0 and HTSJDK MIT source/attribution records remain; no new dependency or upstream code is imported.

## Verified results

[Full same-input evidence](rust-cohort-results.json), [release binary checks](rust-cohort-release.json), [unchanged original-only entry](rust-cohort-old-regression.json).

Six new families cover every sample-count/contributor-count pair (3/4/5 ×1/2). Contributor depths are30 and26, with asymmetric support and mixed strands; reference depths vary3/8/12/20, with interval-edge and padded read spans, MAPQ40/60 and sample names that reverse biological-role ordering. All24 per-sample gVCFs match84 complete original rows. Three selected file orders per family (natural, reversed, rotated) match all144 merged and18 final rows; these are selected orders, not all five-sample permutations. Nine direct BAM runs, including default-two swapped contributor orders, match the same final rows. Two optimized release five-sample runs (one/two contributors) also match. Rust executes with empty PATH and never invokes Java/Python. Inputs are hash-checked unchanged and independent pysam reads producer/final outputs.

100 refusal/publication checks cover invalid sample/contributor counts, absent/extra contributors, wrong BAM roles, mixed provenance, duplicate names, corrupt last metadata/BAM, existing outputs, sidecars and missing parent directories. Bad fourth/fifth sources cannot leave partial output.36 previous three-sample two-contributor merge/joint comparisons retain exact rows.48 original-only mixed native comparisons and48 no-overwrite checks also pass against previously verified original outputs (those original commands are not rerun for regression).487 all-target Rust tests pass, six existing ignored; strict Clippy, fmt, example builds and release build pass.

No discrepancy was observed within these six measured families. This does not expand quality, read-shape, variant or reference boundaries, or imply that arbitrary new inputs are usable.
