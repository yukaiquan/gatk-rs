# Uniform BQ30 for the existing single-SNP workflow

Follow-up: [exact Q30/Q40 mixtures](SINGLE-SNP-MIXED-BQ.md) are now independently verified. Mixture refusals below describe this historical uniform-only milestone.

Based on private main `1314a2f`. The isolated SNP producer and joint-reference helper now admit a sample whose every record/base has quality30, as well as the existing uniform40. The sample must use exactly one of these quality values. Q29/31/39, mixtures within a read and mixtures across reads remain rejected. This is not arbitrary high-quality or nonuniform-BQ support.

The change is admission only: existing activity, assembly, PairHMM, NON_REF likelihood, reference blocks, merge and joint calculations are reused without rewriting input qualities or adjusting numeric results. The ordinary caller's previous admission remains unchanged. The separated-site producer still selects its previous evidence path and Q40 check. No two-site joint integration, schema or command was implemented or retried.

## Run

```sh
cargo build --release --locked --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 1 ALT.bam REF1.bam REF2.bam REF3.bam REF4.bam
```

For two contributors, list both same-ALT heterozygous BAMs first and use `--contributors 2`. Existing [3–5 sample contracts](RUST-COHORT.md), one isolated biallelic SNP, explicit roles, MAPQ40–60, quiet interval, bounded unpaired single-M evidence, real Rust provenance and no-overwrite output remain. Combined calling is still scan-only; this milestone does not change BAI/CSI behavior or establish indexed combined calling. This is a developer example, not production GATK compatibility.

## Evidence

[Initial baseline refusal](single-snp-bq30-initial.json) records the original admission failure. [Fresh complete-row comparisons](single-snp-bq30-results.json) use fixed GATK4.7.0.0 (JAR hash recorded) with two five-sample synthetic families, one/two ALT contributors, contributor depths30/26, reference depths3/8/12/20, mixed contributor strands and MAPQ40/60. Only qualities were changed to30; sequence, record identities, spans and coverage came from the existing deterministic cohort generator. Original HaplotypeCaller gVCFs were generated freshly from these BAMs and used without data/header rewriting.

All10 per-sample gVCFs, four complete merge outputs and four complete final VCF outputs (forward/reverse file orders), and two direct BAM runs match all original data rows exactly. This includes reference block endpoints/PL, variant QUAL, six PLs, GT/GQ/AD/DP/SB and all emitted INFO values. Truthful Rust producer headers intentionally differ. The two five-sample Q30 cases do not claim an exhaustive sample-count, quality, coverage or sequence matrix. Existing3/4/5-sample Q40 coverage is independently regressed.

[Quality/publication regression](single-snp-bq30-regression.json) contains42 Q40 whole-stage/direct comparisons across six3/4/5-sample families plus20 checks rejecting Q29/31/39 and within-/between-read Q30/Q40 mixtures in SNP and reference roles. Another20 checks in the main evidence exercise old destinations, IDX/TBI/CSI sidecars and late reference-quality failures. Snapshots verify no partial output, temporary debris or overwritten prior files. [Two optimized runs](single-snp-bq30-release.json) also match final rows. Rust processes run with empty PATH; Java/Python orchestrate validation only.

[Existing regression results](single-snp-bq30-existing-regressions.json):487 all-target Rust tests pass, six existing ignored; strict Clippy and fmt pass.48 original-only merge/joint comparisons and48 publication guards pass;8 ordinary,24 byte-identical reference-only,266 NON_REF components and28 protection checks pass. Original-only regression uses previously frozen original evidence rather than newly running Java again.

## Reproduce

First generate the prior deterministic cohort fixtures with `scripts/rust_cohort_audit.py` as documented in [the cohort milestone](RUST-COHORT.md), then build examples. With pysam and pinned original GATK available:

```sh
python3 scripts/joint_bq30_audit.py --prepared tests/work/rust-cohort-v1 --out tests/work/bq30-new
python3 scripts/joint_bq30_regression.py --prepared tests/work/rust-cohort-v1 --q30 tests/work/bq30-new --out tests/work/bq30-regression-new
```

Use new output directories. `--oracle-only` is a historical pre-change admission probe, expected to fail its rejection assertion after this implementation; it is not the current acceptance command. `--reuse` is only for an oracle-only directory with no prior Rust acceptance outputs. Frozen evidence is not a substitute for running the commands on additional inputs.

Only ordinary nonpathogenic synthetic inputs were used. No dependency or upstream algorithm was added; existing GATK4.7.0.0 source references, Apache2.0 and third-party notices remain. All other limitations and publication gates are retained.
