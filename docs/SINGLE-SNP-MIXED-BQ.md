# Single-SNP Q30/Q40 mixtures

Follow-up: [continuous BQ20–40 validation](SINGLE-SNP-QUALITY-RANGE.md) supersedes the exact-two-value admission below; this report preserves its historical evidence.

From private main `3cc3c92`, the isolated SNP producer and joint-reference helper admit exact Q30/Q40 values mixed within or between reads in one sample. Other values remain rejected; no input quality is raised, replaced or normalized to pass admission. Ordinary caller and separated-site producer admission are unchanged. The blocked two-site joint integration was not modified, retried or bypassed.

The change reuses existing activity, assembly, PairHMM, NON_REF, rank-sum and reference-confidence calculations. Rust-schema merge admission previously assumed BaseQRankSum=0 from uniform qualities. It now permits finite nonzero values within |Z|<=12, consistent with the bounded <=128-read normal-approximation branch; existing group-size, depth, QUAL/PL, MQ and ExcessHet checks remain. Original-GATK schema admission is unchanged. This is not general input compatibility or production CLI release.

## Run and bounds

```sh
cargo build --release --locked --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 2 ALT1.bam ALT2.bam REF.bam
```

Keep the [existing cohort limits](RUST-COHORT.md): three to five samples, one isolated biallelic SNP, one or two explicit same-ALT heterozygous contributors first, reference-only remaining samples, bounded unpaired single-M records, quiet interval and scan-only combined calling. This changes only the single-SNP producers' quality contract. Ordinary VCF, reference-only standalone and native/original gVCF entries retain their prior behavior. No BAI/CSI implementation or two-site joint behavior changed. Output must be a new ordinary VCF without index sidecars.

## Fresh original-command evidence

[Oracle manifest and unmodified original gVCF rows](single-snp-mixed-bq-oracle.json) pin the GATK4.7.0.0 JAR and inputs. Four ordinary nonpathogenic synthetic three-sample BAM families derive from the existing deterministic cohort with exactly two contributors (30 and26 reads) and a reference sample (three reads). No biological datasets or original output rewriting are used. Mixed strands, MAPQ40/60 and partial coverage remain from the previous fixture.

- `within`: Q30/Q40 alternate in genomic17-base stretches within each read.
- `between`: successive records alternate uniform Q30 and Q40.
- `alt-low`: all ALT-supporting reads have Q30 and reference-supporting reads Q40; the reference-only sample has within-/between-read23-base mixtures.
- `alt-high`: reverses the ALT/reference quality assignment, retaining the mixed reference-only track.

[Actual Rust-command comparisons](single-snp-mixed-bq-results.json) match all12 complete gVCFs/64 data rows, both file input orders' eight complete merges/64 rows and eight complete final rows, plus four direct BAM outputs. Flanking block endpoints, DP/GQ/MIN_DP/PL and every emitted variant field are compared as complete lines. No field tolerance or output correction is used. Truthful Rust headers intentionally differ from original provenance.

The allele-correlated cases prevent zero-rank shortcuts: contributor BaseQRankSum values are -5.360/-4.969 for `alt-low`, and5.410/5.031 for `alt-high`. `between` gives0.024/0.030, while `within` gives0.000/0.000 at the SNP. Reference-block confidence is compared independently as part of each whole gVCF, not inferred from the final variant alone. [Four optimized runs](single-snp-mixed-bq-release.json) also match every final data row. Rust process PATH is empty throughout; Java/Python are external validation tools, never runtime fallback.

These tests establish a narrow synthetic-validated value set, not exhaustive distributions, read counts, variant contexts or random-noise support. General base qualities, paired/complex reads, multiple SNP joint calling, broader reference contracts and production release remain outside this milestone.

## Refusals and regressions

[56 actual-command guard checks](single-snp-mixed-bq-guards.json) cover one invalid value at the last base of the last record in SNP/reference roles (0,9,29,31,39,41,255), with absent and existing destinations; four quality families' old output and index-sidecar protection; truncated last BAMs; and invalid/nonfinite rank annotations. File snapshots confirm no partial new output, debris or overwritten old content.255 is not treated as high quality. Four uniform-Q30/Q40 direct five-sample cases still match original output.

[Existing regressions](single-snp-mixed-bq-regressions.json) include42 Q40 stage/direct comparisons across3/4/5-sample cohorts and12 unsupported-quality guards;48 original-only merge/joint comparisons and48 publication guards;8 ordinary caller,24 byte-identical reference-only and266 NON_REF component comparisons with28 guards.487 all-target Rust tests pass, six existing ignored; strict Clippy, fmt, debug examples and release build pass. Old Q30 regression mixture-rejection assertions were replaced by this full original acceptance evidence, while unsupported-value assertions remain. Historical frozen reports describe their own versions.

## Reproduce

Generate the deterministic predecessor fixtures as described in [RUST-COHORT.md](RUST-COHORT.md), then build all examples. With pysam and the pinned Java oracle installed:

```sh
python3 scripts/joint_mixed_bq_audit.py --prepared tests/work/rust-cohort-v1 --out tests/work/mixed-bq-new
python3 scripts/joint_mixed_bq_audit.py --prepared tests/work/rust-cohort-v1 --out tests/work/mixed-bq-new --verify
python3 scripts/joint_mixed_bq_regression.py --prepared tests/work/rust-cohort-v1 --uniform30 tests/work/joint-bq30-v1 --mixed tests/work/mixed-bq-new --out tests/work/mixed-bq-regression-new
```

Generate uniform30 fixtures using the previous [BQ30 audit](SINGLE-SNP-BQ30.md). Use new output directories; run verification once after oracle creation. The staged harness records the first differing complete row or error and never claims a component match as full acceptance. Check every `passed` value in its verification JSON. Prepared oracle outputs are used unmodified.

All implementation/test additions are independently authored. Existing source attribution, Apache2.0 and third-party notices are retained; no dependency or upstream algorithm source was added. Only gatk-rs changed.
