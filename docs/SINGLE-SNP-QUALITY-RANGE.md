# Single-SNP continuous BQ20–40 validation

From private main `f1c0e01`, the existing isolated SNP and joint-reference producers accept every integer base quality20–40 inclusive, including mixtures within and between reads. This is one bounded range change, not separate per-value features. All other input contracts remain. Quality values are read unchanged; none are dropped, promoted or rewritten to produce matching results. Existing numerical algorithms are reused. Ordinary caller admission, original-gVCF schemas and the blocked two-site joint integration are unchanged.

## Command and practical scope

```sh
cargo build --release --locked --example rust_joint_dev
./target/release/examples/rust_joint_dev bam ref.fa new.vcf chr1:301-750 \
  --contributors 2 ALT1.bam ALT2.bam REF.bam
```

The [bounded cohort contract](RUST-COHORT.md) still requires3–5 samples, one isolated biallelic SNP, one/two explicit same-ALT heterozygous contributors listed first, and reference-only remaining samples. Quiet interval, single contig, unpaired single-M reads, coverage/assembly budgets, MAPQ40–60, truthful producer headers, new plain VCF destinations and scan-only composed calling are retained. This is an experimental developer command, not general GATK or noisy biological-sample compatibility. No BAI/CSI implementation was changed or broader indexed joint calling claimed.

## Quality thresholds are stage-specific

[Immutable source references/hashes](single-snp-quality-range-sources.json) and the previously pinned [low-quality stage probes](low-quality-stages.json) distinguish the following default non-flow behavior:

| Stage | Original GATK4.7.0.0 behavior | Consequence here |
| --- | --- | --- |
| Default minimum BQ parameter | `minBaseQualityScore=10`; pre-assembly ordinary activity evidence excludes Q<=10 | Every admitted Q20–40 base is above it |
| Read tails/assembly | Tail threshold derives as minimum BQ minus1; graph segments require non-N and Q>=configured assembly minimum | No low-quality clipping workaround is used |
| PairHMM preparation | First cap by MAPQ; qualities below18 become6;18 remains18 | With admitted BQ20–40 and MAPQ40–60, this does not change any base quality |
| Reference confidence | Uses minimum6 and excludes ordinary observations Q<=6; compares SNP and indel confidence, choosing the less confident model | Original base qualities affect site PLs and block summaries |
| Reference blocks | Group contiguous compatible GQ bands; componentwise minimum PLs; GQ from those PLs; rounded median DP and minimum DP; >99 is capped for band membership | Complete block rows, not only SNP fields, must match |

Q20 is our validated admission floor, **not** GATK's global threshold. The existing Rust ordinary activity calculation still uses18; this difference is irrelevant inside20–40 but prevents claiming general lower-quality compatibility. The default parameter, activity threshold, PairHMM floor and reference confidence filter must not be conflated. Other sequencing modes or option overrides are outside this evidence.

## Complete command evidence

[Original manifest and untouched producer rows](single-snp-quality-range-oracle.json) record the exact4.7.0.0 JAR hash and each input/output hash. Every original producer, CombineGVCFs and GenotypeGVCFs command was freshly executed on ordinary nonpathogenic synthetic data. No source gVCF was edited. Three-sample single-SNP fixtures preserve the prior read sequences, spans, mixed contributor strands, MAPQ40/60 and depths30/26/3; only input quality arrays vary.

Accepted evidence covers21 uniform profiles (every integer20 through40) and six mixtures: overlapping within-read ranges20–30,25–35,30–40; between-read values spanning20–40; ALT-biased low/reference-biased high and the reversed distribution using overlapping20–30 and30–40 ranges. In the last two profiles the reference-only sample also traverses20–40 within and between reads. This exercises nonzero rank sums, confidence arrays and reference-block aggregation rather than assuming uniform-profile success generalizes automatically.

[Actual command comparisons](single-snp-quality-range-results.json) match all81 whole gVCFs/432 data rows,54 whole merged files/432 rows,54 whole final VCF rows (forward and reversed file order), and27 direct BAM outputs. All emitted INFO/FORMAT and sample/block order are compared exactly; truthful Rust headers intentionally differ. [Nine optimized direct runs](single-snp-quality-range-release.json) cover lower/upper uniform boundaries and all mixtures. Runtime PATH is empty; Java and Python are only external verification tools.

This is synthetic validation of a bounded integer domain and representative distributions, not a formal proof of every read arrangement, genotype, depth, reference or resource-boundary combination. Old3/4/5-sample Q40 coverage is separately regressed. Unsupported read/variant shapes still reject.

## Lower boundaries and publication protection

[Q17/Q18/Q19 evidence](single-snp-quality-range-boundaries.json) deliberately separates original behavior from Rust support. Original Q17 yields no final variant row, while Q18 andQ19 retain the SNP in these fixtures. Rust rejects all three at the quality contract and writes no output. Their original producer rows remain in the manifest. Neither original success nor original header-only output is treated as automatic support.

[56 guard cases](single-snp-quality-range-guards.json) include a single out-of-range value0/9/17/18/19/41/255 at the end of the last SNP/reference record, both absent and existing outputs, truncated late input, sidecars and invalid/nonfinite annotation values. Unknown255 is never interpreted as a good score. File snapshots confirm no partial output, temporary debris or overwritten old content. Four prior uniform-Q30/Q40 direct five-sample cases remain exact.

[Regressions](single-snp-quality-range-regressions.json):42 Q40 stage/direct comparisons across3/4/5 samples and12 outside-range guards;48 original-only merge/joint comparisons plus48 protections;8 ordinary caller,24 byte-identical standalone reference-only and266 NON_REF components plus28 guards.487 all-target tests pass with six existing ignored; strict Clippy/fmt and debug/release builds pass. Historical guard scripts now use outside-range19/41/255 (or17/18) in place of values whose acceptance is directly established by this matrix; historical JSON reports retain their old meanings.

## Reproduction

Prepare the deterministic fixtures described in [RUST-COHORT.md](RUST-COHORT.md), build examples, and provide pysam plus the pinned GATK JAR:

```sh
python3 scripts/joint_quality_range_audit.py --prepared tests/work/rust-cohort-v1 --out tests/work/quality-range-new
python3 scripts/joint_quality_range_audit.py --prepared tests/work/rust-cohort-v1 --out tests/work/quality-range-new --verify
```

Use a fresh directory; run verification once. At most three original Java processes run concurrently, each limited to512MiB heap. Optional `--cases` selects explicit subsets for diagnosis. Per-case reports are always saved; a subset run's root report describes only that subset. The committed all30-case report combines the same-build staged runs. Verification rechecks oracle hashes, reports the first whole-row difference and exits nonzero for any failure. Negative cases have separate rejection criteria. No runtime fallback is used.

All changes are independently authored, with existing Apache2.0/source/third-party notices retained. Downloaded Java sources remain test-only ignored files; only their references and hashes are committed. No dependencies, real datasets, other repositories or two-site joint integration were changed.
