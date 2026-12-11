# Q40 weak-evidence differential and isolated numeric comparison

Base: `929840eab543f5075216c51dcae18887c1fb0884`. Runtime, all Caller guards,
scientific formulas, default/experimental CLI admission and resource limits are
unchanged. This patch contains only the existing driver extension, an explicit
ignored numerical test and evidence. All inputs are artificial and nonpathogen.

## Raw-input experiment

Reuse the locked synthetic two-SNP reference and A/B/C BAM geometry. In each of
six/twelve samples, two new Q40 single-M unpaired BAMs carry respectively
12 REF + 2 ALT and 16 REF + 2 ALT reads at the first SNP, plus full reference
coverage at the distant second SNP. Remaining artificial samples retain the prior
coverage schedule, including actual no-read controls. Construction keeps the first
14/18 left-cluster reads, retaining two original ALT read sequences and replacing
other artificial bases with the locked reference; qualities stay Q40. It does not
edit gVCFs or use an oracle to generate reads. Names identify fixtures only.

For each cohort and two input orders, Broad GATK 4.7.0.0 runs independently from raw
BAM through Caller, Combine and Genotype before Rust uses the same raw inputs and
parameters. Rust runs with empty PATH. All 12/24 Caller comparisons match every
data row, including both weak samples (26 and 28 rows). At SNP675:

| REF/ALT support | Caller QUAL | GT | AD | DP | GQ | Caller PL including NON_REF |
|---|---:|---|---|---:|---:|---|
| 12/2 | 39.64 | 0/1 | 12,2,0 | 14 | 47 | 47,0,495,84,501,585 |
| 16/2 | 27.64 | 0/1 | 16,2,0 | 18 | 35 | 35,0,662,84,668,752 |

GQ35 is materially below the previous GQ56. Both remain non-flat covered
heterozygotes; this is not a near-tie or no-call variant experiment. The unchanged
Q39/Q40 Caller guard accepts them without modification.

## Actual first blocker

Installed Rust Combine rejects both orders with:

```
ERROR: experimental contributor count or heterozygous genotype contract
```

The first guard is `src/combine_gvcfs.rs` around lines324–341: this experiment has
four variant input records (three contributors at SNP675 and one at SNP1475),
exceeding the current cohort event contract. No Rust merged/final file is created,
and Genotype is not invoked on missing or substituted products. Subsequent native
remote validation also requires one contributor per site. No guard is bypassed,
source relabelled, or production-compatible result claimed. The next file-level
work would require independent multi-contributor annotation/merge validation,
not simply removing this check.

Broad completes both orders; complete merged/final rows are retained. Its final
selected fields are:

| Samples | SNP | QUAL | AC/AN | MLEAC/MLEAF | QD | ExcessHet |
|---|---:|---:|---|---|---:|---:|
| 6 | 675 | 532.02 | 3/12 | 3/0.250 | 9.50 | 1.3830 |
| 6 | 1475 | 456.80 | 1/8 | 1/0.125 | 19.03 | 0.0000 |
| 12 | 675 | 529.29 | 3/20 | 3/0.150 | 9.45 | 0.7463 |
| 12 | 1475 | 455.50 | 1/16 | 1/0.063 | 18.98 | 0.0000 |

These are observed values, not expected constants in the numerical test. Broad
additionally emits `InbreedingCoeff=-0.1764` at the twelve-sample first SNP. That
field is not independently calculated here and is an explicit remaining gap.

## Separate numerical evidence, not a BAM chain

`tests/weak_remote_numeric.rs` is ignored unless explicitly requested with fixture
paths. It reads the actual unmodified Broad merged record vectors, projects
NON_REF with the existing sample projection, and calls existing bounded diploid
AF, QD and ExcessHet functions. This is a component experiment using a genuine
external intermediate, not an accepted Rust file path. It writes no VCF.

All calculations finish **before** the final Broad oracle is opened for assertions.
For all four cohort/order combinations, these independently computed fields match:
CHROM/POS/REF/ALT, serialized QUAL, AC/AN/AF/DP/MLEAC/MLEAF/QD/ExcessHet, and every
sample GT/AD/DP/GQ/PL. Canonical zero-information PL remains in AF; no-call samples
are excluded from AN. Final VCF columns are not copied into calculations.
No scientific change was needed. This does not test FS/SOR/MQ/RankSum or
InbreedingCoeff calculation, file admission, whole INFO equivalence or VCF emission.

Default project tests pass 437 with 9 ignored (one new opt-in fixture test), and
the new fixture test separately passes four times. Strict all-target Clippy passes.
No old runtime or binary was changed. No new end-to-end support is declared.

## Reproduce

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --weak-high-quality --record-blocker \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-bounded-genotype-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/weak-high-quality-six-replay
```

Repeat with12 and a new output directory. Reports contain exact commands, input
hashes, all Caller comparisons, Broad records and actual failures. Then for each
recorded order, set WEAK_MERGED to its `.Broad.g.vcf`, WEAK_FINAL to `.Broad.vcf`:

```sh
CARGO_HOME="$PWD/../tools/cargo" RUSTUP_HOME="$PWD/../tools/rustup" \
  WEAK_MERGED=/absolute/path/order.Broad.g.vcf \
  WEAK_FINAL=/absolute/path/order.Broad.vcf \
  ../tools/cargo/bin/cargo test --locked --offline --test weak_remote_numeric \
  actual_weak_cohort_numeric_comparison -- --ignored --nocapture
```

Missing fixture paths fail. The diagnostic reports `acceptance_complete=false`.
Raw BAM/FASTA and oracle tool binaries are local prerequisites, not included in
this patch. Durations are recorded, not a performance benchmark.

- [Six-sample evidence](weak-high-quality-six-results.json)
- [Twelve-sample evidence](weak-high-quality-twelve-results.json)
- [Manifest](weak-high-quality-manifest.json)

No real data, remote push, upload or deployment.
