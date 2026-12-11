# Bounded same-ALT multi-contributor Genotype

Base4bcd73869cd8ba60360db60d153033037cfb2200. Only the explicit experimental
Genotype path for the new remote-multicontributor source is extended: six/twelve
ordinary diploid samples, two separated biallelic SNPs, single-event contributors,
same ALT per site, covered-reference and canonical no-coverage tracks. Default,
Caller, Combine, other Genotype profiles and their numeric algorithms are unchanged.
No arbitrary cohorts, mixed alleles, indels, phase, compression or general parity.
All inputs are artificial and nonpathogen.

The independent merged validator checks the complete header and records, sample
count/order, reference and REF, contiguous reference blocks, AD/DP/PL/SB and raw
MQ consistency. It validates each contributor only appears at one event, covered
reference at both sites, canonical zero PL/no-calls and no repeated zero track.
New provenance cannot be downgraded to the old single-contributor source or mixed
with another source. Public options are unchanged; opt-in uses the existing
`--rust-experimental true --rust-input-mode rust-pair --rust-cohort-size 6|12`.

Existing AF and projection arithmetic is reused unchanged; flat zero-depth PL
stays in inference, while no-calls do not enter AN or called-sample annotations.
The new profile permits bounded per-sample SB aggregation using the existing strand
component. It alone enables the existing independent diploid InbreedingCoeff
component on projected called-sample PL; fewer than ten informative samples omits
that annotation. It does not fill from final oracle values. Old profiles are unchanged.

## Independent evidence

First, the explicit ignored test `actual_broad_multi_joint` computes from each of
four real Broad merged files; it opens Broad final only after computation. All final
data rows match exactly. This component test does not admit Broad provenance into
the public rust-pair CLI; that source guard remains unchanged.

Then Broad4.7.0.0 and the installed Rust binary independently cold-run all samples
from raw BAM/FASTA through Caller, Combine and Genotype in two input orders.
Every Caller row, each33-row merged file and each2-row final file matches exactly,
including INFO order and every sample GT/AD/DP/GQ/PL. No cross-fed intermediates.
Weak contributors retain GQ47/35. HTSlib/pysam reads the plain outputs.

| Cohort | SNP | QUAL | AC/AN | MLEAC/MLEAF | InbreedingCoeff |
|---|---:|---:|---|---|---|
|6|675|532.02|3/12|3/0.250|absent|
|6|1475|456.80|1/8|1/0.125|absent|
|12|675|529.29|3/20|3/0.150|-0.1764|
|12|1475|455.50|1/16|1/0.063|absent|

These values are observations, never runtime constants. No-coverage samples remain
`./.`, whereas covered reference is `0/0`. Six-sample first SNP has no uncovered
track: its old negative requiring one was inapplicable and is not fabricated.
Six/twelve cold runs pass13/18 rejection and no-clobber checks. The first development
pass exposed reused-contributor acceptance; the added check rejects it. Both early
runs and their logs remain local. Final-binary replay verifies32 old/new positive
files byte-for-byte plus two extra conflicting/downgraded-source negatives.
459 tests pass,10 fixture-dependent tests ignored by default; the new numerical
oracle test separately passes four times. Strict all-target Clippy passes.
Durations27.43/50.62s are shared-environment run times, not performance benchmarks.

## Reproduce locally

Retained artificial fixture/tool files are prerequisites and not part of the patch.
Missing fixtures fail. Build/install the current locked binary, then:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
 --sample-count 6 --weak-high-quality --multi-contributor-joint \
 --case ../evidence/multisample-separated-v2 \
 --geometry ../evidence/separated-admission-replay-v2 \
 --binary ../install-multi-genotype/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/multi-genotype-another-six
```

Repeat12 with a new output directory. Rust executes with empty PATH. Reports include
exact inputs, SHA256, commands and full compared data lines:
[six](multi-genotype-six.json), [twelve](multi-genotype-twelve.json),
[replay](multi-genotype-replay.json), [hashes](multi-genotype-manifest.json).
The independently computed whole-record oracle test uses MULTI_MERGED/MULTI_FINAL
and `cargo test --locked --offline --test multi_remote_joint actual_broad_multi_joint -- --ignored`.

The precise supported scope is these validated biallelic distant-SNP contracts.
No scientific conclusion about real samples, arbitrary dosage, complex events,
more than12 samples or compressed multi-contributor output is implied.
