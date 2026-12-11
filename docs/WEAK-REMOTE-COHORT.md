# Weak-evidence remote cohort differential (no runtime changes)

Base: `b086a0dd03a54b6ffe7026cd17f21c5859cdddfb`.
Only the existing regression driver and evidence are changed. Caller, Combine,
Genotype, AF, annotations, input admission and default behavior are unchanged.

## One bounded artificial experiment

Use the locked six-sample two-SNP framework, reference `admissionSynthetic`,
request 400–1750. A/B/C are unchanged synthetic SNP/reference inputs from the
previous framework. Three new independently named artificial BAMs derive only
from those locked raw reads and reference: two retain the first six left-cluster
reads (three REF and three ALT) with uniform Q20 or Q25, and preserve the original
24-read exact-reference right cluster. The third is reference-only at both sites.
All reads remain unpaired single-M, MAPQ60. The original reference-only C has no
reads at the right SNP. The driver records hashes and derives reference-only mode
from actual read/FASTA comparison. Names select fixture construction only, never
runtime scientific dispatch. No real or pathogen sequences/data are used.

Broad 4.7.0.0 independently runs Caller, Combine and Genotype in two input orders
before the corresponding Rust invocation. Rust receives raw BAM/FASTA and its own
products only. The unchanged installed binary uses empty PATH. No Broad records
are edited or fed into Rust. The entire diagnostic took 27.39 seconds.

## Observed Broad result

Both new weak-track Caller gVCFs contain 21 data rows. At the left SNP (675):

| Input quality | GT | AD | DP | GQ | Caller three-allele PL | Caller QUAL |
|---|---|---|---:|---:|---|---:|
| Q20 | 0/1 | 3,3,0 | 6 | 56 | 56,0,56,65,65,130 | 48.64 |
| Q25 | 0/1 | 3,3,0 | 6 | 71 | 71,0,71,80,80,161 | 63.64 |

These are weaker than the original 24-read track (`465,0,465` after projection),
but still confident heterozygotes, **not near-flat/ambiguous likelihoods**. This
experiment does not claim coverage of near-threshold genotype uncertainty.

Both orders yield the same 33 Broad merged rows and two final rows:

| Site | QUAL | AC / AN | MLEAC / MLEAF | QD | ExcessHet |
|---|---:|---|---|---:|---:|
| 675 | 577.03 | 3 / 12 | 3 / 0.250 | 16.03 | 1.3830 |
| 1475 | 455.75 | 1 / 10 | 1 / 0.100 | 18.99 | 0.0000 |

At 675 both weaker samples remain `0/1:3,3:6:56:56,0,56` and
`0/1:3,3:6:71:71,0,71`. At 1475 the truly uncovered C is `./.`, excluded from AN;
covered references remain `0/0:24,0:24:72:0,72,1074`. The saved report contains
all merged/final fields, full weak Caller rows, hashes and exact CLI commands.
These numbers are observations, not inputs to the Rust algorithm or fixtures.

## First actual Rust blocker and scope

Both orders reject each Q20/Q25 sample in Caller with:

```
ERROR: remote reference profile requires MAPQ60 and uniform Q39/Q40
```

The rejecting check is in `validate_remote_reference_evidence` logic in
`src/isolated_snp_annotations.rs` (the MAPQ/quality test around line 703), reached
before gVCF publication. MAPQ is 60; Q20/Q25 is the unsupported dimension. Neither
failed Caller file exists. Rust Combine/Genotype are **not invoked** with missing
Caller products, and no Rust merge/final file exists. No alternate path or quality
substitution was used. Eight successful control Caller comparisons (four samples,
two orders) match Broad exactly.

Therefore Rust MLEAC/MLEAF/QUAL/QD/ExcessHet for this weak multi-contributor cohort
are **not validated**; the complete downstream rows above are Broad-only truth.
Even a future Caller quality extension would face the existing remote cohort's
one-contributor-per-site rule; that is a static next boundary, not a measured
Combine execution here. Guards are retained. Twelve-sample weak evidence is not
attempted after this six-sample first blocker. Existing 6/12 strong-evidence results
remain preserved and use the exact same installed binary hash. No Rust-source
change means no new cargo test/Clippy claim; prior b086a0dd checks remain historical.

## Reproduce

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --weak-evidence --record-blocker \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-bounded-genotype-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/weak-cohort-six-replay
```

Use a new output directory. Missing/hash-mismatched prerequisites fail. This mode
requires six samples and diagnostic operation; an invalid twelve-sample request
was rejected before creating output. Syntax and guard checks pass. `complete=true`
means the differential finished; `acceptance_complete=false` prevents a success
claim. [Full evidence](weak-cohort-six-results.json). Raw BAM/FASTA are local
prerequisites, not included in the patch. No push, upload or deployment.
