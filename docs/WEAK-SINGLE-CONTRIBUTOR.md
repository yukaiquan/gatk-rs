# Weak evidence inside the existing single-contributor contract

Base: `9d6f7981e7ebfa95bccfd8ee6d0d44d39decc2f4`.
No runtime code, scientific formula, Caller/Combine guard, default entrance or
resource limit changed. Only the existing regression driver and evidence are added.
All inputs are completely artificial, nonpathogen and locally retained.

## Exact tested input

Use the same six/twelve-sample two-separated-SNP reference and coverage framework.
Replace only the raw artificial A BAM in a new scratch output directory: retain
14 Q40 left-cluster reads with 12 REF and 2 ALT observations, preserving both
strands and original geometry; retain its full right-cluster reference evidence.
The original locked BAM is never overwritten, and both original/new hashes are
recorded. The second SNP keeps its original strong contributor B. Other samples
remain actual covered reference or no-read controls. Thus **each site has exactly
one contributor**, with no additional ALT track and no forged gVCF/source header.
The GQ35 second weak contributor from the preceding multi-contributor experiment
is not part of this new acceptance; that blocked experiment remains preserved.

For six and twelve samples, two input orders independently run Broad GATK 4.7.0.0
and installed Rust from BAM through HaplotypeCaller, CombineGVCFs and independent
GenotypeGVCFs. Both use the same reference and scientific arguments; Rust adds its
existing explicit experimental/mode/count flags and runs with empty PATH. Each
implementation consumes only its own intermediate files. No oracle supplies Rust
calculations. Exact commands and hashes are in the reports.

## Observed complete-row result

All per-sample Caller data rows match, including the weak sample's 26 gVCF rows.
Both orders of both cohorts have **33 matching merged data rows and 2 matching
final rows**. Every data column, INFO entry/order and complete sample field is
compared, not just GT or exit status. Runtime/provenance headers are not asserted
byte-identical. HTSlib independently reads the plain outputs and sample headers;
this is not compressed-output or CSI acceptance.

At the weak site, the Caller produces GT0/1, AD12,2,0, DP14, GQ47 and
PL47,0,495,84,501,585. Final sample fields are
`0/1:12,2:14:47:47,0,495`; covered reference is distinct from `./.` no coverage.

| Samples | Site | No-call samples | QUAL | AC/AN | MLEAC/MLEAF | QD | ExcessHet |
|---|---:|---:|---:|---|---|---:|---:|
| 6 | 675 | 1 | 37.75 | 1/10 | 1/0.100 | 2.70 | 0.0000 |
| 6 | 1475 | 2 | 456.80 | 1/8 | 1/0.125 | 19.03 | 0.0000 |
| 12 | 675 | 3 | 36.76 | 1/18 | 1/0.056 | 2.63 | 0.0000 |
| 12 | 1475 | 4 | 455.50 | 1/16 | 1/0.063 | 18.98 | 0.0000 |

The table is observed output, never constants in runtime or test generation.
Broad emits **no InbreedingCoeff value in any of these final records**. Rust has
the same absence. This verifies field presence parity only, not that annotation's
numerical implementation. The previous twelve-sample multi-contributor value
`-0.1764` remains separately unverified and is not silently borrowed here.

Each new cohort passes the existing 18 malformed-input/mode/overwriting checks.
They include damaged source/REF/END/PL/phase, conflicting contributor/coverage,
wrong count and count13, compression/bundle refusal, missing explicit modes and
existing output preservation. Failed commands create no output; existing hashes
are unchanged. Driver syntax and mutually exclusive weak-mode checks pass.
Runtime and installed binary are unchanged from the already checked b086a0dd line;
no new cargo/Clippy execution is claimed for this script-only increment.

## Reproduce

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --sample-count 6 --weak-single-contributor \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-bounded-genotype-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/weak-single-six-replay
```

Repeat with12 and a new output directory. This is acceptance mode, not diagnostic
mode: a command failure or row mismatch aborts; `acceptance_complete=true` is set
only after comparison and negative checks. Missing or hash-mismatched artificial
prerequisites fail. Fixture BAM/FASTA and Java binaries remain local and are not
included in the patch.

- [Six-sample exact evidence](weak-single-6-results.json)
- [Twelve-sample exact evidence](weak-single-12-results.json)
- [Hashes and durations](weak-single-manifest.json)

Remaining boundaries: only this bounded plain diploid two-SNP, single-contributor
profile is accepted. No multi-contributor expansion, near-flat genotype claim,
additional alleles/events, changed confidence threshold, compression, CSI or
production/general GATK compatibility claim. No push, upload or deployment.
