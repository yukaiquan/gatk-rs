# Eight-sample two-SNP differential: Caller matches, Combine refuses

Base: `12ebe6028b5fa0d0723d445d372ce85240835689`.
This increment adds a reproducible synthetic differential and saves the first
installed-command boundary. It makes no runtime, AF, admission or default changes.
**Eight-sample joint genotyping is not supported or accepted by this result.**

## Inputs and independent execution

The same 2000-base artificial reference and positions 675 and 1475 are used.
A and B are the existing independently validated single-SNP plus distant-reference
Caller inputs; C is the existing left-only reference input. Additional BAMs derive
only geometry and qualities from the locked artificial A BAM; their bases are fetched
from the same artificial reference and each has an independent RG/SM and read label.
No gVCF records are rewritten or supplied from Broad to Rust.

| Sample | Left SNP | Right SNP |
|---|---|---|
| A | heterozygous | covered reference |
| B | covered reference | heterozygous |
| C | covered reference | uncovered |
| D | covered reference | covered reference |
| E | uncovered | covered reference |
| F | covered reference | uncovered |
| G | covered reference | covered reference |
| H | uncovered | covered reference |

Both orders, A-B-C-D-E-F-G-H and H-C-F-A-G-B-E-D, independently ran every
Broad 4.7.0.0 Caller, Combine and Genotype command. The installed Rust Caller ran
on each original BAM with an empty PATH, followed by its Combine command. Rust
Genotype was not run because Rust did not produce a merged input. No Broad merged
file was substituted to bypass this boundary.

## Observed results

All 16 Rust/Broad Caller data-row comparisons are identical, including INFO order,
reference block END, REF/ALT and all sample FORMAT values. Per-sample row counts
are 31, 31, 15, 29, 15, 15, 29 and 15. Headers' run metadata is not compared; sample
identity and HTSlib readability are checked.

Broad emits 33 merged rows and 2 final rows in each order; both final row sets agree.
At both sites it reports AC=1, AN=12, AF=0.083, MLEAC=1, MLEAF=0.083,
DP=144, QUAL=455.68 and QD=18.99. E/H are `./.` on the left and C/F
are `./.` on the right. Covered reference samples remain `0/0` with
AD=24,0, DP=24, GQ=72, PL=0,72,1074. The contributing sample has
GT=0/1, AD=12,12, DP=24, GQ=99, PL=465,0,465.
These are observations, not generated expectations in runtime code. In particular,
Broad QUAL differs from the five-sample result (456.29); copying that result would
be wrong.

Rust Combine exits with code 2 in both orders:

```text
ERROR: duplicate, excess or unsupported option value
```

The first rejection is the `--rust-cohort-size 8` parser: only 4 and 5 are accepted.
Neither Rust merged nor final output exists. The driver report explicitly records
`acceptance_complete: false`; `complete: true` means the diagnostic run finished.
It does not imply successful eight-sample Rust joint genotyping.

[Full evidence and commands](eight-remote-reference-first-boundary.json) contain
all input/binary hashes, independent oracle merged/final rows, Caller comparisons,
exit codes and first rejection. Local raw outputs and logs are preserved under
`$ROOT/evidence/eight-separated-before`. The differential took 34.64 seconds,
reported only as run provenance, not as a performance benchmark.

## Why removing the CLI check is insufficient

There are additional explicit boundaries in `merged_input::validate_cohort`
(four/five samples), the remote-reference source contract (three/five samples),
and `mixed_af` (general API at most three; dedicated five-diploid API exactly five;
private bounded implementation at most five). The validated remote-reference
coverage contract currently allows at most one uncovered sample per SNP; this
new case has two per SNP. The independent Genotype validator must preserve
sample-specific coverage across both sites before any wider AF path is admitted.

No eight-sample Rust AF calculation has run, so this evidence does not diagnose
an AF numerical discrepancy. The next implementation step is a bounded diploid
sample-list AF path plus independently checked per-site uncovered sets, followed
by reopening a genuine Rust merge and comparing all fields against this baseline.
It must retain zero-information likelihoods while excluding no-calls from AN;
changing a parser constant alone cannot establish this.

## Reproduce

Run from the source directory with the retained local tools and synthetic fixtures:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
  --eight-sample --record-blocker \
  --case ../evidence/multisample-separated-v2 \
  --geometry ../evidence/separated-admission-replay-v2 \
  --binary ../install-five-separated-final/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/eight-separated-replay
```

The output directory must not exist. Missing fixtures or mismatched locked input,
reference or jar hashes fail; the script does not silently reuse old Caller outputs.
The patch contains no raw BAM, FASTA or external jar. The existing three- and
five-sample modes and their negative checks remain available. Their fresh driver
regressions are recorded locally; the exact installed binary is unchanged from the
previous accepted runtime, including its two-sample behavior. Strict all-targets
Clippy passes. No production data, compression expansion, deployment or remote write.

Follow-up: [EIGHT-REMOTE-REFERENCE-COMBINE.md](EIGHT-REMOTE-REFERENCE-COMBINE.md) records the subsequently verified Combine-only extension; the original first-boundary evidence above is retained unchanged.

Subsequent final-calling acceptance: [EIGHT-REMOTE-REFERENCE-GENOTYPE.md](EIGHT-REMOTE-REFERENCE-GENOTYPE.md). The earlier boundary above is historical evidence, retained without rewriting its results.
