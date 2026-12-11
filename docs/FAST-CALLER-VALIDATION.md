# Development-only Caller reuse within one differential run

The existing `check_remote_reference_joint.py` accepts `--fast-callers` only for
its six/twelve-sample full-chain multi-contributor experiment. Default execution
still cold-runs every Caller for each cohort permutation. No runtime Rust code,
scientific calculation, product CLI, admission or resource guard changes.

Fast mode creates a fresh output directory and independently runs each Broad
4.7.0.0 and Rust Caller once per BAM. It compares complete data rows and exact
sample headers, records commands and SHA-256, marks files read-only, and checks
hashes before reuse, after each permutation, and after negative checks. Each
engine uses only its own files. Each permutation still starts its own Combine
and Genotype with distinct output paths. No files are borrowed from earlier
runs. Hashes protect against accidental mutation; they are not a security boundary
against an actor controlling this process. A missing or altered file fails.

## Measured acceptance

The artificial disjoint-contributor, two-distant-SNP case was run in four fresh
directories, sequentially on one machine, using the same unchanged installed
binary and Broad jar. Fast and cold reports have exactly equal comparison
objects: every Caller data row, both permutations of 33 merged rows and two final
rows, including INFO order and all sample fields. HTSlib/pysam sample headers and
per-stage data hashes were separately compared. All cached full-file hashes
remained unchanged. Runtime metadata may differ across independent Caller runs;
no cross-run complete-file equivalence is claimed.

| Samples | Cold Caller starts, both engines | Fast Caller starts | Cold elapsed | Fast elapsed | Negative checks |
|---|---:|---:|---:|---:|---:|
| 6 | 24 | 12 | 25.35 s | 15.92 s | 13 |
| 12 | 48 | 24 | 42.78 s | 25.75 s | 18 |

Positive downstream starts stay at four Combine and four Genotype per run.
Including negatives and the direct existing-output probe, total process starts
are 45 versus 33 for six samples, and 74 versus 50 for twelve. `startup_counts`
counts launches through `run`; the pre-existing direct no-clobber subprocess is
one additional Rust Genotype launch, explicitly recorded in the summary.
These are single-run wall-clock observations, including setup and negative tests,
not a benchmark or a claim about production workloads. Final acceptance of a new
scientific scenario still requires default cold mode.

Evidence: [compact results and hashes](fast-caller-validation-results.json).
Full local commands, stderr, compared rows and per-file hashes remain in each
output directory's `results.json`. Source fixtures, binaries, raw BAMs and the
Broad jar are not distributed with this change.

## Reproduce

Use the retained fixture/tool prerequisites described in
[BOTH-SITES-MULTIPLE-CONTRIBUTORS.md](BOTH-SITES-MULTIPLE-CONTRIBUTORS.md).
From the repository, choose a new output directory each time:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
 --sample-count 6 --weak-high-quality --multi-contributor-joint --both-sites-multiple \
 --fast-callers \
 --case ../evidence/multisample-separated-v2 \
 --geometry ../evidence/separated-admission-replay-v2 \
 --binary ../install-multi-genotype/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/fast-callers-six-new
```

Repeat with 12, and repeat both without `--fast-callers` for cold acceptance.
The actual retained directory pairs are `fast-callers-six` / `fast-mode-cold-six`
and `fast-callers-twelve` / `fast-mode-cold-twelve` under `../evidence`.
Check both `acceptance_complete` flags, exact equality of their `comparisons`
objects, identical negative-check names, and every cached SHA-256 against disk.

```sh
python scripts/high_coordinate_mixed/test_fast_callers.py
git diff --check
```

The focused control regression executes the actual driver's path/hash helpers
and proves cold paths remain permutation-specific, fast paths remain engine-specific,
and alteration or deletion of a cached Caller fails. Existing scientific and
negative comparisons are retained without weakened tolerances. No additional
scientific compatibility is implied by this development mode.
