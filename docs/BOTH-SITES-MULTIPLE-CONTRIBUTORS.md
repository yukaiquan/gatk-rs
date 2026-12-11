# Disjoint same-ALT contributor sets at both distant SNPs

Test-only follow-up to local8e5a4b5b / remote35cdeae6. No Caller, Combine,
Genotype, AF, default, resource guard or runtime binary change. The previous
weak cohort had three ALT contributors at the first site and one at the second;
this test has two at each, with disjoint contributor sets.

The existing locked artificial reference and A/B/C BAMs are retained unchanged.
Additional artificial BAMs are freshly generated from their locked geometry,
not from VCF answers. The new weak right-site sample uses B's read geometry and
keeps12 REF/2 ALT Q40 reads at that cluster plus covered reference at the other;
the weak left-site sample similarly retains12 REF/2 ALT there. Other additional
samples retain deterministic reference-only coverage schedules. No gVCF line or
source marker is edited. Each engine independently starts at the raw BAMs and
produces its own Caller, merged and final files. All data are artificial,
nonpathogen; no species or real-sample tuning.

Direct BAM aligned-position counts independently confirm:

| Site | Contributors | Each support | Other evidence |
|---|---|---|---|
|675|A, synthetic03|12REF/12ALT; 12REF/2ALT|covered reference;12-sample zero controls|
|1475|B, synthetic04|12REF/12ALT; 12REF/2ALT|covered reference and real zero controls|

The sets are disjoint. Names select fixture construction only; runtime code has
no new name/position/expected-result branches. The script adds only the test
option `--both-sites-multiple`, requiring the already approved6/12 multi-contributor
experiment; no product CLI flag is added.

## Actual acceptance

Fresh Broad4.7.0.0 and the unchanged installed Rust run both sample permutations.
All Caller rows match, each merged output has33 exact matching data rows, and
each final output has2 exact matching rows, including INFO order and every sample
GT/AD/DP/GQ/PL. The weak contributions call0/1 with GQ47; zero-coverage samples
remain `./.`, while covered reference is0/0. HTSlib/pysam reads the plain files.

| Samples | Site | QUAL | AC/AN | MLEAC/MLEAF | QD | InbreedingCoeff |
|---|---:|---:|---|---|---:|---|
|6|675|498.06|2/12|2/0.167|13.11|absent|
|6|1475|502.10|2/8|2/0.250|13.21|absent|
|12|675|496.36|2/20|2/0.100|13.06|-0.1111|
|12|1475|499.32|2/16|3/0.188|13.14|absent|

These are measured results, not test/runtime constants. In particular AC2 versus
MLEAC3 at the twelve-sample second site is preserved, not replaced by a hard call
count. The original allele-frequency arithmetic required no change.
Six/twelve drivers pass13/18 existing negative/no-clobber checks. Elapsed29.77s and
47.09s are run durations, not performance claims. No scientific or admission
blocker occurred. The existing explicit plain contract and all unsupported event,
source, phase and size guards remain unchanged. No claim covers arbitrary events,
cohorts, compressed output or general GATK parity.

## Reproduce

Retained artificial fixture/tool files are prerequisites and not in the patch.
From source, use a new output directory:

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_remote_reference_joint.py \
 --sample-count 6 --weak-high-quality --multi-contributor-joint --both-sites-multiple \
 --case ../evidence/multisample-separated-v2 \
 --geometry ../evidence/separated-admission-replay-v2 \
 --binary ../install-multi-genotype/bin/gatkrs \
 --jar ../tools/gatk-package-4.7.0.0-local.jar \
 --output ../evidence/both-sites-six-replay
```

Repeat12. The driver verifies locked original BAM/reference/jar hashes and records
fresh BAM hashes, actual commands, all compared data rows and negative results.
Rust runs with empty PATH. Missing fixture files fail. The independent read-support
reports count REF/ALT directly via BAM aligned pairs at the locked sites and require
at least two disjoint contributor sets; no VCF is used in those counts.

Evidence: [six](both-sites-six-results.json), [twelve](both-sites-twelve-results.json),
[BAM counts6](both-sites-six-support.json), [BAM counts12](both-sites-twelve-support.json),
[hashes](both-sites-manifest.json). Only test code/documentation/reports change.
No Rust tests or Clippy rerun is claimed for this Python fixture-only increment;
the prior459-test and strict-Clippy results remain historical evidence.
