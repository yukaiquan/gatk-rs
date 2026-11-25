# Actual CSI high-coordinate merge and independent genotype experiment

This internal experiment places a single artificial SNP at **536871169**, above
TBI's 2^29 coordinate range. The fully written reference has 536871424 bases,
537002513 file bytes and 537010176 allocated bytes. It is ordinary repeating
ACGT, not a biological sequence, sparse hole or translated prior result.
Generation streams roughly 1 MiB at a time, calculates M5, and writes FAI and
dictionary sidecars. Preflight observed 5.4 GiB free disk and about 9 GiB available
memory; the script requires at least twice the reference size free.

`run_high` and `genotype_high_file` reuse the audited session and existing merge,
parsing and inference kernels, under a separate internal one-contig contract:
length greater than 2^29 and at most 2^29+4096, with the SNP above 2^29. Existing
20–50 kb two-contig methods and every public CLI contract remain unchanged. The
other restrictions remain two samples, one heterozygous contributor, the known
five-row overlap shape and strict artificial schemas. This is not general
long-chromosome, multiple-variant or production acceptance.

## Actual execution

New, honestly marked hand-authored gVCFs feed pinned GATK 4.7.0.0 CombineGVCFs
and GenotypeGVCFs in both sample-input orders. No BAM or HaplotypeCaller is used.
Original commands consume plain gVCF and disable automatic indexing; this does
not demonstrate original GATK CSI consumption.

Rust merges those same inputs and writes native BGZF. `gatkrs IndexFeatureFile`
explicitly creates CSI. A **separate Rust process** then opens that file and CSI,
fully validates the reference layout/dictionary/M5, parses all merged evidence,
and generates the final row. It receives no source gVCFs, retained merge state
or expected output. Another independent run consumes the actual original plain
merged file. Rust runtime PATH is empty. The driver uses the existing Rust BGZF
writer, while Python/HTSlib only orchestrate and verify the test.

[Recorded evidence](artificial-high-coordinate-results.json):

- Both complete five-record merged outputs match fresh original data rows.
- Four complete final rows match original (two orders × two merged producers).
- Eight explicit-path HTSlib CSI queries match overlapping records and empty
  intervals, including an empty query across 2^29.
- Both default TBI attempts reject the coordinate and leave no `.tbi`.
- A late bad record produces no final output; an existing final file is unchanged.
- Previous 24/36 kb independent and combined regressions remain passing, as do
  664 Rust test invocations (six ignored), format and Clippy checks.

Headers retain honest producer-specific identity, so whole-file byte equality is
not claimed. CSI validation in the Rust reader is structural, not a proof of
index/data association, and it still scans the complete merged file. Reference
validation scans all 513 MiB in each independent process; subsequent REF access
uses true FAI offsets. There is no cross-process validation cache.

Observed release Rust merge/genotype times were about 2.0–2.3 seconds per process,
with sampled process peak RSS about 1.5–1.7 MiB. These are 50 ms `/proc` samples,
not guaranteed peak measurements, and were taken with warm filesystem caches
and concurrent regression work. Short index processes and build subprocesses
cannot be characterized by these measurements. Original JVM processes observed
about 272–291 MiB. No throughput or production memory guarantee follows.

## Reproduce

Requires the existing pinned original JAR, Java, cached Rust dependencies and
HTSlib/pysam test environment. The reference is real and consumes about 513 MiB;
use a new output directory, with at least twice that free space.

```sh
./scripts/cargo-local build --locked --bin gatkrs
upstream/csi-oracle-venv/bin/python scripts/artificial_high_coordinate_audit.py \
  --out tests/work/NEW-high-coordinate
```

The harness freezes numeric likelihood inputs independently of the oracle and
never reads expected rows to generate Rust output. Each subprocess has a
300-second budget; failures stop the run. Generated reference, outputs and build
artifacts are not committed. The initial test driver build requested an uncached
flate2 default backend; it was corrected to the repository's pinned pure-Rust
backend, without fetching dependencies or changing runtime algorithms.

This adds no default CLI option and touches no other project or previously
refused BAM, paired-call, multi-site or flat-terminal-block experiment. Existing
upstream attribution and licenses are retained.
