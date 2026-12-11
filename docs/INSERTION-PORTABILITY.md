# Seeded migration of the existing isolated insertion path

Base: `28c83881ab3893204f199d54ac92eaa7ea0e44e3`.
This is a new, entirely artificial nonpathogenic fixture, not a restoration of an
old fixture and not production data. No new Rust command, input guard removal or
scientific formula was needed for the migration test. The test driver calls the
existing isolated Caller, Combine and final examples.

## Changed inputs and reproducibility

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_insertion_portability.py \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/insertion-portability-NEW \
  --reference-seed 912731 --read-seed 481903 \
  --contig syntheticMigration --anchor 536872645
```

A new 4,000-base pseudorandom local context uses reference seed 912731, with unique
15-mers. The high-coordinate background is a deterministic artificial ACGT repeat,
written in bounded chunks; it is not claimed to be a wholly random chromosome.
Read seed 481903 selects 15 staggered starts and synthetic read identities. Each
sample has 30 unpaired reads, MQ60/BQ40; the insertion sample has 15 insertion and
15 reference reads. Actual input names are MIGALT/MIGREF. The reference hash,
FAI/dictionary M5, BAM and CSI hashes are retained in the report.

The requested absolute interval is `syntheticMigration:536872376-536872876`.
The event is at 536872645, G→GC, with adjacent reference bases GA. This changes the
old contig, anchor, local sequence, inserted base, read geometry and sample names.
The driver refuses an existing output directory and requires at least 1.5 GB free
space. It streams reference generation rather than allocating a chromosome-sized
string. Raw fixtures stay outside the Git patch.

## Independent computation and stop conditions

The driver pins the existing Broad 4.7.0.0 JAR by SHA-256. It actually runs Broad
HaplotypeCaller on the new original BAMs, then requires one insertion at the
intended anchor and a reference-only second sample before trying Rust. Broad
Combine/Genotype run independently in both sample orders. Rust receives only its
original BAM/CSI/reference, then its own persisted Caller and merged products.
Oracle files are compared only after Rust returns, never passed as inference
inputs. Caller/merged data rows are compared literally; final fields normalize
INFO key order only. Commands, logs and per-stage timings are saved as each stage
finishes. A failure stops downstream processing and preserves its exact evidence.

The old helper's fixed reference SHA was a fixture-integrity assertion, not a
runtime restriction to that reference. Runtime source inspection shows checks of
actual dictionary, reference sequence, CIGAR/event agreement and original-input
replay, rather than old sample names, seed or coordinates. The new seed did not
require changing those checks. A reusable validation driver suffices; a new
production API would be unjustified.

## Remaining bounds

Existing limits remain: one balanced six-ploid nonrepeat 1 bp insertion,
covered-reference partner, one small absolute window, unique unpaired full M or
internal M1IM reads, one consistent event, both flanks covered and full event
padding. The insertion allele must differ from its two reference flanks. The
adapter retains its 128-read and 4,096-base reference-window limits; downstream
input/output budgets and complete streaming FASTA/FAI/dictionary/M5 checks remain.
No peak RSS was measured here; unchanged bounded code and chunked fixture writing
are not a measured whole-genome memory claim.

New-seed output is plain in this experiment. Old native BGZF/CSI behavior is
regressed through the unchanged six-case aggregate, not claimed as a new-seed
compressed-output test. No repeat indels, mixed events, arbitrary doses or public
CLI support are inferred from this single migration. No remote writes occur.

## Measured outcome

Both new Caller products matched all data rows (30 insertion, 28 reference).
Both input orders matched all 30 merged data rows and all fields of the one final
record (INFO key order normalized only). No identity rejection or algorithm
difference occurred. New independent Broad plus Rust work took 266.10
seconds; the parallel old six-case aggregate passed in 240.91
seconds. These are contended wall times, not isolated benchmarks. All six new Rust
commands also refused their existing output without changing bytes. HTSlib read
both new plain final files. Detailed measured fields and hashes are in
[insertion-portability-results.json](insertion-portability-results.json).
