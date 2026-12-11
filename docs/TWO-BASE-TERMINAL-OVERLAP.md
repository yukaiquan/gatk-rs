# Two-base deletion with a SNP at its terminal deleted base

Base: `c8f7492e11972abb0cc0d08404b402bbbac0ad2a`.
This is an isolated development path for two six-ploid artificial samples, not
public CLI or general overlapping-event support. No scientific formula changes.

## Independent evidence and first rejection

The existing hash-locked artificial nonrepeat 2D sample is retained. The new
sample uses the same staggered starts with full-match 110-base alignments and a
balanced SNP at the second deleted base. Every base comes from the artificial
reference except the deliberately introduced SNP; no Broad VCF is an input to
Rust. Broad 4.7.0.0 is rerun from both original BAMs and through Combine and
Genotype in both argument orders. The actual Caller reports the intended SNP;
its 30 rows and the deletion Caller's 36 rows equal the Rust Caller data rows.
The old merge binary rejects both orders with `one genuine deletion and one
genuine SNP product required`, leaving no target.

The minimal changes admit a one/two-base anchored deletion only when the SNP
occupies its terminal deleted base and matches that reference base. Exact
original-BAM Caller replay, per-sample six-ploid/AD/PL, reference integrity,
contiguous coverage and window checks remain. A SNP at the first base of a 2D,
3D, reference mismatch, wrong span and overflow remain rejected. The final
parser counts pure deletion shadows from actual REF length minus the independently
validated overlapping SNP; it does not guess shadow count from a test coordinate.

## Reproduce locally

Existing artificial fixtures and the pinned Java jar are required; raw fixtures
are not in the patch. Missing or hash-mismatched material is an error. Use fresh
output directories (the builder retains both old rejection and new success).

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_two_base_overlap.py \
  --fixture ../evidence/insertion-portability-v1 \
  --deletion ../evidence/two-base-deletion-v1 \
  --caller ../evidence/two-base-deletion-acceptance-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/two-base-overlap-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_overlap.py \
  --fixture ../evidence/insertion-portability-v1 \
  --deletion ../evidence/two-base-deletion-v1 \
  --caller ../evidence/two-base-deletion-acceptance-v1 \
  --baseline ../evidence/two-base-overlap-NEW \
  --bin-dir target/debug/examples --output ../evidence/two-base-overlap-check-NEW
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --check
../tools/cargo/bin/cargo test --offline --locked --lib overlap_tests
../tools/cargo/bin/cargo test --offline --locked --lib deletion_tests
../tools/cargo/bin/cargo test --offline --locked --lib bounded_caller::absolute_window::tests
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_aggregate_high.py \
  --fixtures .. --bin-dir target/debug --output ../evidence/overlap-old-NEW
```

Rust binaries run with empty PATH. They consume real Rust Caller products and
reopen their own persisted merge; reference audit count must be one per successful
request. The checker compares every merged data row exactly and every final field,
normalizing INFO key order only. HTSlib reads the new plain VCFs; this stage does
not establish new 2D-overlap BGZF/CSI output or random-query coverage. The old
aggregate separately checks previously validated native CSI chains using saved
Broad comparisons and original-input Rust replay, not a fresh Java run.

## Deleted-position semantics

For this independently generated fixture, anchor 536872648 is CAT→C. At 536872649
only the intermediate merge carries `*,<NON_REF>`: sample B is reference there.
At 536872650, B's actual T→A SNP produces merged `A,*,<NON_REF>` and 84 PL entries
per sample. The final record keeps `A,*` and 28 PL entries per sample, together
with the separate deletion anchor. No separate final record is emitted for 536872649.
These coordinates and field values are evidence, never runtime selection rules.
The complete observed rows and hashes are in the adjacent result JSON.

Remaining limits: two six-ploid samples, verified nonrepeat bounded 1–2 bp deletion,
one independently validated SNP at its terminal deleted base, and the original
small audited window/read geometry. No first-base 2D SNP, 3D, repeats, arbitrary
complex CIGAR, larger cohort or public CLI expansion is claimed. Existing genuine
producer checks and publication guards are retained; changed producer, late
truncation, unsupported original BAM and existing destination are negative cases.

## Completed acceptance (2026-12-11)

Both orders pass all 38 merged data rows and both final records. At the final
SNP, both samples have 28 PL values after removing NON_REF; the deletion sample
uses star index 2, the SNP sample index 1. Final AN=12 at both sites; anchor
AC=3, QUAL=574.36; SNP AC=3,3, QUAL=571.99. Full GT/AD/DP/GQ/PL, all INFO,
REF/ALT, coordinates, FILTER and reference-block END are checked, not just these
summary values. Merged rows match byte-for-byte; final comparison permits only
INFO key order, with no numeric tolerance. Sample names/order, contig dictionary
and lengths, and FORMAT Number/Type also match. Header source/version, run dates,
command lines and descriptive prose remain genuinely Rust-specific, not copied
from Broad. These are not whole-file equivalence claims between implementations.

The resumed run reran both Broad Callers and both-order Broad Combine/Genotype
from the original BAMs. All six fresh outputs have the same data rows as the
locked baseline. Both standalone Rust Caller commands were also rerun from raw
BAMs: 36 deletion rows and 30 SNP rows equal fresh Broad, and their complete files
equal the saved Rust inputs consumed by the new downstream tests. Runtime source
validation separately recomputes Caller/merge from original evidence. A first
manual Caller launch used a nonexistent executable name and produced nothing;
using the existing `check_absolute_six_deletion_gvcf_dev` resolved that tooling
error without changing inputs.

Changed producer, late truncated merge and actual unsupported 3D BAM reject with
no target. Four existing-target checks preserve output bytes. Every successful
new downstream request reports one reference audit. New acceptance took 164.40 s;
six old native bundle regressions took 145.25 s. Old 2D/reference and 2I/reference
finals were separately replayed in both orders and remain whole-file identical
(each about 25 s). These old runs reuse frozen Broad comparisons; they do not
rerun Java. Timings overlap and are not isolated performance benchmarks.

Strict all-target Clippy, formatting and eight focused tests pass. See
[two-base-terminal-overlap-results.json](two-base-terminal-overlap-results.json)
for all observed event rows, negative errors, input/output hashes and timings.
Local full commands/logs remain under `../evidence/two-base-overlap-*-resume-v*`;
the interrupted December 9 directories remain untouched. Raw BAM/FASTA fixtures
and machine-specific command paths are excluded from the recovery patch.

Fresh standalone Caller invocation shapes (new output files):

```sh
PATH= target/debug/examples/check_absolute_six_deletion_gvcf_dev \
  ../evidence/insertion-portability-v1/ref.fa \
  ../evidence/two-base-deletion-v1/DELETE2.bam \
  syntheticMigration:536872376-536872876 DELETE2.NEW.g.vcf
PATH= target/debug/examples/check_absolute_hexaploid_dev \
  ../evidence/insertion-portability-v1/ref.fa \
  ../evidence/two-base-overlap-v1/SPAN2.bam \
  syntheticMigration:536872376-536872876 SPAN2.NEW.g.vcf
```

The public HaplotypeCaller/CombineGVCFs/GenotypeGVCFs CLI remains unchanged;
these runnable entry points are isolated development examples, not a claim of
general GATK compatibility or acceptance of real samples.
