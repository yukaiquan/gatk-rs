# Bounded high-coordinate six-ploid 2 bp insertion Caller

Base: `b1b3429175a60efdbba207b880b65e0773fe70f2`. Only the isolated Caller adapter
changes. No new public CLI, Combine/Genotype admission, formulas, probability
thresholds, reference budgets or compression behavior are introduced.

## Independent fixture and first rejection

The existing seeded artificial reference from the migration stage is reused with
its complete SHA-256 check. A new BAM uses read seed 713902, 15 staggered starts,
30 unpaired reads, MQ60/BQ40, 15 M2IM insertion reads and 15 reference reads. The
inserted two-base sequence is chosen from the actual flanks: its last base differs
from the anchor, its first base differs from the next reference base, and its two
bases differ. This restricts equivalent-shift/repeat contexts rather than silently
normalizing them. The measured event is G→GCA at
`syntheticMigration:536872645`, request 536872376–536872876.

Actual pinned Broad 4.7.0.0 HaplotypeCaller runs on that new original BAM and
reference. Its output is never a Rust argument. Before the change, Rust rejected
with `only full M or internal M1IM accepted` and published no gVCF. This was a
CIGAR admission stop, not a measured likelihood disagreement.

## Minimal implementation

The audited absolute adapter now stores the whole inserted sequence and accepts
only one internal insertion of length 1 or 2, alongside full M reads. It validates
the CIGAR/query length, actual reference-matching M sections, one consistent event,
reference-support reads, unique unpaired identities, all reads covering both
flanks and the original padding/window limits. The candidate from those checks
must still equal the event independently found by assembly. PairHMM and all
six-ploid likelihood/AF/rank-sum calculations are unchanged.

The event-window check uses the inserted sequence's last/first bases for the
left/right nonrepeat boundaries. Identical inserted neighbors, non-ACGT bases,
3+ insertions, missing context, multiple events and other CIGAR shapes still fail.
Reference-confidence preparation skips the actual 1–2 query insertion bases;
reference positions are unchanged. Only the anchor is occupied by the variant,
so neighboring reference blocks restart on the next reference base.

The same isolated source marker identifies the producer, but does not override
any downstream record contract. This stage does not test or admit 2I Combine or
Genotype. Existing downstream one-base checks remain unchanged.

## Reproduce locally

Use fresh directories and the preserved artificial migration reference:

```sh
# With the base build, captures Broad and the original 2I rejection.
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_two_base_insertion.py \
  --fixture ../evidence/insertion-portability-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --binary target/debug/examples/check_absolute_six_insertion_gvcf_dev \
  --output ../evidence/two-base-insertion-NEW

export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_insertion.py \
  --fixture ../evidence/insertion-portability-v1 \
  --baseline ../evidence/two-base-insertion-v1 \
  --bin-dir target/debug/examples --output ../evidence/two-base-insertion-acceptance-NEW
```

On a new build the fixture builder captures that build's actual behavior, rather
than pretending to reproduce the old rejection. The old result is retained with
its original commands/logs. To recreate the before/after comparison, use the base
build for the first invocation. Neither command overwrites an existing directory.
The checker verifies input hashes, compares the complete read-only Rust data-row
result first, and requests the gVCF publisher only after exact equality. It then
checks all rows again, HTSlib readability, 28 variant PLs, 7 PLs per reference block,
contiguous END coverage and anchor-only span. Rust runs with empty PATH.

Negative checks use a truncated BAM, invalid CSI, a wider unsupported 3I and an
existing output. The old one-base insertion regression's formerly unsupported
2I test is now explicitly 3I; a repeated two-base allele remains a unit-test
rejection. Window tests also cover boundary/padding, repeat-shift, invalid allele
and multiple-event rejection. Original one-base insertion and deletion Caller
suites retain exact Broad row comparisons and their own corruption guards.

This single new artificial case does not establish arbitrary two-base insertions,
repeat normalization, complex CIGARs, other doses, multi-event or production
calling support. Raw FASTA/BAM/oracle files are preserved locally outside the patch.

## Measured outcome

All 32 new data rows match Broad byte-for-byte (one insertion plus 31 reference
blocks). The variant has GT 0/0/0/1/1/1, AD 15,15,0, DP30, GQ8 and QUAL579.04;
all 28 PL values match. Reference blocks have seven PL values and continuous END
coverage around the anchor. The independent Broad run took 3.66 s, original Rust
rejection 40.16 s, new read-only row computation 43.40 s and complete publication
39.92 s. These are local wall times, not isolated performance benchmarks.

Truncated BAM, invalid CSI and 3I reject without output, and an existing output
is unchanged. Old one-base insertion/deletion each retain all 29 exact rows and
their previous whole-file hashes, with their negative suites passing. Strict
all-target Clippy, formatting and four absolute-window tests pass. See
[two-base-insertion-results.json](two-base-insertion-results.json). No downstream
or general two-base insertion compatibility is claimed.

Subsequent isolated downstream acceptance is documented separately in
[TWO-BASE-INSERTION-CHAIN.md](TWO-BASE-INSERTION-CHAIN.md); the historical Caller-only
scope and results above remain unchanged.
