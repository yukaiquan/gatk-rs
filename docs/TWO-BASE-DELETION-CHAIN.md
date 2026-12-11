# Isolated high-coordinate six-ploid 2 bp deletion plain chain

Base: `3dbc12643fe92bff8972cc141538a628a8e0ae99`. This stage accepts the already
validated nonrepeat 2D Caller plus one covered six-ploid reference in the existing
replay-bound development pair. Public CLI, likelihood/AF/annotation calculations,
resource budgets and compressed-output code are unchanged. The separate overlapping
SNP/deletion path is not widened.

## Independent before/after evidence

The artificial migration reference, DELETE2/MIGREF original BAM+CSI and genuine
Rust Caller products are hash-checked. Broad 4.7.0.0 is independently rerun from
both original BAMs, then its Combine and Genotype in both argument orders. Its
outputs are comparison-only. Rust reads its own genuine Caller files, replays
original BAM/reference evidence, publishes its merge, then independently reopens
that persisted merge for Genotype. Each command uses one streaming reference audit.

Before this change both merge orders rejected `one six-ploid single deletion plus
reference required` without output. There was no before-change final Rust record.
Broad produces 36 deletion Caller rows, 28 reference Caller rows, 48 merged rows
and one final record. At CAT→C anchor 536872648, each deleted base (536872649 and
536872650) has its own `*,<NON_REF>` merged record. Its deletion sample PL and AD
are projected onto the star; the reference sample's seven PLs are expanded to 28.
These shadow records do not become separate final variant records in this case.

## Minimal change and retained guards

The six-ploid deletion pair now checks REF length 2–3 instead of exactly 2; the
original anchored ALT and all provenance, per-sample depth/PL, coverage and original
Caller replay checks remain. The existing merge loop already walks actual REF
spans and performs Number=G projection; it is not duplicated or given fixed values.

Finalization counts shadow rows from the actual deletion REF length, restricted
to one or two deleted bases. Before that count, the parser has validated their
coordinates against the preceding deletion and each sample's star support, AD and
PL. This is not permission for arbitrary symbolic alleles or missing shadow rows.
The one-base diploid and the separate one-base overlapping-SNP profile are unchanged.
Three-base deletion inputs still fail original Caller replay. No coordinates,
sample names, doses or oracle field values are embedded in runtime code.

## Reproduce

Use a fresh output directory and the preserved artificial local fixtures:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_deletion_chain.py \
  --fixture ../evidence/insertion-portability-v1 \
  --deletion ../evidence/two-base-deletion-v1 \
  --caller ../evidence/two-base-deletion-acceptance-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/two-base-deletion-chain-NEW
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --all -- --check
../tools/cargo/bin/cargo test --offline --locked --lib deletion_tests
../tools/cargo/bin/cargo test --offline --locked --lib bounded_caller::absolute_window::tests
```

Missing or mismatched fixtures fail. The same checker on the base executables
captures their rejection rather than claiming a successful chain. On the new
executables, all merge rows must equal Broad byte-for-byte and every final field
must equal Broad, normalizing only INFO key ordering. The actual development
binaries run with empty PATH. HTSlib only reads plain VCF for this new case; no new
2D CSI output or random query support is claimed. Original local command logs may
contain machine paths and are not part of the patch. Raw fixtures are not packaged.

## Observed fields and boundaries

The merged anchor has REF=CAT, ALT=C,<NON_REF>, and no END attribute. The next two
positions have REF=A and REF=T respectively, ALT=*,<NON_REF>, no END, and DP=60.
Each sample has 28 PL values there. At 536872651 the merge resumes REF=G,
ALT=<NON_REF>, END=536872674; both samples have seven reference PLs. The complete
rows, including star AD and expanded reference-sample PL, are recorded in the
result JSON rather than replaced with a simplified prediction.

The final record has POS=536872648, REF=CAT, ALT=C, no END or extra star record;
its reference span ends at 536872650. QUAL=574.36, AC=3, AN=12, AF=0.250,
MLEAC=3, MLEAF=0.250, DP=60. Remaining INFO: MQ=60.00, BaseQRankSum=0.00,
MQRankSum=0.00, ReadPosRankSum=-8.100e-01, FS=78.896, SOR=5.545, QD=19.15.
All INFO values and serialization agree with Broad, allowing key order only.

| Sample | GT | AD | DP | GQ | Complete final PL |
| --- | --- | --- | --- | --- | --- |
| DELETE2 | 0/0/0/1/1/1 | 15,15 | 30 | 8 | 585,38,8,0,8,38,585 |
| MIGREF | 0/0/0/0/0/0 | 30,0 | 30 | 24 | 0,24,53,90,143,233,1343 |

This is joint final QUAL, distinct from single-sample Caller QUAL 579.04. The
result is restricted to the verified nonrepeat balanced-six-ploid deletion and
covered reference model, not general cohort, repeat, 3D, complex-CIGAR or multi-event
support. New 2D+overlap-SNP, public CLI and new compressed output remain unverified.

## Regression commands

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_insertion_chain.py \
  --fixture ../evidence/insertion-portability-v1 \
  --insertion ../evidence/two-base-insertion-v1 \
  --caller ../evidence/two-base-insertion-acceptance-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/old-2I-chain-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_aggregate_high.py \
  --fixtures .. --bin-dir target/debug --output ../evidence/old-aggregate-NEW
```

The 2I checker independently reruns Broad; aggregate checks use preserved Broad
oracles and original-input Rust replay, not newly generated Java results. Aggregate
covers six existing chains, including single deletion, deletion+overlap SNP,
insertion in both orders, dosage and no-coverage, with native CSI boundaries and
negative/no-overwrite checks. These old compressed-output checks do not establish
new 2D compressed-output acceptance.

## Acceptance result

Both orders pass all 48 raw merged rows and the complete final record, including
all sample fields and annotations. Both Caller products remain identical to fresh
Broad Caller rows (36 and 28). Truncated persisted merge, false producer and actual
3D BAM all reject without target output; existing destinations are byte-identical.
The initial saved 3D log has a legacy `bad-3I` label, but its command uses the real
`unsupported-3D.bam`; the reusable driver label is corrected. No test input was
substituted. All four successful downstream requests report one reference audit.

New full acceptance: 315.45 s; old 2I complete two-order chain: 320.82 s; six old
aggregate chains: 254.18 s. Runs overlapped and include full reference audits;
these are wall times, not isolated performance measurements. Strict all-target
Clippy, formatting and seven existing deletion/window tests pass.

Final Rust VCF SHA-256 (both orders):
`257336094357f74bdb69255b41e0e5496ffec1907a859f6538ca98e29a81a993`.
Merged Rust gVCF SHA-256 (both orders):
`3ab9f6cb82380126e3ac6d73b233cc1923a6f8d8a5dc467b90fd5ee023217b60`.
Full evidence: [two-base-deletion-chain-results.json](two-base-deletion-chain-results.json).
