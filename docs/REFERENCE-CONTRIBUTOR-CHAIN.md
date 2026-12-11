# Covered diploid reference contributor in the development replay chain

This proves one new low-coordinate artificial cohort: D2 is entirely reference,
while the previous T4/H6 minor-ALT BAMs are preserved byte-for-byte. It uses the
same SNP and the same 900-1400 guarded request. New reference BAMs are generated
from artificial reads, never by editing gVCFs. Fixed Broad 4.7.0.0 actually ran
Caller for all three samples and Combine/Genotype for both DTH and HTD orders.

## Actual blocker and bounded implementation

The original Rust SNP caller rejected D2 with `require one or two active regions`.
That failure and absent output are saved. The active-region guard is unchanged.
Instead, the explicit replay producer now classifies diploid inputs by checking
all aligned bases against the fully read reference, then invokes the existing
reference-confidence BAM adapter only for nonempty, exact-reference single-M
inputs. This is evidence-based dispatch, not a fallback after a failed call.
The selected emitter still checks every record, sample/read group, sort order,
quality, geometry, reference identity and EOF. It computes reference likelihoods
and GQ bands from reads. No oracle values are used to construct output.

The replay-only reference adapter permits BAM reverse flag 16 as well as forward
reads, with stored bases already in alignment orientation. Other flags remain
rejected. Original public reference adapters keep their previous forward-only
contracts. Replay still requires the exact quiet/scan configuration, bounded
reference <=2000 bases and <=128 records, and all prior input-byte, snapshot,
reference-audit and publication guards. Real source is
`gatk-rust-reference-only-development`; byte-for-byte replay validates it rather
than trusting its label. No default CLI route changed.

## Actual results

* D2: all 20 reference-block data rows byte-identical to Broad.
* T4 and H6: 22 rows each byte-identical, for 64 Caller rows total.
* Each input order: all 22 merged rows byte-identical; independent Genotype reads
  the actual merged file and matches every final INFO and sample field with the
  unchanged 1e-5 numeric comparison via HTSlib 1.21.
* At the SNP, D2's merged PL expands to `0,90,1313,90,1313,1313`, with missing
  AD and MIN_DP=30. Final cleanup/calling yields GT=0/0, AD=30,0, DP=30, GQ=90,
  PL=0,90,1313. Final AC=3, AN=12, AF=0.250, MLEAC=3, MLEAF=0.250, QUAL=624.13.
  Raw MQ includes only the two actual variant contributors (216000,60), while
  final DP includes all three samples (90). No reference SB is invented.
* Final text still differs in INFO order/formatting; do not claim byte equality
  for final records or producer headers.

Late unsupported flag, late low quality and truncated reference BAM all reject
without output. Existing contract/source/version/sample/reference mutations,
missing products, late merged errors and no-clobber tests also pass. The old
balanced and non-balanced pure Rust chains each preserve their 66 Caller and
2x22 merged rows plus final fields. Default diploid 22-row golden comparison
and public 4/6 refusal still pass. Five reference-confidence and three AF tests,
formatting and strict all-target Clippy pass.

## Reproduce

```sh
# Build a new independent Broad baseline, not a Rust oracle substitute.
python3 scripts/high_coordinate_mixed/build_unbalanced_chain.py --fixture "$ORIGINAL_FIXTURE" --jar "$PINNED_GATK_4_7_JAR" --output "$NEW_BASELINE" --diploid-reference
cargo build --offline --locked --example check_rust_caller_product_dev --example check_rust_chain_merge_dev --example check_mixed_fields_dev
python3 scripts/high_coordinate_mixed/check_reference_contributor.py --fixture "$ORIGINAL_FIXTURE" --baseline "$SAVED_BASELINE" --bin-dir "$ABSOLUTE_EXAMPLE_BIN_DIR" --output "$NEW_REPORT"
```

The saved reference-contributor SHA manifest pins real BAMs and oracle outputs.
Fresh Broad headers contain timestamps, so do not silently replace saved hashes.
The general chain checker supports a separate explicit manifest for independent
new runs. Commands, pre-fix failure, reports and all generated files remain in
local evidence directories. No raw artificial fixtures are in the source patch.
See [RUST-CALLER-REPLAY-CHAIN.md](RUST-CALLER-REPLAY-CHAIN.md) for per-stage
commands and the input binding/non-authentication caveat.

Remaining scope: diploid exact-reference input only, no generic inactive-region
calling, polyploid pure-reference admission, indels, high coordinates, CSI bundle
or production support added. Low/zero-depth flank blocks are computed, but the
reference sample is covered at the SNP; this is not an uncovered-sample test.
Only local commits and restore material; no push/upload or real samples.

The separate uncovered-sample evidence and optional-annotation fix are in
[UNCOVERED-CONTRIBUTOR-CHAIN.md](UNCOVERED-CONTRIBUTOR-CHAIN.md).
