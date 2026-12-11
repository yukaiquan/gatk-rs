# Offline mixed-ploidy combined reference-block parser

Starting commit: `b27508b8e940ea54aba00dc2ac2e66dc300ac87d`.
This is an internal parser and development entry point, not a change to
CombineGVCFs or GenotypeGVCFs admission, AF, or final genotype assignment.

## Actual change

`combined_block_input::parse` consumes the actual merged file independently of
Caller records. It reuses the per-sample FORMAT/Number=G model and an audited
`RecordWindow`. It returns typed records and sample evidence, preserving DP,
MIN_DP, GQ, AD, PL and the ploidy of no-call GTs. Ploidy must remain stable per
sample across the entire window. It does not collapse missing fields into zero.

The explicitly limited parser distinguishes:

- Reference blocks: single-base REF, only NON_REF, inclusive END. Positive-depth
  reference evidence requires positive MIN_DP and a reference-minimum PL vector.
- Uncovered evidence: DP=MIN_DP=GQ=0, all-zero PL and no positive AD. This is not
  generic missing evidence. Missing PL/DP/GQ and positive DP with zero MIN_DP are
  outside this tested internal contract and rejected.
- Variant rows: one concrete SNP or left-anchored deletion plus optional star and
  NON_REF. A deletion REF may span following rows; its traversal extent remains
  POS, rather than wrongly skipping every covered position.
- Deletion shadows: star/NON_REF rows must follow an actual supported deletion
  anchor. Per-sample positive star AD must agree with the active deletion span.
  Shadow state cannot silently continue past the deletion or cross a record gap.

The bounded contract is one contiguous ACGT window <=4096 bases, 1–3 samples,
ploidies 2/4/6, <=64 rows, <=128 header lines, <=65536 bytes per line, <=1 MiB
text, one concrete ALT per record, deletion REF <=9 bases, counts <=1,000,000.
Only the existing three-sample, three-base-deletion fixture is full-file oracle
proof; these defensive numerical bounds do not establish general acceptance.
Headers/provenance, every INFO annotation, symbolic allele inference, genotype
assignment and biological validity are NOT fully validated by this component.
The text must be obtained by an independently integrity-checked input layer
before any future production use. The example reads small plain text only.

## Reproduce the actual check

Use the existing `low-mixed-acgt` output from
[the preceding actual Broad run](LOW-COORDINATE-MIXED-TRANSPORT.md). No Broad run,
BAM processing or new fixture generation was needed in this stage.

```sh
cargo build --offline --locked --example check_combined_blocks_dev
python scripts/high_coordinate_mixed/check_blocks.py \
  --workdir "$WORK" \
  --checker target/debug/examples/check_combined_blocks_dev \
  --output "$NEW_REPORT_DIRECTORY"
cargo test --offline --locked --bin gatkrs combine_gvcfs::native::block::tests
cargo test --offline --locked --lib number_g
cargo test --offline --locked --lib mixed_ploidy_input
cargo test --offline --locked --lib reference::session
cargo clippy --offline --locked --lib --tests \
  --example check_combined_blocks_dev -- -D warnings
```

The regression script uses pysam/HTSlib to independently decode the four actual
Broad merged files. All 24 rows / 72 sample entries match in 864 report columns
(including names/positions/classification; not 864 independent biological values).
There are 24 reference-block entries (20 positive reference, 4 uncovered), 24
variant entries and 24 deletion-shadow entries. Each four-file checker run uses
one full reference audit. Original Broad files remain unchanged.

Ten copied-file negatives reject: END gap, overlap, outside-window END, orphan
star, omitted shadow, late changed ploidy with correctly resized PL, inconsistent
uncovered PL, missing MIN_DP, late row order and truncated PL. A preceding good
file plus a later bad file emits no partial success report; no VCF is produced.
The two existing diploid reference-block tests, eight Number=G tests, one FORMAT
test and six session tests pass, as does strict Clippy. These selected tests are
not a claim that all historical biological fixtures were rerun.

## Next boundary

Production `native-gvcf-oracle/block.rs` still requires diploid `./.` and exactly
three PLs. It was deliberately not modified. The offline parser now removes that
assumption in a separately tested path while retaining record coverage and shadow
state. Before production integration, remaining header/source validation and
per-sample mixed-ploidy AF qualification, NON_REF removal, annotations and final
GT selection must be proven against Broad. No AF calculation or final-output
comparison was run in this stage; parsing evidence does not establish either.
