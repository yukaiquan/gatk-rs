# Isolated high-coordinate six-ploid 2 bp insertion plain chain

Base: `65469fbd9079aa31e40ca2f573909c0a15d18a7b`. This extends only the
existing audited insertion development pair: one balanced six-ploid insertion
sample and one covered six-ploid reference sample. Public CLI, scientific
formulas, thresholds, resource budgets and compressed output are unchanged.

## Evidence and change

The artificial nonpathogenic migration reference and original INSERT2/MIGREF
BAM+CSI inputs are hash-checked against the previous stage. The known case is
G→GCA at syntheticMigration:536872645, within 536872376–536872876. Broad
4.7.0.0 HaplotypeCaller is independently rerun on both original BAMs, followed by
CombineGVCFs and GenotypeGVCFs in both argument orders. Broad output is used only
for comparison. Rust consumes its genuine saved Caller products and independently
replays their original BAM/reference inputs, then reopens its own persisted merge.

Before this change both Rust merge orders rejected `unsupported event` without
an output. Four insertion-only length checks still required ALT length 2. They
now allow anchored ALT length 2–3 (one or two inserted bases), matching the
already validated Caller adapter. No likelihood, AF, annotation or projection
calculation changed. Original-input replay still checks the event discovered by
assembly, insertion sequence and flanks, consistent CIGAR/sequence evidence,
reference integrity and the complete requested interval. A source label alone
never establishes validity. General/default parsers are unchanged.

The insertion occupies its anchor only; it must not create a deletion shadow or
star allele. Reference-block coverage resumes at the next reference base. A 3I,
unknown source, truncated merge or existing output must reject without publishing
or modifying the destination. Unsupported repeats, complex CIGARs, multiple events,
other doses and untested cohort shapes remain outside this acceptance scope.

## Reproduce

Run in the restored repository with preserved local artificial fixtures and the
pinned jar. Missing files or hash mismatches fail, rather than silently skipping.
Use a new output directory for every run:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_two_base_insertion_chain.py \
  --fixture ../evidence/insertion-portability-v1 \
  --insertion ../evidence/two-base-insertion-v1 \
  --caller ../evidence/two-base-insertion-acceptance-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/two-base-chain-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_aggregate_high.py \
  --fixtures .. --bin-dir target/debug --output ../evidence/old-chains-NEW
../tools/cargo/bin/cargo test --offline --locked --lib bounded_caller::absolute_window::tests
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --all -- --check
```

The driver invokes built executable development entries with empty PATH;
HTSlib only reads the resulting plain files. This stage does not add or test new
2I BGZF/CSI output. Existing aggregate regressions exercise their previously
accepted native bundles. The aggregate compares preserved independently generated
Broad results, not freshly regenerated Broad cases, and uses original-input
replay; the new 2I driver does independently regenerate all three Broad stages.
Raw artificial FASTA/BAM, oracle outputs and absolute-path command logs remain
local outside the patch. This is not general insertion or production support.

## Measured rows and fields

Both orders retain 32 insertion Caller rows and 28 reference Caller rows, compared
byte-for-byte with freshly generated Broad Caller. Each merge has 39 exact data
rows. Each final has one record, with every field matching Broad (only INFO key
ordering normalized). At 536872646 the merge resumes a reference block through
536872674 with seven reference PLs per sample; no star occurs in merge or final.
The final insertion span is the anchor alone, not the next reference base.

Final QUAL is 574.36; AC=3, AN=12, AF=0.250, MLEAC=3, MLEAF=0.250, DP=60.
Other INFO: MQ=60.00, BaseQRankSum=0.00, MQRankSum=0.00,
ReadPosRankSum=1.04, FS=78.896, SOR=5.545, QD=19.15.
The sample columns remain attached to their actual names in either order:

| Sample | GT | AD | DP | GQ | Complete final PL |
| --- | --- | --- | --- | --- | --- |
| INSERT2 | 0/0/0/1/1/1 | 15,15 | 30 | 8 | 585,38,8,0,8,38,585 |
| MIGREF | 0/0/0/0/0/0 | 30,0 | 30 | 24 | 0,24,53,90,143,233,1343 |

Caller QUAL remains 579.04, with the already verified 28 NON_REF-inclusive PLs;
this is distinct from final joint QUAL. All source, intermediate and final rows,
including original caller/merge AD and PL widths, are checked rather than just
these selected displayed fields. See the companion result JSON for full variant
rows, output hashes and individual wall times. Timings include full reference
auditing and concurrent old regressions; they are not isolated benchmarks.

Both complete orders and all three rejection checks pass in 315.54 s. Each
successful Rust merge/final reports one full reference audit. Existing destinations
remain byte-identical. The six old aggregate cases pass in 238.13 s, including
old insertion in both orders, deletion, overlapping SNP/deletion, dosage and
no-coverage chains, their CSI queries and failure guards. Four existing window
tests, formatting and strict all-target Clippy pass. Full results:
[two-base-insertion-chain-results.json](two-base-insertion-chain-results.json).
