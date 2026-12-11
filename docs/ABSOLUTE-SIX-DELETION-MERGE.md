# Input-bound six-ploid absolute deletion/reference merge

Base `d6d5a88b3c05b8779fe97868a72a0e6017aa7690`.
This isolated development increment merges two real Rust Caller products in the
same previously locked artificial high-coordinate single-base deletion window.
No final Genotype, public CLI, or compressed merged output admission is added.

## Independent baseline

A new synthetic SIXREF BAM is generated directly from the existing artificial
FASTA with full 110M reads at the same staggered absolute starts; 30 reads,
BQ40/MQ60, covered at the deletion locus. It is not a gVCF edit or a Broad output.
The original SIXDEL BAM and reference hashes remain unchanged.

Pinned Broad 4.7.0.0 was actually run again on both original BAMs with ploidy 6,
then CombineGVCFs in both argument orders. Actual Rust Caller executions use the
same BAMs with empty PATH. Deletion Caller has 29 data rows, reference Caller 27;
both match their independent Broad Caller data rows byte for byte. Both Broad
merges have 30 rows. The raw BAMs, logs, commands and hashes stay in local evidence,
not in the source patch.

## Implementation and actual acceptance

`absolute_six_deletion_replay::merge` requires one deletion role and one covered
reference role, two samples, a bounded explicit window, and small plain product
files. It captures each original BAM/CSI/product and exactly replays each real
Caller against a shared audited reference Session. Only exact full product byte
equality and the corresponding genuine Rust source marker allow parsing.
After calculation the reference Session and all three files per sample must
still agree with their original state. This is input-bound replay, not a
signature/authenticated author claim and not trust in a producer name.

The existing deletion-pair merger is parameterized by verified ploidy 2 or 6.
Its original diploid path is retained. The new private six-ploid path requires
exactly the two supported source types, checks each record's actual ploidy,
one deletion, and covered reference evidence. Shared interval segmentation,
reference validation and Number=G remapping remain the algorithms used; no
new coordinate, sample-name or expected-row special case is added.

Both Rust merge orders match all 30 Broad data rows byte for byte. The merged
sample columns are sorted consistently. At anchor 536872081 the actual deletion
allele is retained; at 536872082 it becomes `*,<NON_REF>`. Both samples have six
no-call alleles in the merged GT (these are gVCF merged fields, not final calls).
The deletion contributor's 28 PL values retain their matching star semantics;
the covered reference contributor's 7-value reference PL expands to 28 values
through the existing NON_REF map. DP, AD, GQ, MIN_DP, SB, INFO and every reference
block boundary also match. HTSlib independently reads the plain merged products.
Each merge checks exactly one complete reference audit.

Negative checks include altered source, late END, wrong BAM/product association,
duplicate role, wrong window/reference and existing output. They must fail
without a published result; existing target bytes remain unchanged. The original
Caller still rejects complex/repeated/adjacent deletion inputs. Regression runs
retain the old diploid deletion merge/final chain, distinct-ALT final orders and
high-coordinate native compressed SNP chain, plus strict Clippy and projection
unit tests.

## Reproduce

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/build_absolute_six_deletion_pair.py \
  --fixture "$HIGH_FIXTURE" --deletion "$DELETION_BASELINE" \
  --jar "$GATK_4700_JAR" --bin-dir target/debug/examples --output "$NEW_BASELINE"
PATH='' target/debug/examples/check_absolute_six_deletion_merge_dev \
  "$HIGH_FIXTURE/ref.fa" artificialHigh 536871812 536872312 \
  deletion "$DELETION_BASELINE/SIXDEL.bam" "$NEW_BASELINE/SIXDEL.rust.g.vcf" \
  reference "$NEW_BASELINE/SIXREF.bam" "$NEW_BASELINE/SIXREF.rust.g.vcf" \
  "$NEW_MERGED_GVCF"
python scripts/high_coordinate_mixed/check_absolute_six_deletion_merge.py \
  --fixture "$HIGH_FIXTURE" --deletion "$DELETION_BASELINE" \
  --baseline "$NEW_BASELINE" --binary target/debug/examples/check_absolute_six_deletion_merge_dev \
  --output "$NEW_ACCEPTANCE"
cargo test --offline --locked --lib absolute_six_deletion_replay
cargo test --offline --locked --lib absolute_window
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --all-targets -- -D warnings
```

The original external local fixture and its regeneration are documented in
`ABSOLUTE-SIX-DELETION-BOUNDARY.md`. New directories/files must not exist.
The verification script hashes actual inputs and independent oracle products;
Broad merged data is never passed to the Rust inference process.

Scope remains one artificial nonrepeat 1 bp deletion, balanced six-ploid variant
and covered six-ploid reference, plain output. Final joint calls, AC/AN/QUAL,
merged BGZF/CSI, other dosages/events/queues and production workflows are not
accepted by this increment. No push/upload/deploy.
