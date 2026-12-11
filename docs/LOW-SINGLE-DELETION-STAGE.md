# Low-coordinate single deletion: numeric Caller stage

This development example does not emit VCF or change CLI admission. It runs the
existing bounded assembly and PairHMM, then the shared two-real-allele NON_REF
likelihood calculator. CIGAR describes the artificial input, not the likelihood.

The new artificial diploid fixture has 30 reads, 15 containing a one-base deletion
in non-homopolymer context. Broad 4.7.0.0 was independently run on that BAM. It
emitted 22 rows, including a TG/T event anchored at 1169. Rust independently
matched POS/REF/ALT, GT 0/1, AD 15,15,0 and all six PL
517,0,516,562,561,1123. Numeric GQ 516 caps to Broad's VCF GQ 99.
Matrix evidence count 30 equals DP in this fixture only; this is not a general
indel DP implementation.

Both the normal experimental HaplotypeCaller CLI and the replay producer still
fail with `one isolated SNP required`, without creating output. The first
unimplemented layer is indel annotation/reference-confidence emission, not this
fixture's assembly or likelihood. QUAL, INFO, all indel reference blocks and a
complete deletion chain remain unverified. Do not reuse SNP flanking blocks:
Broad's downstream blocks here have different PL and boundaries.

## Reproduction

Use the existing hash-locked artificial `same-alt-low` fixture, pinned Broad jar,
Python with pysam, and an offline Cargo installation. All output directories must
be new. No Broad gVCF is supplied to the Rust example.

```sh
cargo build --offline --locked --example check_deletion_likelihood_dev
python scripts/high_coordinate_mixed/build_single_deletion.py \
  --fixture "$FIXTURE" --jar "$GATK_JAR" --output "$BASELINE"
python scripts/high_coordinate_mixed/check_single_deletion.py \
  --fixture "$FIXTURE" --baseline "$BASELINE" \
  --bin-dir target/debug/examples --output "$REPORT"
```

The checker opens Broad output only after Rust exits. It also verifies malformed
BAM rejection and that the gVCF producer does not publish unsupported output.
Builder outputs contain exact command, Broad log and input/output SHA-256 values;
Broad header timestamps can differ on regeneration. Raw fixtures are not in the
recovery patch.

Validation: strict all-target Clippy and formatting passed; two NON_REF numerical
unit tests passed. The previous uncovered SNP three-stage regression retained
64 exact Caller rows, 31 exact merged rows per order and all final fields in two
orders (final textual formatting is not byte-identical). Its 11 negative cases
passed. The existing diploid Caller retained 22 byte-identical data rows and
no-clobber/default-ploidy/geometry guards. HTSlib 1.21 read both oracles/results.

Next implementation boundary: independently derive deletion-specific site
annotations and reference-confidence blocks before permitting gVCF publication.

## Follow-up: complete variant annotation row

`check_deletion_annotation_dev REF BAM INTERVAL` now independently returns the
single comparison row, not a VCF artifact. `deletion_annotations_dev` joins
assembled likelihood columns to actual read identities, validates full CIGAR
reference/query consumption and the one internal deletion, then computes strand,
base-quality, mapping-quality and nearest-read-end statistics. Anchor offsets are
mapped through CIGAR; read length is the query length, not reference span. All
reads must span the anchor and right flank and have informative likelihoods.

The concrete indel and NON_REF both use the already-derived indel AF pseudocount
0.00125 (reference 10), rather than the SNP prior 0.01. The ERC candidate row
retains NON_REF for AF and PL; this is not the final joint-call allele set.
The resulting QUAL 509.60, every INFO field (including ReadPosRankSum -4.666),
and all FORMAT fields exactly match the original Broad variant row. No expected
annotation values are imported by Rust. Existing AF/rank-sum/ExcessHet kernels
retain their Broad 4.7.0.0 Apache-2.0 attribution.

```sh
cargo build --offline --locked --examples --bin gatkrs
python scripts/high_coordinate_mixed/check_deletion_annotation.py \
  --fixture "$FIXTURE" --baseline "$BASELINE" \
  --bin-dir target/debug/examples --output "$REPORT"
```

**Still not a complete Caller result.** Broad has 22 data rows: the event occupies
1169–1170, the previous reference block ends at 1168, and the next starts at
1171. The existing Rust reference-confidence API requires prepared continuous
exact-reference reads. Passing the deletion query bases as a continuous read
fails that contract; dropping the deletion or substituting reference bases would
lose actual read/reference offsets and indel-informative suffix evidence. No
such substitution was implemented. Deletion-aware reference-confidence remains
the specific missing component; all 21 reference blocks still need independent
calculation and comparison before gVCF publication. In particular Broad's tail
block PL at 1200 is 0,81,1215, unlike an unchanged exact-reference flank.

The full producer continues to reject without a target file. Late BAM truncation
produces no partial comparison row. HTSlib 1.21 reads the complete original Broad
file; no fake VCF header was wrapped around the incomplete Rust output. Strict
all-target Clippy, formatting, five reference-confidence unit tests, rebuilt
SNP three-step/two-order regression with 11 negatives and diploid 22-row golden
regression passed. No downstream deletion or default CLI scope was opened.

## Follow-up: complete developer gVCF, same locked deletion

The reference-block blocker above is now resolved for this bounded artificial
case. `deletion_flanking_sites` validates reference-aligned reads with at most one
explicit gap at the independently assembled deletion. It excludes the anchor and
deleted base from reference rows, uses reference offsets for coverage and query
length for the secondary informative-tail bound, and ignores gap characters
when scoring shifted suffixes. It does not treat a gap as an M base. In this
strict exact-aligned flank contract baseline mismatch cost is zero, so the
suffix calculation reuses the existing bounded logic. Multiple gaps, unexpected
mismatches and malformed shapes are rejected.

Algorithm reference (Broad GATK 4.7.0.0, Apache-2.0):
[ReferenceConfidenceModel](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java),
particularly `calculateRefConfidence`, `readHasNoPlausibleIdealsOfSize`,
`calcNReadsWithNoPlausibleIndelsReads` and `getCigarModifiedOffset`.
The source was inspected; no Java results or oracle rows enter the Rust runtime.

Actual full comparison: **22 data rows byte-identical**, comprising 21 reference
blocks and one deletion. DP, MIN_DP, PL, GQ, inclusive END, REF and the gap between
1168 and 1171 all match. There is no invented record at deleted base 1170.
Headers have truthful Rust provenance and are not claimed byte-identical.

```sh
cargo build --offline --locked --example check_deletion_gvcf_dev
# Run the Rust computation with no Java/Python in PATH:
PATH='' target/debug/examples/check_deletion_gvcf_dev \
  "$FIXTURE/ref.fa" "$BASELINE/DEL.bam" artificialHigh:900-1400 "$NEW_GVCF"
python scripts/high_coordinate_mixed/check_deletion_gvcf.py \
  --fixture "$FIXTURE" --baseline "$BASELINE" \
  --bin-dir target/debug/examples --output "$NEW_REPORT"
```

This separate developer example snapshots bounded BAM/FASTA/FAI/dictionary
contents before and after calculation, then uses the existing no-clobber writer.
It is not authenticated provenance or protection against an adversary changing
and restoring bytes between reads. It leaves normal HaplotypeCaller and the
existing replay/merger source contracts unchanged. The old annotation-only
example remains available; the new complete source is
`gatk-rust-single-deletion-development`.

HTSlib 1.21 reads all 22 Rust records. Softclip-plus-deletion and late truncated
BAM both fail without output; an existing output remains byte-identical. Six
reference-confidence tests, strict all-target Clippy and formatting pass. The
rebuilt SNP chain retains 64 Caller rows, 31 merge rows per order and all final
fields for both orders, including its 11 negatives; the ordinary diploid Caller
still matches 22 data rows. No new Broad Caller run was needed: comparison uses
the hashed independent original run on the same BAM.

Still unverified/unopened: general indel geometry, repeats, multiple events,
polyploid deletion, this producer's downstream admission, and BGZF/CSI output.
No production or real-sample compatibility is claimed.
