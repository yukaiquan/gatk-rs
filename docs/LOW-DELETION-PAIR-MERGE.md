# Bounded diploid deletion pair: real Caller products into merge

This is a separate developer entry, not a change to default CombineGVCFs or the
existing three-sample 2/4/6 replay contract. It accepts exactly one validated
single-base nonrepeat heterozygous deletion producer and one covered diploid
reference producer on the same short reference/window. Sources are explicit;
unknown roles, no coverage at the deletion and other event layouts reject.

`deletion_pair_replay` regenerates each complete Caller product from its matching
BAM and audited reference and requires exact text equality. It retains bounded
BAM/gVCF snapshots and checks them again, plus reference Session stability,
before returning output. This is input-bound replay, not a signed identity claim
or protection against adversarial change-and-restore. Broad headers are never
invented. The merger reuses existing interval splitting and Number=G projection;
the new two-sample validator does not remove the old three-sample requirement.

## Actual evidence

Both existing artificial BAMs were run again through pinned Broad 4.7.0.0 Caller,
then Broad Combine in both orders. The independent Rust executables ran with an
empty PATH and received only original BAM/reference or real Rust gVCFs.

- Deletion Caller: 22 exact data rows; reference Caller: 20 exact data rows.
- DR and RD merge: each 23 data rows byte-identical to Broad, including INFO,
  AD/DP/GQ/MIN_DP/PL/SB, reference-block cuts and sorted sample columns.
- At the anchor, REF/ALT is TG/T. At the deleted base, the merged record contains
  `*,<NON_REF>`; no SNP substitution or arbitrary star passthrough is involved.
- The deletion contributor's six PL remain in star/NON_REF space. The reference
  contributor's three PL are projected through NON_REF to six values.
- HTSlib 1.21 reads both real Rust merged outputs and verifies those vectors.
- Both existing targets remain unchanged; false source, late END change, PL
  change, wrong BAM and truncated BAM all fail without publishing a target.

This is one artificial variant, two execution orders—not general deletion
compatibility. Headers have true Rust sources and are not byte-identical to
Broad. Final genotyping and CSI were not tested or opened in this increment.

## Reproduction

The original hash-locked artificial fixture, deletion BAM and reference-only BAM
are external prerequisites; no raw fixture is in the patch. Use new output paths.

```sh
cargo build --offline --locked --examples --bin gatkrs
python scripts/high_coordinate_mixed/build_deletion_pair.py \
  --fixture "$FIXTURE" --deletion "$DELETION_BASELINE" \
  --reference "$REFERENCE_BASELINE" --jar "$GATK_JAR" --output "$BROAD_PAIR"
python scripts/high_coordinate_mixed/check_deletion_pair.py \
  --fixture "$FIXTURE" --baseline "$BROAD_PAIR" \
  --bin-dir target/debug/examples --output "$REPORT"
# After generating the two real Rust Caller products:
PATH='' target/debug/examples/check_deletion_pair_merge_dev \
  "$FIXTURE/ref.fa" artificialHigh 900 1400 \
  deletion "$BROAD_PAIR/DEL.bam" "$REPORT/DEL.g.vcf" \
  reference "$BROAD_PAIR/D2.bam" "$REPORT/D2.g.vcf" "$NEW_MERGED"
```

Exact current oracle hashes are retained in deletion-pair-v1-sha256.json. A fresh
Broad run can differ in header timestamps/paths, so its builder records its own
hashes and commands. The checker reads oracle files only after Rust computation.

Strict all-target Clippy and formatting passed. Existing SNP replay retained
64 exact Caller rows, 31 exact merged rows per order and all final fields for two
orders, with its 11 negative checks. The default diploid Caller retained 22 exact
data rows and default-ploidy, geometry and no-clobber guards.

## Independent final genotyping (same two artificial samples)

A new pinned Broad 4.7.0.0 GenotypeGVCFs run on each saved Broad merge emits
exactly one final record at the deletion anchor. The pure spanning-star record
is not emitted. The already-existing Rust parser classifies that record as a
DeletionShadow, validates its upstream span and excludes it from concrete
variant calculation. No probability threshold or AF formula needed changing.

Both Rust orders now cold-run Caller and merge, then launch the existing field
example with a new narrow `--vcf-deletion-pair-v1` opt-in. This option first
checks the actual persisted merge against full input-bound Caller/merge replay;
it then reopens that same file for the existing independent parsing, AF,
automatic allele selection, conditional calls and annotation pipeline. Neither
Broad merged nor final files are inputs. Replay results are used for equality
verification, not to pass in-memory genotype evidence to the field calculator.
The persisted file is checked again before publication. Existing v1 and public
CLI admission remain unchanged.

Measured final values: QUAL=508.88, AC=MLEAC=1, AN=4, AF=MLEAF=0.250.
Reference sample GT=0/0 and PL=0,90,1313; deletion GT=0/1 and PL=517,0,516.
All other INFO/FORMAT values also match exactly. **Final data-row bytes differ
only in INFO key ordering**; this is not claimed byte-identical. Caller rows
(22/20) and both 23-row merges remain byte-identical. HTSlib 1.21 reads final
VCFs with one record and the original sample order. Changed PL, changed star,
false source and truncated merges reject without output; existing final targets
remain unchanged in both orders.

```sh
python scripts/high_coordinate_mixed/build_deletion_final.py \
  --fixture "$FIXTURE" --baseline "$BROAD_PAIR" --jar "$GATK_JAR" \
  --output "$BROAD_FINAL"
python scripts/high_coordinate_mixed/check_deletion_final.py \
  --fixture "$FIXTURE" --baseline "$BROAD_PAIR" --oracle "$BROAD_FINAL" \
  --bin-dir target/debug/examples --output "$NEW_REPORT"
# Actual independent genotyping entry (requires matching original inputs):
PATH='' target/debug/examples/check_mixed_fields_dev \
  --vcf-deletion-pair-v1 "$FIXTURE/ref.fa" artificialHigh 900 1400 \
  "$MERGED" deletion "$BROAD_PAIR/DEL.bam" "$DEL_GVCF" \
  reference "$BROAD_PAIR/D2.bam" "$REF_GVCF" "$NEW_FINAL_VCF"
```

Final oracle hashes are recorded in deletion-final-v1-sha256.json; regeneration
may change original Broad header timestamps. Strict all-target Clippy and format
checks passed. The existing mixed 2/4/6 SNP chain retained 64 exact Caller rows,
31 exact merge rows in each order, all final fields and its 11 negatives; default
diploid 22-row golden and its guards passed. This verifies one synthetic diploid
nonrepeat one-base deletion plus covered reference, not general indel calling,
polyploid deletion, production support, or BGZF/CSI final transport.
