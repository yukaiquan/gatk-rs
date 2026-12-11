# Offline AD depth cleanup

Starting at `a40a8bfa`, eight sample comparisons failed only because missing AD
was not recovered. The fix is restricted to the offline final-field report;
all default command admission and existing source/reference guards are unchanged.

Apache-2.0 GATK 4.7.0.0
[GenotypeGVCFsEngine.cleanupGenotypeAnnotations](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java)
first chooses MIN_DP over DP. Existing AD remains unchanged. Missing AD becomes
an allele-width vector with depth in REF and zeroes elsewhere only for a variant
record with positive effective depth. This rule is not conditional on hom-ref
GT; it is annotation recovery, not new likelihood evidence. Missing or zero
coverage never creates AD. The narrow entry still emits its validated uncovered
sample as entirely missing, and never feeds synthesized AD back into AF or PL.

`DepthProbe.java` invokes the actual pinned static method through reflection.
Eight pure-memory cases exactly match DP and AD: existing AD, covered missing
AD, zero depth, absent depth, MIN_DP precedence, nonvariant, multiallelic star,
and heterozygous GT. Rust additionally rejects wrong AD cardinality and values
outside signed Java integer range rather than silently passing malformed data.

The hash-locked existing low-coordinate artificial records now have **zero
compared-field differences** across eight rows / 24 sample comparisons, including
all eight previously missing AD fields. Existing GT/GQ/PL/DP, REF/ALT, AC/AN,
MLEAC/MLEAF/AF and two-decimal QUAL remain matched. Nine focused Rust tests,
including diploid gold and threshold guards, and strict Clippy pass.

This is not full-record compatibility. Unimplemented INFO remains BaseQRankSum,
DP, ExcessHet, FS, MQ, MQRankSum, QD, ReadPosRankSum and SOR; header/filter writing
and general emission remain absent. No additional INFO was inferred from this
fixture. `full_record_match` stays false even when compared fields match.

```sh
cargo build --offline --locked --example check_mixed_fields_dev --example check_depth_cleanup_dev
python scripts/high_coordinate_mixed/check_depth.py --jar "$JAR" \
  --checker target/debug/examples/check_depth_cleanup_dev --output "$NEW_API_REPORT"
python scripts/high_coordinate_mixed/check_fields.py --workdir "$WORK" --jar "$JAR" \
  --checker target/debug/examples/check_mixed_fields_dev --output "$NEW_FIELD_REPORT"
cargo test --offline --locked --lib genotype_depth_cleanup
cargo test --offline --locked --lib called_frequencies
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo clippy --offline --locked --lib --tests --example check_mixed_fields_dev --example check_depth_cleanup_dev -- -D warnings
```

Use the same pinned jar and preserved `low-mixed-acgt` fixture described in
[MIXED-FINAL-FIELDS.md](MIXED-FINAL-FIELDS.md). No BAM/Caller runs, new biological
fixtures, public flags, uploads or remote writes are needed for this regression.
