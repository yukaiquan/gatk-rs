# Bounded per-sample SB to FS/SOR

This continues `eff3be07` in the offline partial-VCF example, not default CLI.
Both fields are independently **recomputed from original sample FORMAT/SB**.
No final Broad values, AD substitution, read reconstruction or GT-derived
strand guesses are used.

Pinned Apache-2.0 rule references:
[StrandBiasTest](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java),
[FisherStrand](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/FisherStrand.java),
[StrandOddsRatio](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.java),
[FisherExactTest](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/FisherExactTest.java).

The sample's four-cell total must exceed 2 for FS, 0 for SOR, before pooling.
SB presence, not called GT, controls eligibility. Four counts mean aggregate
REF-forward/reverse and ALT-forward/reverse, not per-ALT Number=R counts. The
GT-field API does not split star from other ALT counts. This entry requires all
real ALT indices retained, so it cannot infer strand counts after ALT removal.
No SB anywhere means unavailable annotations, omitted explicitly; present all-zero
SB is distinct and yields the corresponding zero table. Missing one sample's SB
is skipped exactly as the source API does, not silently imputed.

The independent module supports 1–3 samples and total raw counts <=200. Larger
tables reject; Broad's >400 normalization is not implemented or claimed. Checked
integer sums prevent overflow. Fisher uses two-sided hypergeometric probabilities
with the source's log-probability comparison tolerance; SOR adds one per cell.
There was no callable FS/SOR core in the restored source subset, so this bounded
module does not alter or replace old caller algorithms.

## Actual evidence

Eight pure numeric profiles, each biallelic and with extra star, give 16 actual
Broad annotator comparisons. Exact three-decimal output and missing-state match.
Profiles include absent/all-zero counts, support 2 versus 3, per-sample threshold
before pooling, symmetric and asymmetric counts, and total 200. The manually
checkable [10,0,0,10] table has two-sided p=2/C(20,10), FS=49.656 and SOR=4.796;
its multi-ALT/star API result is the same. These are numeric contexts, not new
biological files or general multi-ALT calling evidence.

Four independent VCFs / eight rows / 24 sample comparisons continue to match all
implemented fields through HTSlib 1.21. FS/SOR now match actual existing mixed
2/4/6 Broad final records too. Late malformed SB publishes no VCF; all SB absent
leaves both fields absent. Existing no-clobber, late MQ/rank-sum failure and
missing-parent checks pass. Five focused Rust tests including diploid gold and
strict Clippy pass.

Remaining INFO: **ExcessHet and QD**. Full annotations and general emission are
still incomplete. The next narrow candidate is QD's genotype/AD depth eligibility
and high-QD random branch, not simply QUAL divided by INFO DP. No new production,
real-sample, pathogen or public CLI support is implied.

## Reproduce

Use the pinned jar `$JAR`, existing hash-locked artificial `$WORK`, and fresh
report directories. The numeric verifier checks the jar hash before execution.

```sh
cargo build --offline --locked --example check_strand_dev --example check_mixed_fields_dev
python scripts/high_coordinate_mixed/check_strand.py --jar "$JAR" \
  --checker target/debug/examples/check_strand_dev --output "$NEW_NUMERIC_REPORT"
python scripts/high_coordinate_mixed/check_vcf.py --workdir "$WORK" \
  --checker target/debug/examples/check_mixed_fields_dev --output "$NEW_VCF_REPORT"
cargo test --offline --locked --lib sample_strand_bias
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo clippy --offline --locked --lib --tests --example check_mixed_fields_dev --example check_strand_dev -- -D warnings
```

All reports and old failures are preserved locally; the recovery patch contains
code/docs/tests, no raw fixtures. Default resource and source contracts stay intact.
