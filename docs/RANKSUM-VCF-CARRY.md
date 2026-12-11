# Validated rank-sum carry-forward in the offline VCF

This stage continues `b1bd62bb`. It adds exactly BaseQRankSum, MQRankSum and
ReadPosRankSum to the partial VCF example. All three are **source transfers**,
not statistics recomputed from genotypes or fabricated from Broad final output.
The existing hash-locked artificial combined gVCFs carry these scalar values.

Pinned Apache-2.0 source rules:
[GenotypeGVCFsEngine](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.java)
carries original attributes into the polymorphic result and invokes annotation
without read likelihoods;
[RankSumTest](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/RankSumTest.java)
returns no replacement annotation without observations. The pinned Java probe
actually invokes each of the three annotators with nominal 2/4/6-ploidy calls
and null likelihoods: all nine results are empty. This API check alone is not
a full-engine proof; the existing actual Broad final records supply that
fixture-level transfer comparison.

Only the three allowlisted scalar fields transfer. Finite numeric syntax is
validated, original numeric spelling is preserved, absent or dot-valued fields
remain absent, and duplicates/nonfinite/vector values reject. If a real ALT
(including star) was removed, nonmissing transfer rejects as unverified. Removing
NON_REF alone is the validated path. No generic INFO passthrough is introduced.

## Actual verification

Four standalone VCFs, eight rows and 24 sample comparisons pass the existing
HTSlib 1.21 read/rewrite and Broad field checks. All three new fields agree;
ReadPosRankSum includes a nonzero scientific-notation value. Existing DP/MQ,
QUAL, AF/MLEAF, AC/AN/MLEAC and GT/AD/DP/GQ/PL remain matched. Five focused Rust
tests including diploid gold and strict Clippy pass. Existing target preservation,
late MQ failure and missing-parent rejection remain. Added checks confirm late
NaN rank sum leaves no VCF and an omitted source ReadPosRankSum is not filled.

Remaining missing INFO: ExcessHet, FS, QD and SOR. These need numerical
annotation integration; they are not authorized as arbitrary passthrough. SB
counts are present for some input samples, making sample-qualified SOR/FS the
next small candidate, but thresholds and missing-count behavior need independent
verification. Rank sums cannot be recomputed when absent: this input has no
per-read quality observations. Missing raw MQ likewise remains a rejection,
not an inferred MQ. No statement of complete VCF/CLI or production compatibility.

## Reproduce

Use the same preserved `$WORK`, pinned `$JAR` and a fresh `$REPORT` directory.
The jar identity is the existing 4.7.0.0 SHA-256 recorded by prior oracle tools.

```sh
cargo build --offline --locked --example check_mixed_fields_dev
java -cp "$JAR" scripts/high_coordinate_mixed/RankCarryProbe.java
python scripts/high_coordinate_mixed/check_vcf.py --workdir "$WORK" \
  --checker target/debug/examples/check_mixed_fields_dev --output "$REPORT"
cargo test --offline --locked --lib narrow_vcf_info
cargo test --offline --locked --lib allele_frequency
cargo test --offline --locked --lib retained_mixed_calls
cargo clippy --offline --locked --lib --tests --example check_mixed_fields_dev -- -D warnings
```

Default commands, reference/input budgets, source guards and output publisher
are unchanged. No BAM/Caller execution or new biological fixtures are required.
