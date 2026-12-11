# Bounded small-sample RankSum and low-coverage Caller

This increment resolves the Caller rejection recorded at e1e0315f. It changes
`isolated_snp_annotations::rank_sum`, not a fixture-specific coordinate or depth
value. Both groups of size 1..9 use exact label assignments with averaged tied
ranks, half weight for the observed bin and a normal inverse transform. There
are at most 48,620 assignments (262,144 candidate bitmasks). Existing normal
approximation and total observation cap 128 remain unchanged. Integer doubled
ranks avoid histogram rounding. The numerical inverse is independently evaluated
by bisection and a convergent erf series; measured Z agreement tolerance is 1e-8,
not a claim of bit-exact floating arithmetic. Empty groups remain explicit Rust
errors; Broad numerical API returns NaN. No fabricated zero or omitted annotation
is substituted for an undefined group.

Rule reference: pinned [GATK 4.7.0.0 MannWhitneyU](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/utils/MannWhitneyU.java).
The installed jar, not a reimplementation, supplied the numerical oracle. Ten
nonempty cases cover no ties, partial/all ties, direction reversal, unequal sizes
and the extreme 9+9 tail; an empty group is also measured. See
`tests/oracles/SmallRankSumProbe.java` and `small-ranksum-results.json`.

The same artificial 2 REF + 2 ALT BAM now produces all seven Caller rows equal
to a fresh independent Broad run, including REF/ALT/QUAL/INFO/FORMAT and all
reference blocks (INFO order normalized only). SNP QUAL=67.64, GQ=75,
PL=75,0,75,82,82,163 and ReadPosRankSum=-0.674 match. HTSlib reads both files.
Runtime source/command metadata is not expected to match. No Broad product is an
input to Rust calculation.

Downstream is deliberately NOT declared compatible. In both sample orders,
Rust Combine rejects `Rust SNP producer annotation/depth bounds` and publishes
nothing; Rust Genotype cannot run on a missing merged product. Broad independently
runs both downstream stages. The test driver labels this expected boundary and
keeps `complete=false`. Do not bypass it by changing provenance. The next work
item is the independent low-depth producer/consumer contract, not more RankSum
threshold changes.

Reproduce from the source directory with existing locked artificial fixtures:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo test --offline --locked --lib isolated_snp_annotations
java -cp ../tools/gatk-package-4.7.0.0-local.jar tests/oracles/SmallRankSumProbe.java
../tools/cargo/bin/cargo install --offline --locked --path . --debug --bin gatkrs \
  --root ../install-small-rank-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_low_coverage.py \
  --fixture ../same-alt-low --binary ../install-small-rank-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/small-rank-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/reference-contributor-v1 \
  --binary ../install-small-rank-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --low-coverage-snp-bam ../evidence/small-rank-NEW/low.bam \
  --expect-low-depth-combine-rejection --output ../evidence/small-rank-boundary-NEW
```

All output directories must be new. Rust runs with empty PATH. Existing asymmetric
high-coverage formal three-stage regression passed both orders (22 Caller/22
merged/1 final rows), including no-clobber, truncated records, invalid read flags,
reverse mismatches and quality guards. Three targeted annotation tests and strict
all-target Clippy passed. This does not establish general low-coverage joint
calling, polyploid/indel compatibility or species-specific support. Raw BAM/FASTA
and machine-specific execution logs are excluded from the patch; evidence remains
local under `../evidence/small-rank-*`.

Follow-up: [low-depth Rust pair](LOW-DEPTH-RUST-PAIR.md) resolves the consumer
boundary for the same verified SNP/reference pair; the rejection above is
historical evidence from the previous binary.
