# Low-depth formal Rust SNP pair

The previous Caller fix (6fb7ec75) generated seven low-depth rows equal to Broad
4.7.0.0, but Combine rejected an obsolete normal-approximation precondition:
`max(REF_AD,ALT_AD) >= 10`. This increment updates only the Rust SNP producer
contract in `examples/native_combine_gvcfs_dev.rs`, reused by the formal command.
There is no new CLI switch and no change to joint likelihoods or annotations.

For both allele groups below 10, the merger now requires a SNP, all three finite
rank annotations, and absolute Z within the extreme exact mid-p bound derived
from the actual AD counts (allowing 0.0005 serialization rounding). It uses the
existing tested rank-sum kernel on separated integer groups to compute that
bound. This is a necessary range check, not proof of original read ranks: gVCF
does not retain those observations. Small-group indels remain rejected. All
existing positive depth, AD sum, SB partition, unique heterozygous PL minimum,
GQ-from-PL, INFO depth, allele count/frequency, raw MQ, source, reference and
QUAL-from-PL checks remain. Total depth stays capped at 128.

## Actual evidence

Same locked artificial four-read BAM (2 REF, 2 ALT), same covered reference
sample D2, reference and parameters; each implementation consumes only its own
persisted outputs. Fresh Broad 4.7.0.0 runs are an independent oracle. Installed
Rust runs with empty PATH using formal commands and existing experimental
`rust-pair` selection. In both A,D2 and D2,A input orders:

- SNP Caller: all 7 rows match; reference Caller: all 20 rows match.
- Combine: all 22 rows match, including reference-block splitting and END,
  no-call merged GT, per-sample AD/DP/GQ/PL and all annotations.
- Independent Genotype: the single complete data row matches: QUAL 66.91,
  AC=1, AN=4, AF=0.250, DP=34, QD=16.73; SNP GT=0/1, AD=2,2, DP=4,
  GQ=75, PL=75,0,75; reference GT=0/0, AD=30,0, DP=30, GQ=90,
  PL=0,90,1313. Every other INFO/FORMAT field is compared too.

Only INFO key order is normalized; no numeric tolerance or scientific field is
ignored. Row order and sample/contig headers are checked; runtime metadata and
producer strings intentionally differ. HTSlib reads every compared VCF.
Zero-depth reference blocks remain distinct from the covered reference track;
this experiment does not establish general no-call joint behavior.

## Reproduction

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo install --offline --locked --path . --debug --bin gatkrs \
  --root ../install-low-depth-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_low_coverage.py \
  --fixture ../same-alt-low --binary ../install-low-depth-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar --output ../evidence/low-input-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_snp_chain.py \
  --fixture ../same-alt-low --reference-sample ../evidence/reference-contributor-v1 \
  --binary ../install-low-depth-NEW/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --low-coverage-snp-bam ../evidence/low-input-NEW/low.bam \
  --output ../evidence/low-chain-NEW
```

The driver records exact execution arguments and logs. New directories are
required. The historical `--expect-low-depth-combine-rejection` option is only
for replay with the previous binary; it must not be supplied for this increment.

Negative tests independently alter rank magnitude, remove a rank annotation,
break AD/DP, set zero variant DP, truncate PL, or contradict QUAL. Every case
must reject without output. Existing targets remain byte-identical and late
truncation fails before publication. The asymmetric high-coverage two-order
three-step regression, flags/quality/mismatch negatives, targeted rank-sum tests,
strict all-target Clippy and format checks are retained. Evidence directories:
`../evidence/low-depth-merge-chain-v1`, `low-depth-merge-guards-v1`, and
`low-depth-merge-old-v1`; summarized results accompany this document. No raw
fixture or machine-specific command log is included in the patch.

This validates one artificial low-coordinate diploid single-SNP/reference pair
in the existing explicit experimental profile. It does not establish arbitrary
low coverage, low-quality/ambiguous calls, indels, polyploidy, compressed output,
or general GATK equivalence. Public defaults and other profiles are unchanged.
