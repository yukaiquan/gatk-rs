# Formal Caller low-coverage differential

Starting at 668ac155, this test selects the earliest forward and reverse REF and
ALT observations from the hash-locked artificial A BAM (four total). It preserves
aligned bases, qualities, mapping qualities, CIGAR and positions. No real samples
or Broad VCF records generate the Rust input. Both installed formal commands use
identical reference, interval, ERC and default diploid parameters; Rust additionally
requires its existing experimental opt-in and runs with empty PATH.

Broad 4.7.0.0 succeeds with seven rows: six reference blocks and one SNP. At the
SNP: T -> A,<NON_REF>, QUAL=67.64, GT=0/1, AD=2,2,0, DP=4, GQ=75,
PL=75,0,75,82,82,163, SB=1,1,1,1. ReadPosRankSum=-0.674; BaseQRankSum and
MQRankSum are 0.000. The exact rows are retained in the accompanying JSON.
Covered blocks have DP=3 or 4; zero-coverage blocks have DP/MIN_DP/GQ=0,
PL=0,0,0 and Broad gVCF GT=0/0. That raw gVCF GT must not be interpreted as
independent evidence of a covered reference genotype or final joint calling.

Rust exits 2 without creating output: `rank sum requires nonempty groups and at
least one group >=10`. The first blocker is the explicit small-sample annotation
boundary in `src/isolated_snp_annotations.rs::rank_sum`; its normal approximation
is not a validated replacement for the missing small-sample branch. No guard or
calculation was changed. Thus Rust candidate emission, no-call semantics, PL and
reference blocks are NOT demonstrated equal for this input. Combine/Genotype
were not run on a missing Caller product. This is a successful differential
regression that preserves a known incompatibility, not a successful calling chain.

```sh
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_public_low_coverage.py \
  --fixture ../same-alt-low \
  --binary ../install-public-reference-strands-v1/bin/gatkrs \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --output ../evidence/public-low-coverage-NEW
```

Use a fresh output directory. The script verifies input/jar hashes, builds and
indexes only the artificial read subset, runs both Callers, saves exact commands
and logs, reads Broad output with HTSlib, checks its frozen complete data rows and
asserts the specific Rust rejection with no output. Initial run took 1.66 seconds.
Only runtime metadata is omitted from the scientific comparison. Raw fixtures and
machine-specific command logs are not included in the patch. Next implementation
step is an independently verified small-sample RankSum method, including ties;
merely dropping the minimum-size guard would not establish compatibility.

Validation: the fixed low-coverage differential reran in 1.53 seconds; the
existing asymmetric formal three-command chain passed both orders in 9.09
seconds, including existing-output and late-error rejection. Strict all-target
Clippy, cargo fmt and git diff whitespace checks passed. Product code unchanged.

The subsequent [small-sample RankSum increment](SMALL-RANKSUM.md) resolves the
Caller boundary. To replay this historical rejection use the original binary
and add `--expect-rank-rejection`; current binaries require exact Caller equality.
