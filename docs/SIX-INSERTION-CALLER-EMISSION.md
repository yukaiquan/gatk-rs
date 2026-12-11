# Isolated absolute six-ploid insertion Caller

This continues `fedade7f16126acab77d232b9655ff5911174095`. It supports the
verified development-only balanced six-ploid, nonrepeat internal single-base
insertion contract. It does not change public CLI admission or add Combine /
Genotype support for this producer.

## Implementation and independently measured result

The original absolute BAM and CSI are read through the existing bounded adapter,
with one full streaming reference audit, BAM/CSI pre/post snapshots, exact REF
validation, full event padding and independently assembled event/read identities.
The new callback keeps both annotation and reference-confidence computation inside
that same checked Session. No shifted BAM, replacement short reference, Broad
record template, or oracle input is used by the Rust executable.

The shared six-ploid indel emitter now selects the verified event geometry:

- QUAL uses the existing AF calculation on actual NON_REF likelihoods with the
  indel priors. GT/GQ/AD/PL and informative read classification are unchanged.
- Rank sums, strand counts, raw MQ sum and DP come from the original reads and
  their actual allele likelihoods. Read-position annotation uses the original
  query length, including the inserted base, rather than a deletion-shaped read.
- M1IM inserts consume query bases only. Remove that inserted query base and its
  quality from the reference-aligned view; remaining exact-reference bases feed
  the existing six-ploid reference-confidence calculation. Only the anchor is
  excluded from reference blocks. A deletion still preserves its reference gap
  and excludes its full two-base REF span, through its original route.
- The existing block builder determines END, PL/GQ bands, median DP and MIN_DP.
  No position, probability, expected depth or oracle row is copied into code.

The first independently calculated row experiment matched **all 29 Broad
4.7.0.0 data rows byte for byte**: one variant and 28 reference blocks. In this
artificial test, the anchor is 536872081 T→TA; QUAL=510.04, GT=0/0/0/1/1/1,
AD=15,15,0, DP=30, GQ=8. All 28 variant PL values and seven PL values in every
reference block match. The block before the event ends at anchor−1 and the next
starts at anchor+1. The source is truthfully marked
`gatk-rust-absolute-six-insertion-development-v1`.

The comparison is against the hash-locked independent Broad run from the previous
stage's raw artificial BAM, not a newly rerun Java oracle or an oracle-derived
Rust input. Header/source text differs intentionally; exact equality concerns
all data rows, not whole Broad/Rust files.

## Reproduce the actual file entry point

From the repository, with the original local artificial fixture and locked
Broad baseline retained (raw data is not distributed in the patch):

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_six_insertion_emission.py \
  --fixture ../evidence/high-snp-port-v1 \
  --baseline ../evidence/six-insertion-boundary-v1 \
  --binary target/debug/examples/check_absolute_six_insertion_gvcf_dev \
  --output ../evidence/six-insertion-publisher-NEW
```

The script executes the Rust binary with empty PATH. Its signature is
`REF BAM INTERVAL NEW.g.vcf`. It writes plain gVCF through the existing
`write_new_file` protection, after all computation and stability checks finish.
It never silently overwrites an existing output. This is an isolated example,
not an installed public HaplotypeCaller option. The diagnostic rows example is
also retained for independent stage comparison.

The acceptance checks complete data rows, HTSlib parsing, 28/7 PL cardinalities,
continuous inclusive END coverage, anchor-only insertion span and existing-output
preservation. Separate corrupted BAM, malformed CSI, unsupported 2I geometry and
no-insertion controls must fail without publishing output. No new native CSI
output or downstream insertion chain is claimed in this stage.

## Regression and limits

Targeted existing high-coordinate deletion+reference, deletion+overlap SNP,
zero-coverage trio and dosage SNP trio are each replayed in one saved order.
Their native decoded full files remain unchanged; HTSlib queries and no-clobber
pass. Low-coordinate deletion and different-ALT final paths pass in both orders,
including original changed-data/source/receipt and late-input negative tests.
The reference-only producer remains unchanged.

Absolute-window, reference-confidence and four/six-ploid block tests are retained,
as are strict all-target Clippy, formatting and native publisher failure tests.
This does not establish arbitrary insertions, repeated/complex/multiple events,
other dosages, more samples, real samples, or general Caller compatibility.
The new producer remains outside downstream admission. Everything stays local.
