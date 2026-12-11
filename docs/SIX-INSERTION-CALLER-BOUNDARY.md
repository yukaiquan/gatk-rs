# High-coordinate six-ploid insertion: numeric Caller milestone

Historical numeric milestone. The subsequent complete isolated Caller acceptance
is recorded in [SIX-INSERTION-CALLER-EMISSION.md](SIX-INSERTION-CALLER-EMISSION.md).

This is an isolated development diagnostic, not public HaplotypeCaller admission.
The original SNP producer continues to reject this input without publishing a file.
No Combine or Genotype insertion support is claimed.

## Independent experiment

Starting commit: `a515545877500c388d4aaba5c38d260bf316d2f2`.
The builder checks the existing artificial reference and pinned GATK 4.7.0.0 jar
SHA-256 before creating a new directory. It creates two original artificial BAMs
with CSI, 30 reads at 15 staggered starts, MQ60/BQ40. One has 15 internal M1IM
reads and 15 reference reads; the other has 30 reference reads. The inserted
base differs from both flanking reference bases. No Broad VCF is used by Rust.

Broad independently emits 29 insertion-sample gVCF rows (one variant, 28 reference
blocks), and 27 covered-reference rows. The existing Rust reference producer
matches all 27 data rows byte for byte. The original Rust SNP producer rejects:
`absolute window supports validated SNPs only`; no gVCF remains.

## Tested core change

The separate `diagnose_single_insertion` route checks one matching contig,
original absolute BAM/CSI geometry, a unique nonrepeat internal 1I event,
full M or M1IM reads only, both flanks, matching reference, no other mismatch,
unique unpaired read identities, and existing quality/window/read budgets.
It requires complete 75-base event padding, as the existing pinned event-window
implementation does for nonrepeating indels. The original BAM/CSI snapshots
and one full streaming reference Session audit remain in force.

CIGAR checks only admit the evidence: the existing assembler must independently
recover the exact event and read set. Existing PairHMM and six-ploid Number=G
compute the likelihoods. No scientific formula or production CLI was changed.

The numeric example emits a diagnostic TSV, never a VCF. Exact comparison:

| Field | Broad and Rust |
| --- | --- |
| POS / REF / ALT | 536872081 / T / TA |
| GT | 0/0/0/1/1/1 |
| AD / DP | 15,15,0 / 30 |
| GQ | 8 |
| PL | all 28 entries equal, zero integer tolerance |
| Full reference audits | one per Rust invocation |

A reference-only BAM is rejected with `insertion evidence missing`, no numeric
rows. Unit tests reject repeats, multiple events, wrong REF, insufficient padding,
boundary events and longer insertions; the old SNP-only gate still rejects indels.

**Not yet verified:** insertion QUAL/INFO emission, insertion-aware reference
confidence/block emission, or a complete Rust insertion gVCF. Broad's QUAL 510.04
is comparison evidence only and is not inserted into any Rust implementation.
The next step is to independently compute those fields and all 29 rows before
adding a development file publisher. There is no new downstream contract.

## Reproduce locally

Use a new output directory each time. Raw synthetic inputs and oracle outputs
remain local under `../evidence`; they are not included in the code patch.

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/build_six_insertion_boundary.py \
  --fixture ../evidence/high-snp-port-v1 \
  --jar ../tools/gatk-package-4.7.0.0-local.jar \
  --bin-dir target/debug/examples --output ../evidence/six-insertion-boundary-NEW
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_six_insertion_evidence.py \
  --fixture ../evidence/high-snp-port-v1 \
  --baseline ../evidence/six-insertion-boundary-NEW \
  --binary target/debug/examples/check_absolute_six_insertion_evidence_dev \
  --output ../evidence/six-insertion-numeric-NEW
../tools/cargo/bin/cargo test --offline --locked --lib absolute_window
../tools/cargo/bin/cargo test --offline --locked --lib number_g
../tools/cargo/bin/cargo test --offline --locked --lib mixed_af
../tools/cargo/bin/cargo test --offline --locked --lib development_csi_bundle
../tools/cargo/bin/cargo clippy --offline --locked --all-targets -- -D warnings
../tools/cargo/bin/cargo fmt --all -- --check
```

The checker launches Rust with empty PATH, compares only after Rust exits, and
checks hashes of saved artifacts. The original v1 evidence retains commands,
raw output, logs and hashes. The raw reference is streamed for hashing, not
collected as one allocation. These synthetic results are not general six-ploid
or real-sample compatibility evidence.

## Completed regression run

- Five absolute-window tests, nine Number=G tests, four AF tests and three native
  publisher failure tests passed; strict all-target Clippy and formatting passed.
- Low-coordinate deletion and different-ALT final tests passed in both orders,
  including changed PL/source/late END, wrong BAM/receipt, no-clobber and no output
  on rejection. The existing INFO-key-order-only distinction remains unchanged.
- Replayed one saved order each for high-coordinate deletion+reference,
  deletion+overlapping SNP, zero-coverage trio, and dosage SNP trio. Each native
  decoded full file equals its saved Rust file; HTSlib queries return each record;
  existing targets are rejected unchanged. Each command reports one audit.
  This is targeted regression, not a rerun of every historical order or fixture.
- Local reports: `../evidence/six-insertion-boundary-v1`,
  `../evidence/six-insertion-numeric-v1`, `../evidence/insertion-old-regressions-v1`,
  `../evidence/insertion-low-deletion-v1`, `../evidence/insertion-low-distinct-v1`.
