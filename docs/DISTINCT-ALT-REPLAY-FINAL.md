# Independent finalization of the distinct-ALT pair

Base `64e562ad75ab6286558f48dc3c913aeb803d8100`. This closes the fixed artificial,
nonpathogenic low-coordinate diploid pair through a separate development entry.
No public CLI, statistical formula, threshold or source label is relaxed.

## Input and implementation

`genotype_distinct` reopens the actual persisted Rust merged gVCF, captures its
bytes and the two original BAM/Caller receipts, and reruns the strict distinct
merge validation. Exact equality with the independent replay is required.
Inference then parses the originally captured persisted text with the private
two-ALT diploid output validator. Reference Session, reference bytes, both
BAM/Caller receipts and merged bytes are checked for stability before returning.
No Broad output is read by the Rust process or used to generate its fields.

The shared AF, automatic allele selection, conditional calls, allele counting,
PL/AD projection and INFO kernels already handle the verified case. No numerical
changes were needed. The isolated final header truthfully identifies the Rust
development producer. The output is plain VCF, published as a new file by the
existing no-clobber writer only after all validation and calculation succeeds.
The small-reference replay still uses existing independent audits; no single-scan
or high-coordinate performance claim is added.

## Actual comparison

The locked independent Broad 4.7.0.0 Caller -> Combine -> Genotype oracle was
created from the same original artificial BAMs in the preceding stage. Its hashes
are checked before comparison. Both Rust final records match every field,
normalizing INFO key order only. Broad does not unify ALT order in this fixture:

| Input order | Final ALT | ALT1 GT / AD / PL | ALT2 GT / AD / PL |
|---|---|---|---|
| ALT1,ALT2 | G,C | 0/2 / 15,0,15 / 581,626,1253,0,626,581 | 0/1 / 15,15,0 / 581,0,581,626,626,1253 |
| ALT2,ALT1 | C,G | 0/1 / 15,15,0 / 581,0,581,626,626,1253 | 0/2 / 15,0,15 / 581,626,1253,0,626,581 |

Each sample has DP30 and GQ99. In both orders QUAL=1146.52, AC=1,1,
AN=4, AF=0.250,0.250, MLEAC=1,1, MLEAF=0.250,0.250. MQ=60.00,
DP60, QD19.11, FS0.988, SOR0.724, ExcessHet1.7609 and all RankSum values
also match. These are measured results, not constants in runtime code.
HTSlib reads each independent Rust final file.

## Reproduce

```sh
cargo build --offline --locked --bin gatkrs --examples
PATH='' target/debug/examples/check_rust_distinct_final_dev \
  --rust-distinct-replay-v1 "$REF" artificialLow 900 1400 "$RUST_MERGED" \
  2 "$ALT1_BAM" "$ALT1_RUST_GVCF" 2 "$ALT2_BAM" "$ALT2_RUST_GVCF" "$NEW_VCF"
python scripts/high_coordinate_mixed/check_distinct_replay_final.py \
  --fixture "$DISTINCT_CALLER_EVIDENCE" --merge "$DISTINCT_MERGE_EVIDENCE" \
  --binary target/debug/examples/check_rust_distinct_final_dev --output "$NEW_ACCEPTANCE"
cargo test --offline --locked --lib distinct_tests
cargo test --offline --locked --lib mixed_af
cargo test --offline --locked --lib number_g
cargo clippy --offline --locked --all-targets -- -D warnings
```

The Caller evidence comes from `check_distinct_alt_callers.py`; merge evidence
comes from `check_distinct_replay_merge.py`. Runtime Rust inputs are its own
products and raw BAM/reference only. The comparison script verifies original
input/oracle hashes and actual Rust merge hashes. All new output paths must be
absent. Changed PL, duplicate sample header, late reference END, wrong BAM,
wrong Caller receipt and wrong interval fail without final output. Existing
outputs remain byte-identical. Invalid cohorts/ploidies/windows fail before
opening even a merged path.

Old low-coordinate mixed SNP/deletion and the high-coordinate native compressed
chain remain separate regression contracts. The latter's final decoded bytes
remain identical. Strict Clippy and existing numeric tests pass. Exact results
are in `distinct-alt-replay-final-results.json`; the local replay patch contains
no raw fixture data.

This acceptance is one two-diploid, same-position, different-ALT SNP fixture,
not arbitrary multiallelic cohorts or linked events. New CSI final output,
additional ploidies, allele pruning edge cases and production usage are not
validated here. Default parser admission still rejects two concrete ALTs;
only the input-bound isolated path uses the private validator. No push, upload
or deployment.
