# Restricted native compressed trio handoff

This development-only path connects the previously validated artificial high-
coordinate six-ploid trio: two separated SNPs, covered reference and a wholly
empty sample. Public CLI admission and scientific computation remain unchanged.
The actual prior native Rust Caller bundles are inputs; no Broad intermediates
or manual/external decompression enter Rust computation.

```sh
cargo build --offline --locked --examples --bin gatkrs
PATH='' target/debug/examples/check_absolute_empty_trio_merge_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" --csi \
  "$REF" artificialHigh 536871312 536872312 \
  snps "$TWO_BAM" "$TWO_BUNDLE/sample.g.vcf.gz" \
  covered "$REF_BAM" "$REF_BUNDLE/sample.g.vcf.gz" \
  empty "$EMPTY_BAM" "$EMPTY_BUNDLE/sample.g.vcf.gz" "$NEW_MERGE_DIR"
PATH='' target/debug/examples/check_absolute_empty_trio_genotype_dev \
  --output-csi-bundle "$PWD/target/debug/gatkrs" --csi \
  "$REF" artificialHigh 536871312 536872312 "$NEW_MERGE_DIR/sample.g.vcf.gz" \
  snps "$TWO_BAM" "$TWO_BUNDLE/sample.g.vcf.gz" \
  covered "$REF_BAM" "$REF_BUNDLE/sample.g.vcf.gz" \
  empty "$EMPTY_BAM" "$EMPTY_BUNDLE/sample.g.vcf.gz" "$NEW_FINAL_DIR"
```

`--csi` explicitly requires compressed merged and compressed Caller receipt
inputs for the new finalization route. It is independent of the output option.
Without either option the old plain behavior remains. The reused gVCF publisher
names the merge pair `sample.g.vcf.gz`/`.csi`; the final pair is `final.vcf.gz`/`.csi`.
Each directory is published atomically without replacing an existing target on
Linux. Private staging is removed on failure. Atomic visibility is not a claim
of power-loss durability or cross-platform publication support.

Genotype is a separate process, reading the actual persisted compressed merge
into an immutable bounded snapshot, fully decoding CRC/EOF and checking CSI
layout association. It independently replays all three original BAM/CSI-bound
Caller products using one shared audited reference Session, recomputes the
expected merge, and requires exact equality with the decoded persisted bytes.
The independently read bytes are then parsed and genotyped by the unchanged AF,
projection and annotation kernels. Caller snapshots are checked after final
rendering; the merged data and CSI are checked again as well. Both commands
perform exactly one full streaming reference audit each, not one per sample.

These are complete sequential reads with finite CSI record-span/chunk association.
They do not perform random-access merging, validate every CSI property, or prove
content identity from a same-layout external CSI. END is used for reference-block
span association. Exact replay adds content consistency, not an authenticated
producer signature. Existing 1 MiB and complete-window budgets remain unchanged.

## Reproduction

```sh
python scripts/high_coordinate_mixed/check_compressed_trio_chain.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --bundles "$NATIVE_CALLER_ACCEPTANCE" \
  --oracle "$LOCKED_BROAD_TRIO" --plain-merge "$PRIOR_TRIO_MERGE_ACCEPTANCE" \
  --plain-final "$PRIOR_TRIO_FINAL_ACCEPTANCE" --bin-dir target/debug/examples \
  --indexer target/debug/gatkrs --output "$NEW_ACCEPTANCE_DIRECTORY"
cargo test --offline --locked --lib absolute_empty_trio
cargo test --offline --locked --lib development_csi_bundle
cargo test --offline --locked --lib mixed_af
cargo clippy --offline --locked --all-targets -- -D warnings
```

Frozen artificial inputs and prior comparison artifacts are external prerequisites,
not included in the patch. Three sample permutations run separate native merge
and finalization commands with empty PATH. The whole decoded merge must equal
old Rust plain output and all 41 data lines must equal Broad. The final whole
file must equal old Rust plain output; both records must match Broad in every
field (INFO key order only normalized), including six no-calls and AN=12.

HTSlib only reads already generated native outputs: POS/END endpoints, adjacent
bases, reference-block interiors, cross-boundary intervals, the between-SNP gap,
outside-window ranges and the whole window. BGZF EOF is checked. Merge and final
publication each have two concurrent contenders with exactly one complete winner.
Existing outputs are unchanged. Swapped merged CSI, bad CRC, missing EOF, wrong
merge receipt, wrong window and index-stage failures must not publish outputs.
The same publisher's partial-write/partial-sidecar fault tests apply. Old plain
trio, old compressed-input pair and low-coordinate SNP/deletion are regressions.

This closes only the stated artificial development chain. It does not establish
arbitrary cohorts, complex events, real crop workflows or production compatibility.
