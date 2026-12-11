# Third six-ploid empty sample: Caller increment and downstream boundary

This is a partial stage after 85aeece8, not a completed three-sample Rust chain.
The new artificial BAM has one declared contig and one RG/SM (`EMPTY6`), zero
alignment records, a real CSI, and the same audited >2^29 reference/window as the
previous two-SNP fixture. No biological source data are used.

## Actual Broad evidence

Pinned Broad 4.7.0.0 was run on the new empty BAM. The other two Caller products
are the hash-locked outputs independently generated from their original BAMs in
the earlier two-SNP proof. Fresh Combine/Genotype runs were made for three input
orders and the old pair. Every three-sample order has 41 merged records and two
final records, with header order EMPTY6, REF, TWO. The old pair is unchanged.

* Empty Caller: one full-window block; six reference GT alleles, DP/GQ/MIN_DP=0,
  seven zero PL values. Rust now independently computes this exact data row.
* Broad merge: empty-sample GT becomes six no-calls; reference blocks retain
  seven zero PLs, SNP records have 28 zero PLs, AD is missing. These are Broad
  observations, not a claim that Rust merge has implemented them.
* Broad final: empty sample is only `./././././.`; AD/DP/GQ/PL are absent. Both
  sites retain AC=MLEAC=3, AN=12, AF=MLEAF=0.250. QUAL is 573.69 and QD19.12,
  versus the old pair's QUAL570.41/QD19.01. Thus ignoring the empty sample is not
  a validated way to preserve the full calculation. The causal AF difference
  is not independently resolved in this stage.

## Minimal Rust change

`call_empty_hexaploid` is a distinct development producer using the existing
reference-confidence equations and block generator, not copied Broad fields.
It requires the *entire BAM* to be empty, validates the actual sample header,
reference dictionary, complete BAM and CSI agreement, and runs with one streamed
reference audit. It has a distinct source marker. The covered-reference entry
still rejects empty BAMs, and this new entry rejects covered BAMs. Publication is
plain gVCF, with existing-target and failed-call protections. No general
zero-coverage, off-window-read, or public CLI admission is added.

The next real boundary is the current high-coordinate input-bound pair merger:
its installed entry accepts exactly two products, and `absolute_pair_replay`
requires two products and exactly one reference role. The new empty producer is
not silently labeled as that covered reference. Three-product arity rejection
was checked in three orders using unopened placeholders; this is only interface
evidence, not a Rust three-sample merge or genotype test. Downstream must acquire
an explicit empty role, replay that producer, project each actual six-ploid
record, then independently verify the changed AF/QUAL. No Broad merged/final
file was used to generate Rust output.

## Reproduce

```sh
cargo build --offline --locked --examples
python scripts/high_coordinate_mixed/check_high_empty_six_oracle.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --previous "$OLD_DOWNSTREAM" \
  --jar "$GATK_JAR" --output "$NEW_ORACLE"
python scripts/high_coordinate_mixed/check_absolute_empty_six.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --oracle "$NEW_ORACLE" \
  --bin-dir target/debug/examples --output "$NEW_CHECK"
PATH='' target/debug/examples/check_absolute_empty_six_dev \
  "$REF" "$EMPTY_BAM" artificialHigh:536871312-536872312 "$NEW_GVCF"
```

The scripts preserve commands/hashes; new output directories are mandatory.
HTSlib reads the actual Rust Caller gVCF. There is no three-sample native CSI
output yet. Existing two-sample native CSI output and low-coordinate SNP checks
remain regressions, not evidence for three samples. Default CLI and old limits
remain unchanged. See the JSON evidence for completed checks and exact scope.
