# Separated-window Caller to restricted Combine

`CombineGVCFs --rust-experimental true --rust-input-mode rust-pair` now
recognizes `gatk-rust-separated-snps-development` separately from the shared-read
cis/trans/unphased producer. No new flag or default admission is introduced.
Originally this branch accepted plain inputs/output. The later explicit
[associated BGZF/CSI input](COMBINE-SEPARATED-BGZF.md) extension preserves plain
output and the same scientific contract.

The exact header schema, single source, reference/contig, diploid sample fields,
contiguous coverage, matching complete intervals, REF bases, GT/AD/PL/DP/GQ/SB
and bounded annotations are validated. Exactly one separated producer must
supply exactly two unphased SNPs at least 250 bases apart; the other must be a
reference-only producer. Missing, duplicate or mixed source declarations,
partial phase fields, wrong anchors and unsupported additional events fail
before publication. A label alone is not evidence of correctness. This is
validation of the supported serialized data contract, not proof of BAM identity
or a cryptographically authenticated provenance claim.

The existing boundary-union merge calculation is reused without changing its
scientific formulas. Output uses its own
`gatk-rust-native-combine-separated-dev` source; it is not relabeled as a
shared-read merge. At this merge-stage checkpoint independent Genotype rejected the new source.
The subsequent restricted implementation is documented in
[Genotype separated SNP](GENOTYPE-SEPARATED-SNP.md). No assertion
of arbitrary multi-interval or downstream compatibility follows.

## Actual evidence

All data were artificial; no species-specific or real sample inputs were used.
Broad 4.7.0.0 and the installed Rust binary both read the same raw BAM/reference
and interval. The reference sample was generated from the same read geometry
using the actual reference sequence and a distinct sample identity, then called
independently by both programs. No Broad gVCF was a Rust input.

* Fresh Caller: variant track 33 full data lines, covered reference track 29;
  byte-identical to Broad.
* Both input orders: Rust and Broad Combine each emit 33 byte-identical data
  lines, including FORMAT ordering, all values, reference blocks and END.
* Broad Genotype independently emits two final SNP records in each order.
  Rust Genotype refuses its actual Rust merge in each order; no final output.
* Seven malformed-input controls reject without output: missing source,
  duplicate source, substituted shared source, wrong anchor, partial phase
  field, third event and invalid late END. Existing output is unchanged.
* A no-call/zero-depth reference-block control is rejected during block parsing.
* HTSlib independently reads all merged records.
* Final installed single-SNP chain: Caller 22/20, both orders Combine 22 and
  Genotype one record scientifically equal to fresh Broad; late errors and
  existing-output controls pass. Strict all-target Clippy passes.
* Shared-read unphased two-SNP downstream regression remains separate: two
  orders, 24 merged and two final records match freshly run Broad, including
  its phase/metadata negative controls.

This turn does not change Caller, Genotype, probability thresholds or index
support. The current negative matrix does not prove every unsupported input is
rejected; existing bounded checks remain in force.

## Reproduce

`ROOT` is the existing local task directory. The base artificial case must pass
its saved hashes; the Broad jar must match the pinned 4.7.0.0 digest. The output
must be a new directory. Rust runs with empty PATH.

```sh
cd "$ROOT/source"
CARGO_HOME="$ROOT/tools/cargo" RUSTUP_HOME="$ROOT/tools/rustup" \
 "$ROOT/tools/cargo/bin/cargo" install --offline --locked --path . \
 --root "$ROOT/install-separated-merge-v2"
"$ROOT/tools/oracle/bin/python" scripts/high_coordinate_mixed/check_separated_downstream.py \
 --case "$ROOT/evidence/separated-admission-replay-v2" \
 --binary "$ROOT/install-separated-merge-v2/bin/gatkrs" \
 --jar "$ROOT/tools/gatk-package-4.7.0.0-local.jar" \
 --output "$ROOT/evidence/separated-downstream-replay"
```

The script stores exact commands, full oracle records, original input hashes,
first refusal and elapsed times. `--record-blocker` records the pre-change
admission failure without claiming merge acceptance. See
[Caller scope](SEPARATED-SNP-INSTALLED.md) and
[shared-read scope](COMBINE-SHARED-SNP.md).
