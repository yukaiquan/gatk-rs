# Isolated overlap final: native BGZF and CSI

The existing six-ploid overlap final development example now optionally calls the
existing Rust atomic bundle publisher. No scientific computation, result fields,
input profile, public CLI or indexing algorithm changes.

```text
check_absolute_six_overlap_final_dev --output-csi-bundle /absolute/gatkrs \
 REF CONTIG START END deletion BAM GVCF snp BAM GVCF MERGED NEW_DIRECTORY
```

The directory contains `final.vcf.gz` and `final.vcf.gz.csi`. Both are staged in a
private sibling directory, validated and atomically published without replacement
on Linux. This is atomic visibility, not power-loss durability. Without this
option the previous plain output behavior remains intact. The indexer path is
explicit and points to the matching Rust build; no program is found through PATH.

## Reproduce

Use the previous [plain acceptance](SIX-OVERLAP-FINAL.md) and frozen artificial
Broad baseline. No original raw fixture data are in the patch.

```sh
cargo build --offline --locked --examples --bin gatkrs
"$PYTHON" scripts/high_coordinate_mixed/check_six_overlap_final_bundle.py \
 --final "$PLAIN_FINAL_EVIDENCE" --baseline "$BROAD_OVERLAP_BASELINE" \
 --binary target/debug/examples/check_absolute_six_overlap_final_dev \
 --indexer target/debug/gatkrs --output "$NEW_RESULT_DIRECTORY"
cargo test --offline --locked --lib development_csi_bundle
cargo clippy --offline --locked --all-targets -- -D warnings
```

Both sample argument orders are run with empty PATH. Rust produces BGZF and CSI;
HTSlib only reads and queries the finished files. Whole-file decompression must
match the corresponding existing Rust plain bytes, including headers, and data
fields match the independent Broad final (INFO order ignored).

## Overlap query distinction

The final contains the two-base REF deletion anchored at 536872081 and the SNP
with ALT C,* at 536872082. HTSlib's zero-based half-open queries are constructed
from the one-based controls:

| Query | Expected full records |
| --- | --- |
| Anchor only | deletion |
| Deleted reference base only | deletion and SNP with star |
| Both bases | deletion and SNP with star |
| Immediately before/after | none |
| Whole admitted interval | both records |

The star is an ALT in the SNP record, not an extra third row. The deletion record
is retrieved through REF span overlap rather than POS ownership. Other window
boundaries and canonical BGZF EOF are checked as well.

Failure checks cover existing-output preservation, two concurrent contenders with
one complete winner, failing indexer, truncated persisted merge and corrupt
original BAM CSI. No final directory or private staging residue may remain after
failure. Existing publisher tests inject partial writes, partial sidecars and
malformed indices. Standard CSI layout validation does not establish arbitrary
file identity; source replay remains an independent guard in this development path.

Scope is the same two fully artificial six-ploid samples and already accepted
one-base deletion/SNP overlap. No production data, general event support, new
input format or public CLI capability is claimed.
