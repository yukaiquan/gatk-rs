# Native final bundle for the isolated insertion pair

Base: `042be2e0c4d36422374f527cb0953db4cce3aaf9`.
This is only the previously verified artificial high-coordinate six-ploid
nonrepeat 1 bp insertion plus covered-reference pair. Scientific calculations,
source replay, reference audit, public CLI and default plain output are unchanged.

The existing development example accepts
`--output-csi-bundle /absolute/path/to/gatkrs` before its existing arguments.
It uses `development_csi_bundle::publish` directly; no new writer or indexer was
implemented. After successful final calling, the Rust BGZF writer and explicitly
named Rust IndexFeatureFile executable generate `final.vcf.gz` and
`final.vcf.gz.csi` in a private same-filesystem stage. The publisher checks the
complete decoded text and CSI association before Linux atomic no-replace directory
publication. This guarantees atomic visibility, not power-loss durability.
External CSI association is a layout check, not proof of content identity.

## Reproduce with preserved artificial inputs

From the repository, using a fresh output directory:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked \
  --example check_absolute_six_insertion_final_dev --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_six_insertion_bundle.py \
  --plain ../evidence/six-insertion-final-v1 \
  --binary target/debug/examples/check_absolute_six_insertion_final_dev \
  --indexer target/debug/gatkrs \
  --output ../evidence/six-insertion-bundle-NEW
```

The driver hash-checks the preserved plain results, executes Rust with empty PATH,
and uses HTSlib only for independent reading. Neither compression nor indexing
uses HTSlib. Each order must decompress to its previous complete Rust plain file,
which was independently compared with Broad 4.7.0.0 (all fields equal; INFO key
order differs). This stage does not rerun Broad or change the scientific oracle.

For the insertion, HTSlib zero-based half-open queries `[POS-1,POS)` return one
record; `[POS,POS+1)` returns none. A wider interval containing the anchor returns
one record, and the preceding base returns none. Unlike deletion REF spans, the
inserted base does not occupy a subsequent reference position. Canonical BGZF EOF
is checked separately. Results and exact commands remain in the evidence directory.

The acceptance also races two publishers to one destination (exactly one winner),
checks existing output byte preservation, and rejects changed PL, false source,
truncated merge, wrong original BAM and wrong window. An intentionally incorrect
Rust executable as indexer exercises index-stage failure and cleanup. Existing
publisher unit tests independently inject partial writes and partial sidecars.
No failed operation may leave a published directory or private staging residue.

Old high-coordinate deletion, overlap SNP, no-coverage and dosage chains and
low-coordinate deletion/different ALT remain regression cases. These limited
artificial tests do not establish general insertion, production or whole-chromosome
calling support. Raw fixtures are not part of the recovery patch.
