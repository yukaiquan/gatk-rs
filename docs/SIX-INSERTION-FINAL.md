# Isolated plain final calls for the six-ploid insertion pair

The subsequent optional native bundle is described in [SIX-INSERTION-BUNDLE.md](SIX-INSERTION-BUNDLE.md). The plain-stage evidence below remains unchanged.

Base: `80eb1a31c5bc94373a10e500b3f25dbb5b46cb7f`.
This completes only the verified artificial high-coordinate nonrepeat 1 bp
insertion plus covered-reference pair, with two six-ploid samples. It adds a
plain development example, not a public GenotypeGVCFs mode or compressed output.

## Runtime separation

`genotype_insertion` first snapshots the persisted Rust merged gVCF with the
existing byte budget. In one audited reference Session it replays both actual
Caller outputs from the original BAM/CSI, then replays the merge and requires
complete byte equality with the persisted input. It separately parses those
persisted bytes using the insertion-specific contract: two six-ploid samples,
one anchored 1→2 insertion, complete window coverage, no star alleles or deletion
shadow. It does not pass any Combine in-memory genotype evidence to the caller.

The existing AF/automatic allele selection, conditional calls, frequencies and
INFO/FORMAT renderer then compute final fields. No probabilities, coordinates,
sample names, expected doses or oracle fields are encoded in the new code.
The shared numeric kernels did not need modification. The reference and persisted
merge are checked unchanged before returning a complete output. Publication uses
the existing no-clobber single-file writer only after success.

The source is truthfully declared as
`gatk-rust-absolute-six-insertion-final-development-v1`. Old deletion and overlap
entry points keep their own source/record contracts. Public CLI remains unchanged.

## Independent result

Broad 4.7.0.0 GenotypeGVCFs was actually run in both orders from its own independent
Broad Caller/Combine products. The pinned JAR and merged-file hashes were checked.
Rust processes receive only their original artificial reference/BAM/CSI and actual
persisted Rust Caller/merge files. Broad final is read only after Rust exits by
the comparison script.

Both orders have exactly one final data row. Every field agrees after sorting
INFO keys; literal row equality is false solely because INFO ordering differs.
For this measured input:

- POS 536872081, REF T, ALT TA; QUAL 505.36.
- AC=3, AN=12, AF=0.250; MLEAC=3, MLEAF=0.250.
- Covered reference: GT 0/0/0/0/0/0, AD 30,0, DP30, GQ24, seven PLs.
- Insertion contributor: GT 0/0/0/1/1/1, AD15,15, DP30, GQ8, seven PLs.
- All PL values and INFO annotations, including QD/FS/SOR, match.
- No `*` or `<NON_REF>` survives; no extra neighboring or reference-block record
  is emitted. HTSlib 1.21 reads the plain final VCF and verifies anchor-only span.

These values are recorded measurements, not inputs to runtime calculation.
This stage does not add final BGZF/CSI publication or claim general indel support.

## Reproduce

Use the local, preserved artificial artifacts; no raw fixtures are in the code
patch. Run from the repository with a fresh output directory:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_six_insertion_final.py \
  --merge ../evidence/six-insertion-merge-v2 \
  --oracle ../evidence/six-insertion-final-oracle-v1 \
  --binary target/debug/examples/check_absolute_six_insertion_final_dev \
  --output ../evidence/six-insertion-final-NEW
```

The actual example signature is
`REF CONTIG START END (insertion|reference BAM GVCF)x2 MERGED NEW_OUTPUT`.
The driver uses empty PATH, requires one complete reference audit, verifies saved
input/output hashes, compares all fields, and preserves every command and log.
The independently run Java commands are in the oracle's `commands.json`; they
use `GenotypeGVCFs -R ... -V ... -OVI false -O ...`. Existing oracle filenames
must not be overwritten when regenerating them.

The driver tests truncated persisted merge, changed PL, false merge source,
wrong original BAM, wrong window and existing output. Rejections publish no VCF;
existing bytes stay unchanged. Source verification is actual replay, not trust in
a header brand. Original failure evidence and backups are retained.

Targeted regressions retain one saved order of old high-coordinate deletion,
overlap SNP, dosage SNP and no-coverage chains (including their existing native
CSI outputs), plus both orders of low-coordinate deletion and different ALT.
Those are regressions, not new compression capability. Strict all-target Clippy,
formatting, AF/Number=G tests and atomic output failure tests remain required.
