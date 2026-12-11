# Isolated high-coordinate six-ploid insertion merge

Subsequent isolated final-call acceptance is documented in
[SIX-INSERTION-FINAL.md](SIX-INSERTION-FINAL.md); the merge-only claims below
describe this historical stage.

Base: `72fe19a1bdf529853661a61aaffaf0de55822b21`.
Scope: one verified nonrepeat one-base insertion Caller plus one covered-reference
Caller, both six-ploid, in the same bounded absolute window above 2^29. This is a
plain development Combine entry point. Public CLI and final Genotype admission
are unchanged. There is no insertion final-genotyping claim.

## Actual independent comparison

The original artificial `SIXINS` and `INSREF` BAM/CSI, reference and two Broad
4.7.0.0 Caller outputs are hash locked. Broad CombineGVCFs was actually run in
both input orders this round, using its own Caller files. Rust receives only its
own persisted Caller files and the original BAM/CSI/FASTA; no Broad merged file
is supplied to the Rust executable. Broad is read by the comparison script only.

Both Rust orders produce **29 data rows byte-identical** to their respective
Broad merged files. This compares entire rows, not just projected fields.
Samples remain ordered by sample name; both six-ploid combined GTs are no-call,
as in Broad. At the insertion anchor T→TA,<NON_REF>, both samples have 28 PLs;
the reference sample's absent AD stays absent, while the insertion AD is 15,15,0.
The next reference base starts a normal NON_REF block with seven PLs per sample.
There is no deletion shadow or `*` allele anywhere. Inclusive END coverage is
continuous across the requested window. HTSlib 1.21 independently reads the plain
merged VCF; this is not a compressed-input or native random-query acceptance.

## Changes and safety boundary

- Added an explicit insertion/reference product interface. Within one streaming
  reference Session, it reruns the real Caller from each raw BAM and adjacent CSI
  and compares the complete persisted Caller text, including actual source,
  sample, dictionary, records and fields. Source labels alone never suffice.
- Reuses existing pre/post byte snapshots and reference unchanged checks. One
  command performs one complete reference audit, not one per sample.
- The offline input parser admits a 1→2 anchored ACGT allele only for this profile.
  Its source, per-sample ploidy, single event and covered reference contracts are
  checked before using the existing merge loop and Number=G projection.
- A first actual attempt failed at the independent merged-output validator:
  `unsupported concrete allele`, with no result file. A separate internal output
  validator now admits exactly this six-ploid pair/single insertion, requires
  anchor-only REF span and rejects every star allele. The original parser and
  Genotype entry points do not gain insertion admission from this change.
- No changes to scientific formulas, sorting, deletion shadows or PL mapping were
  needed: the existing merge loop derives active coverage from actual REF/END.
  No coordinate, sample name, expected field or frozen output is runtime logic.

## Reproduce

External prerequisites remain the saved artificial reference and BAM/CSI, real
Rust Caller files, pinned Broad JAR and local Rust/HTSlib tool installations.
Raw fixture data is not in the source patch. Run from the repository:

```sh
export CARGO_HOME="$PWD/../tools/cargo"
export RUSTUP_HOME="$PWD/../tools/rustup"
../tools/cargo/bin/cargo build --offline --locked --examples --bin gatkrs
../tools/oracle/bin/python scripts/high_coordinate_mixed/check_six_insertion_merge.py \
  --fixture ../evidence/high-snp-port-v1 \
  --caller ../evidence/six-insertion-boundary-v1 \
  --insertion ../evidence/six-insertion-publisher-v1 \
  --oracle ../evidence/six-insertion-merge-oracle-v1 \
  --binary target/debug/examples/check_absolute_six_insertion_merge_dev \
  --output ../evidence/six-insertion-merge-NEW
```

The example signature is
`REF CONTIG START END (insertion|reference BAM GVCF)x2 NEW_OUTPUT`.
The script uses empty PATH for Rust and a fresh output directory. It verifies
source/input/oracle hashes before testing and preserves commands, differences
and logs. Broad regeneration commands are retained in the oracle directory's
`commands.json`; use new destinations and the same pinned raw-source Caller
files. They use `CombineGVCFs -R ... -V ... -V ... -OVI false -O ...` in both
orders; no TBI is fabricated for high coordinates.

The old `six-insertion-merge-v1` rejection evidence is preserved. Successful and
negative evidence is in `six-insertion-merge-v2`. Source substitution, truncated
last records, changed PL, wrong raw BAM and duplicate event roles must reject
without a result; existing outputs must remain byte-identical. The atomic
single-file publisher is unchanged.

Targeted old high-coordinate deletion+reference, deletion+overlap, no-coverage
trio and dosage SNP trio each retain a saved-order full-file/CSI/no-clobber
regression. Low-coordinate deletion and different-ALT tests retain both orders
and previous negatives. Strict all-target Clippy, formatting, Number=G,
overlap and publisher failure regressions remain required. Results do not imply
arbitrary indels, multiple events, mixed ploidy or general production support.
