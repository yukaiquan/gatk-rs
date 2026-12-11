# Isolated six-ploid deletion/SNP overlap merge

This stage consumes the two real Rust Caller products and original artificial
BAM/CSI from [the frozen overlap baseline](SIX-DELETION-OVERLAP-BASELINE.md).
Broad 4.7.0.0 merged records are used only after execution as independent oracles.
It does not change public commands, scientific calculations or final genotyping.

The separate development entry accepts one `deletion` and one `snp` role. Each is
recomputed from its original BAM/CSI with the matching existing Caller in one
shared audited reference Session. Product bytes, actual source version, dictionary,
full coverage, six-ploid FORMAT and input stability are validated as before. The
old deletion/reference entry and final genotype route retain their old contract.

After parsing, each sample must contain exactly one concrete event. The deletion
must have a two-base REF and its anchoring one-base ALT; the SNP must lie on its
single deleted reference base, with matching REF. Other positions, event shapes,
roles and sources are refused. Neither coordinates nor sample identities occur
as constants in implementation.

## Mapping and observed comparison

At the anchor the concrete deletion ALT precedes NON_REF. At the covered SNP,
the concrete SNP ALT precedes the spanning `*`, then NON_REF. This follows the
existing data-driven event/shadow ordering. For a source allele list of
REF/deletion/NON_REF, the target REF/SNP/*/NON_REF source-index map is `[0,2,1,2]`;
for REF/SNP/NON_REF it is `[0,1,2,2]`. Existing Number=G projection enumerates the
six-ploid target genotypes (84 entries). AD puts the deletion evidence in the
star column and SNP evidence in the SNP column; absent concrete alleles get zero
AD, while PL falls back to that sample's NON_REF. Annotation aggregation still
uses concrete events at the current position rather than reusing upstream
annotation scalars. No new numeric formula is introduced.

Both input orders produce 30 complete data rows byte-identical to their separately
run Broad Combine results, including all FORMAT fields, all reference-block
boundaries and 84-entry overlap PL vectors. Output remains plain gVCF. This stage
does not claim a Rust final overlap VCF, CSI output or general mixed-event support.

## Reproduce

Use the existing offline toolchain and pinned artificial baseline. Do not generate
substitute real inputs. `BASELINE` is the previous overlap evidence directory;
`DELETION_FIXTURE` holds the original SIXDEL BAM/CSI, and `HIGH_FIXTURE` the locked
artificial reference. Raw data are not part of this patch.

```sh
cargo build --offline --locked --examples
"$PYTHON" scripts/high_coordinate_mixed/check_six_overlap_merge.py \
 --fixture "$HIGH_FIXTURE" --deletion "$DELETION_FIXTURE" \
 --baseline "$BASELINE" \
 --binary target/debug/examples/check_absolute_six_overlap_merge_dev \
 --output "$NEW_RESULT_DIRECTORY"
cargo test --offline --locked --lib overlap_tests
cargo clippy --offline --locked --all-targets -- -D warnings
```

Direct syntax:

```text
check_absolute_six_overlap_merge_dev REF CONTIG START END \
 deletion BAM GVCF snp BAM GVCF NEW_OUTPUT
```

The two triples may be reversed; samples are identified by validated input, not
role names. The acceptance script uses empty PATH, verifies source hashes, compares
both complete outputs, checks no-clobber and rejects changed source, PL, late END,
wrong original BAM and duplicate roles with no output. Geometry tests also reject
out-of-span positions, mismatching REF, longer deletions and coordinate overflow.
