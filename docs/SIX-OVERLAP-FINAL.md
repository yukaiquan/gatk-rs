# Isolated six-ploid deletion/SNP final genotyping

This stage adds only a plain development final entry for the exact-replayed pair
accepted by [the overlap merge](SIX-OVERLAP-MERGE.md). Public command admission,
probabilities, thresholds, annotation formulas and the old deletion/reference
profile are unchanged.

The entry snapshots and independently reads the persisted Rust merged gVCF. In
one reference Session it replays the original artificial BAM/CSI Caller products
and merge, requires exact equality, then parses the originally captured input
bytes. It requires two six-ploid samples, two concrete variant records and no
standalone shadow record for this overlap profile. The upstream checked contract
requires exactly one nonrepeat one-base deletion and one SNP at its deleted base.
A final source/reference/file stability check precedes no-clobber output.

The existing AF and allele-selection pipeline, not the new entry, chooses retained
alleles. At the overlap it projects the source four-allele six-ploid 84-entry PL
vectors to the selected three-allele 28-entry vectors. NON_REF is removed through
the existing calculation path; a selected star requires an emitted upstream
deletion. GT/AD/PL and AC/AN/MLEAC/AF/MLEAF follow those actual selected indices.
No Broad merge/final file is a Rust inference input. The independent Broad 4.7.0.0
oracle is the existing real two-order run from the original artificial BAMs.

## Actual acceptance

Both input orders produce two final rows matching every Broad field after sorting
INFO keys only. The anchor has TG→T, AC=3, AN=12, QUAL=506.36. The overlap has G→C,*;
GTs are 0/0/0/2/2/2 (deletion sample) and 0/0/0/1/1/1 (SNP sample), AC=MLEAC=3,3,
AN=12, QUAL=571.99. Both samples have 28 PL values there. These are measured results,
not implementation constants. HTSlib reads both final files. This stage is plain
only; it adds no final CSI option or general overlapping-event support.

The old deletion plus covered reference route still emits just its anchor and no
standalone `*` record. Existing native high SNP, zero-coverage and single-deletion
outputs, low-coordinate deletion and distinct-ALT regressions are retained.

## Reproduce

With the existing offline toolchain, Python/pysam and preserved artificial inputs:

```sh
cargo build --offline --locked --examples
"$PYTHON" scripts/high_coordinate_mixed/check_six_overlap_final.py \
 --merge "$RUST_OVERLAP_MERGE_EVIDENCE" --baseline "$BROAD_OVERLAP_BASELINE" \
 --binary target/debug/examples/check_absolute_six_overlap_final_dev \
 --output "$NEW_RESULT_DIRECTORY"
cargo clippy --offline --locked --all-targets -- -D warnings
```

Direct syntax:

```text
check_absolute_six_overlap_final_dev REF CONTIG START END \
 deletion BAM GVCF snp BAM GVCF MERGED NEW_OUTPUT
```

The product triples may be reversed. Local evidence commands bind original paths;
those original artifacts must be present. The patch contains no raw fixtures.
The script checks locked hashes, runs Rust with empty PATH, compares every field,
and rejects changed END/star/PL/source, wrong original BAM, duplicate roles and
existing output. Errors cannot publish a partial computed VCF because all replay,
parsing, numeric computation and serialization complete before publication.

The subsequent [native bundle acceptance](SIX-OVERLAP-FINAL-CSI.md) adds an explicit
output option without changing the plain-stage computation or observations.
