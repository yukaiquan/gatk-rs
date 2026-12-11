# Isolated absolute one-base deletion evidence

Base `9ee55151d5c727482fc28381c4163fb97123bb48`.
This increment closes the first assembly-window guard for one separately
validated artificial nonrepeat deletion. It does **not** emit a gVCF or add
public Caller admission, and does not implement Combine or Genotype.

## Runtime path

`bounded_caller::diagnose_single_deletion` uses the existing same-open audited
reference Session, absolute window, real BAM CSI traversal, and pre/post BAM/CSI
snapshot checks. It verifies one contig, bounded unique unpaired reads, full M
or internal M1DM, matching actual reference bases, one shared deletion anchor,
reference evidence, exact read-identity equality after assembly, and full coverage of anchor/deleted base/right flank.
The preflight reads the same padded evidence domain as assembly. Reads crossing the requested boundary, other mismatches, complex CIGAR, multiple
anchors, or insufficient context fail. No BAM coordinates or reference bytes
are shifted to make a small artificial contig.

A private audited-window policy is selected only after that validation. Existing
SNP routes always select the previous policy. The isolated event window requires
one interior normalized 2-base REF/1-base ALT, a common anchor, deleted base
different from both neighbors, and complete 75-base padding on each side.
The nonrepeat padding reuses the existing pinned GATK-derived event-window rule;
a pure-coordinate regression compares its result against the existing small
whole-reference implementation. Missing context is rejected rather than clipped.

The shared assembly, event extraction, trimming and PairHMM then run from actual
reads. Independently assembled REF/ALT/position and total evidence must agree
with the validated geometry. CIGAR is only a restrictive admission check, never
a substitute for likelihoods. Existing Number=G/NON_REF six-ploid likelihood
calculation consumes the resulting matrix. No oracle field is a runtime input.

## Actual scientific result

The original locked artificial BAM and reference from the preceding stage are
unchanged. Its independently run Broad 4.7.0.0 gVCF remains comparison-only.
Rust numeric output matches POS 536872081, REF TG, ALT T, GT 0/0/0/1/1/1,
GQ8, AD15,15,0 and all 28 NON_REF PL values. All 30 spanning reads reach the
matrix; this count equals this fixture's Broad DP30, not a general DP algorithm.
The process reports exactly one full reference audit and runs with empty PATH.

This is partial Caller evidence. QUAL511.04, INFO and all 28 reference blocks
in the 29-row Broad oracle have **not** been emitted or compared by this new
Rust path. No deletion VCF or CSI is produced. Existing generic absolute SNP
Caller still refuses this deletion. Next work is six-ploid indel-specific
annotation and reference-confidence block emission; the low-coordinate diploid
emitter must not simply be relabeled as six-ploid.

## Reproduce

```sh
cargo build --offline --locked --examples
PATH='' target/debug/examples/check_absolute_six_deletion_evidence_dev \
  "$HIGH_FIXTURE/ref.fa" "$DELETION_BASELINE/SIXDEL.bam" \
  artificialHigh:536871812-536872312
python scripts/high_coordinate_mixed/check_absolute_six_deletion_evidence.py \
  --fixture "$HIGH_FIXTURE" --baseline "$DELETION_BASELINE" \
  --bin-dir target/debug/examples --output "$NEW_EVIDENCE"
cargo test --offline --locked --lib absolute_window
cargo clippy --offline --locked --all-targets -- -D warnings
```

Fixture prerequisites and their generating command are in
`ABSOLUTE-SIX-DELETION-BOUNDARY.md`. The new checker validates locked FASTA,
BAM/CSI and Broad hashes before running. HTSlib opens the oracle only after Rust
has independently computed numeric output. It also tests complex CIGAR,
insufficient request boundary, missing CSI and wrong reference; failures must
produce no stdout. This numeric program has no file-output argument.

Local evidence preserves the initial successful numeric run and an intermediate
harness failure: moving the first negative read by one base made its BAM
unsorted. The corrected negative retains coordinate order and changes only its
CIGAR; this was a fixture-generator fix, not a Caller change.

Old low-coordinate diploid deletion, both distinct-ALT orders and the native
high-coordinate compressed SNP chain are regression-only, outside the newly
accepted numeric scope. No default CLI, threshold, reference budget or output
publisher changes. All work is synthetic/nonpathogenic and local; no uploads.
