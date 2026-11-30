# Bounded duplicate spanning-deletion projection

This is a numerical building block, not support for mixed-ploidy CLI input.
It is restricted to four remapped source labels `[REF, *, *, NON_REF]`
and target labels `[REF, ordinary ALT, *, NON_REF]` at ploidy 2, 4 or 6.
The tentative source positions represent separate deletion alleles before
their remapping to the same spanning-deletion label.

With PL available, compare the all-copies PL for each candidate. A finite tie
selects the first; both `Integer.MAX_VALUE` scores use the source NON_REF.
Without PL the first candidate is selected. Apply the same allele-index map to
PL and AD; do not select independently using read depth. The ordinary target
ALT has no match in this restricted source shape and maps to NON_REF.

Run the differential against the pinned Broad GATK 4.7.0.0 JAR with
`sh scripts/spanning_deletion_map_audit.sh /path/to/the.jar`. It compares 30
synthetic projections over 2/4/6 ploidy: the original five profiles per
ploidy, two same-ploidy samples with opposite source-deletion choices in
both orders, and a discarded-zero control. The latter checks that the merge
projection preserves the remaining raw PL values instead of re-normalizing.
The Java probe expands each allele map with the original genotype-index
calculator and copies the source PL slots before comparing the entire result
(map, AD and all PL entries) with Rust. These are separate per-sample calls
in the audit, not an audit of sample iteration, caching, input allele
classification or CLI behavior. CSI and command admission are unchanged.
