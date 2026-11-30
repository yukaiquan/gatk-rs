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
`sh scripts/spanning_deletion_map_audit.sh /path/to/the.jar`. It uses 15
synthetic cases with three ploidies, four PL profiles and an absent-PL profile
per ploidy; the Java and Rust maps and sampled AD arrays must match exactly.
The Rust test also checks the projected all-copies PL slot; this is not a
comparison of full Java and Rust PL arrays. No reference sequences, sample
reads, commands, CSI behavior, or workflow admission are changed or tested by
this particular audit.
