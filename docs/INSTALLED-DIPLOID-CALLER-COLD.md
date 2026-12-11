# Installed diploid Caller cold run

Starting from f2410ff9, the existing public experimental Caller was independently
run from the locked artificial `same-alt-low/A.bam`. No new algorithm or admission
was needed for this case. This increment adds a reproducible installed-entry
regression rather than another caller or a duplicate experimental switch.

## Three distinct boundaries

1. Input geometry: `artificialHigh:1145-1190` fails because retained reads extend
   beyond the requested interval. `1101-1219` contains them but lacks the
   zero-evidence activity smoothing guard at the endpoints. Neither was loosened.
2. Candidate discovery: the same unmodified BAM on `900-1400` passes the existing
   activity/assembly/PairHMM path and discovers one SNP. The SNP coordinate is
   not supplied to Rust. This demonstrates this input only, not general assembly.
3. Ploidy/emission: the existing path is diploid. Its NON_REF likelihoods,
   single-sample AF, MLEAF denominator and reference-block PL emission contain
   diploid-specific logic. `--sample-ploidy 4/6` is rejected at CLI parsing; it
   must not be added merely by removing this guard.

A fresh pinned Broad 4.7.0.0 HaplotypeCaller ran on **the same BAM, reference and
900-1400 interval**. All 22 Rust data rows match byte-for-byte: one variant and
21 reference blocks, including REF/ALT, GT, six-entry NON_REF PL, all INFO,
reference PL, DP/MIN_DP/GQ and END. HTSlib 1.21 reads the installed output.
Rust retains `gatk-rust-isolated-snp-development` provenance; it does not copy
Broad's header. No Java or expected gVCF is an input to the Rust process.

## Commands

```sh
cargo install --offline --locked --path . --debug --root "$NEW_INSTALL" --bin gatkrs
env PATH= "$NEW_INSTALL/bin/gatkrs" HaplotypeCaller --rust-experimental true -R "$FIXTURE/ref.fa" -I "$FIXTURE/A.bam" -L artificialHigh:900-1400 -ERC GVCF -O "$NEW_OUTPUT.g.vcf" --create-output-variant-index false
python3 scripts/high_coordinate_mixed/check_caller_cold.py --fixture "$FIXTURE" --oracle "$SAVED_ORACLE" --binary "$NEW_INSTALL/bin/gatkrs" --output "$NEW_REPORT"
```

`check_caller_cold.py` locks the reference, sidecars, BAM/BAI and saved oracle by
SHA-256; it launches installed Rust with empty PATH, then compares the result.
The independent Broad baseline was produced with:

```sh
java -Xmx512m -jar "$GATK_4_7_JAR" HaplotypeCaller -R "$FIXTURE/ref.fa" -I "$FIXTURE/A.bam" -L artificialHigh:900-1400 -ERC GVCF -O "$NEW_BROAD_OUTPUT" -OVI false
```

The jar remains locked to SHA-256
`882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`.
Fresh Broad header timestamps/paths change file hashes; this is not permission
to replace the locked oracle silently. No raw BAM, reference or oracle bytes
are distributed in the code patch.

Negative installed checks preserve existing output and leave no output on both
geometry failures and 4/6-ploidy option rejection. Two diploid numerical golden
tests, old same-ALT offline merge/final comparisons, format and strict Clippy
pass. Caller algorithm and default CLI are unchanged.

## Next minimum code gap

To support 4/6 ploidy, connect the discovered read likelihood matrix to the
existing general Number=G likelihood kernel, then separately validate allele
frequency, NON_REF expansion and per-base reference-confidence/block emission.
The current fixed three/six-entry and `0/0` output must be replaced by tested
ploidy-aware computation, not copied oracle values. To connect this diploid
output downstream first, define genuine Rust-producer admission and a matching
explicit window in the offline merger/genotyper. They currently use a different
verified window and Broad-input identity; do not relabel or crop this output to
pretend the complete mixed-ploidy Rust chain passed. No 4/6 Caller, high-coordinate
Caller, CSI Caller publication or complete Rust three-command chain was verified
in this increment. No push/upload.
