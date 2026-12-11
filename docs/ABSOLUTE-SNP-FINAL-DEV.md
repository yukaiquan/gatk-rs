# Independent final genotyping of the absolute SNP pair

This development entry closes the same artificial high-coordinate diploid
SNP + covered-reference case. It does not change the public GenotypeGVCFs CLI,
low-coordinate entry points, default budgets, or add polyploid/real-cohort support.

## Data and calculation boundary

The independent process opens the actual persisted Rust merged gVCF. Plain input
is supported; BGZF requires explicit `--csi`. That path fully validates BGZF
CRC/EOF and uses the existing limited CSI/full-record association check. It rejects
conflicting TBI/IDX sidecars. Compressed and decoded input/index budgets stay at
1 MiB. Transport is decoded once; a second decoded full-file copy is not needed.

Before parsing, the actual file text must exactly equal independently replayed
Caller/merge output for the supplied original BAM, BAM CSI, Caller gVCF, reference
and absolute window. Only the actual persisted text is parsed to derive the final
record, not in-memory genotypes or AF results from Combine. The existing AF,
automatic allele selection, per-sample PL projection/GT/GQ, AD cleanup, called
frequencies, RMS MQ, rank-sum preservation, FS/SOR, QD and ExcessHet components
supply the result. No Broad final or expected numeric values enter Rust code.

One same-open reference Session is reused across source replay, merge validation
and final parser REF/END checks. Each successful command asserts exactly one full
FASTA/FAI/dictionary/M5 audit. Reference access is bounded by the audited working
window, not a whole-contig array. Input files remain byte-checked before/after.
No measured peak-RSS claim is made: limits describe the bounded implementation.

## Reproduction

Broad 4.7.0.0 is independently run on each preserved Broad merged file:

```sh
java -Xmx512m -jar "$GATK_4700_JAR" GenotypeGVCFs \
 -R "$HIGH_REFERENCE" -V "$BROAD_MERGED.g.vcf" -O "$NEW_ORACLE.vcf" -OVI false
cargo build --offline --locked --example check_absolute_pair_genotype_dev
# Omit --csi and use plain .g.vcf for plain input.
target/debug/examples/check_absolute_pair_genotype_dev --csi \
 REF CONTIG START END MERGED.g.vcf.gz \
 snp A.bam A.g.vcf reference R.bam R.g.vcf NEW_FINAL.vcf
python scripts/high_coordinate_mixed/check_high_final.py \
 --baseline "$HIGH_SNP_BASELINE" --pair "$RUST_PAIR_RESULTS" \
 --pair-oracle "$BROAD_PAIR_ORACLE" --oracle "$BROAD_FINAL_ORACLE" \
 --binary target/debug/examples/check_absolute_pair_genotype_dev \
 --output "$NEW_VALIDATION_DIRECTORY"
```

The final-oracle directory includes `sha256.json`, independently recorded command
lines and logs. Existing input and oracle manifests are verified before testing.
The two CSI input orders and an additional plain-input run each emit one record at
POS 536872081. All columns, FORMAT/sample values and INFO values equal Broad;
**INFO key order differs**, so literal entire-row equality is not claimed.
QUAL=557.91, AC=1, AN=4, AF=0.250, MLEAC=1, MLEAF=0.250. The exact independent
comparison includes every other field, not just these summary values.

## Output/index and failure boundaries

Native output here is plain VCF only, using the existing no-overwrite publisher.
The checker then independently produces real BGZF + CSI with HTSlib 1.21 and
queries left/outside boundaries, SNP-1/SNP/SNP+1 and the right boundary. Only the
SNP query returns the final record. This validates external compressed final-file
interoperability; it does **not** claim a native atomic final BGZF/CSI bundle or a
Rust-native VCF random-access query.

Negative cases include a valid but unrelated-contig CSI, missing BGZF EOF, changed
PL with a freshly valid index, wrong requested window and existing output. Errors
must not publish results. Identical-layout external CSI replacement can remain
undetectable; association is not file identity or a content signature. Old
low-coordinate synthetic SNP/deletion regressions and strict all-target Clippy
remain required. High-coordinate six-ploid calling, extra variants, production
samples and a general command-compatible GenotypeGVCFs are outside this evidence.
