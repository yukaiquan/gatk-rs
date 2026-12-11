# Restricted absolute 6/2 SNP finalization

This developer example independently reopens the persisted Rust merge from the
balanced six-ploid SNP / covered diploid reference development pair. It accepts
plain gVCF, or explicit BGZF plus CSI with full EOF/CRC and limited association
checks. It shares one audited reference Session with exact input-bound Caller and
merge replay, then parses **the actual file text**, not the replay result, for AF,
allele selection, per-sample GT/PL projection, counts and annotations.

No public CLI or numerical policy is changed. The prior diploid entry remains
restricted to two diploid samples. This is not a 6/6 cohort, arbitrary mixed-ploidy
or general high-coordinate GenotypeGVCFs implementation.

```sh
cargo build --offline --locked --examples --bin gatkrs
env -i PATH='' target/debug/examples/check_absolute_six_reference_genotype_dev \
  --csi "$REF" artificialHigh 536871812 536872312 "$RUST_MERGED_GVCF_GZ" \
  snp "$SNP_BAM" "$SIX_PLOID_GVCF" \
  reference "$REFERENCE_BAM" "$DIPLOID_REFERENCE_GVCF" "$NEW_FINAL_VCF"
```

Omit `--csi` for plain input. Reverse the product triples for the second order;
the input file must be the corresponding independently saved merge. Every target
must be new. All checks and computation finish before the existing no-clobber
plain-file publisher runs. The output has a truthful Rust development source.

## Comparison driver

```sh
python scripts/high_coordinate_mixed/check_high_six_final.py \
  --baseline "$HIGH_SNP_FIXTURE" --pair "$SIX_REFERENCE_MERGE_RESULTS" \
  --pair-oracle "$REFERENCE_FIXTURE" --six-caller "$SIX_CALLER_RESULTS" \
  --reference-product "$RUST_REFERENCE_GVCF" --jar "$GATK_4700_JAR" \
  --binary target/debug/examples/check_absolute_six_reference_genotype_dev \
  --output "$NEW_RESULTS"
```

The fixture is artificial and nonpathogenic. The preceding merge-stage manifest
locks the actual Broad 4.7.0.0 Caller and Combine runs from the raw absolute BAMs.
This driver rechecks hashes and runs Broad Genotype afresh from **Broad's own**
merged files. Rust never consumes those oracle files. Broad Caller and Combine
are reused as frozen actual-run evidence; they are not rerun by this driver.
Java/pysam are test dependencies only; Rust executes with empty PATH.

Both input orders use CSI, and a third execution checks plain input. Comparison
includes every final data field; INFO key order is compared as a mapping rather
than falsely claiming literal line identity. HTSlib independently compresses and
indexes each final VCF, then compares seven boundary/empty queries with sequential
records. This is external HTSlib CSI generation/querying, not a Rust publisher.

Negative checks include modified PL with a newly valid index, a structurally
valid unrelated CSI, missing BGZF EOF, a changed request coordinate and an
existing output. Standard CSI association detects tested layout mismatches; it
is not a cryptographic content identity. Replay provides the additional strict
input binding for this development contract. The small file/read/window budgets,
full reference M5/FAI/dictionary audit and post-operation consistency checks remain.
No indel, absent reference coverage, unbalanced dosage, additional sample, window
or contig is admitted. Real-species performance and production use are unverified.
