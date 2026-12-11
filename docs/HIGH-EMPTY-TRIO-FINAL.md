# Restricted high-coordinate six-ploid trio finalization

This isolated development entry consumes an actual persisted Rust trio merge and
three BAM/CSI-bound Rust Caller products: two separated SNPs, covered reference,
and wholly empty. It is not public GenotypeGVCFs admission, arbitrary trio calling,
or validation of real crop data. All acceptance inputs are artificial/nonpathogenic.
The previously verified merge contract and full continuous window are retained.
No new Caller or Broad genomic run is needed for this acceptance.

```sh
cargo build --offline --locked --example check_absolute_empty_trio_genotype_dev
PATH='' target/debug/examples/check_absolute_empty_trio_genotype_dev \
  "$REF" artificialHigh 536871312 536872312 "$RUST_MERGED" \
  snps "$TWO_BAM" "$TWO_RUST_GVCF" \
  covered "$REF_BAM" "$REF_RUST_GVCF" \
  empty "$EMPTY_BAM" "$EMPTY_RUST_GVCF" "$NEW_FINAL_VCF"
python scripts/high_coordinate_mixed/check_absolute_empty_trio_final.py \
  --fixture "$LOCKED_TWO_SNP_FIXTURE" --caller "$RUST_PAIR_CALLERS" \
  --empty "$RUST_EMPTY_CALLER_RESULTS" --oracle "$LOCKED_BROAD_TRIO" \
  --merge "$PRIOR_TRIO_MERGE_ACCEPTANCE" --bin-dir target/debug/examples \
  --output "$NEW_ACCEPTANCE_DIRECTORY"
```

The acceptance script requires pysam for independent HTSlib plain-VCF readback.
Rust subprocesses use empty PATH. Each request performs one complete streaming
reference audit, exact product replay, and exact persisted-merge comparison.
Parsing and statistical inference use the separately read persisted merge bytes,
never replay output or Broad merged/final files. The shared pair numerical and
annotation renderer is reused. Old pair serialization remains unchanged; the
new entry omits trailing missing FORMAT values, matching Broad serialization.
Output uses the existing exclusive new-file writer after all validation succeeds.
The original acceptance in this document publishes plain VCF only. The subsequent
[isolated native bundle acceptance](HIGH-EMPTY-TRIO-CSI.md) covers optional BGZF/CSI.

## AF mechanism and independent evidence

The existing AF implementation already has the required distinction; no formula,
prior, threshold or production numeric constant changed in this increment.
NON_REF is projected away before AF. Present all-zero PL still contributes a
posterior under estimated allele frequencies and Dirichlet pseudocounts. Absent
PL does not. Effective posterior allele counts are not called AN. Final uncovered
calls remain six no-calls, have no AD/DP/GQ/PL and do not enter AN or AF/MLEAF's
called-copy denominator.

The independent pinned GATK 4.7.0.0 numerical probe can be rerun as:

```sh
java -cp "$GATK_JAR" scripts/high_coordinate_mixed/TrioAfProbe.java \
  "$BROAD_TRIO_MERGED"
cargo test --offline --locked --lib mixed_af
```

For both saved artificial SNPs, after NON_REF removal:

| AF inputs | Broad unrounded QUAL | MLEAC |
|---|---:|---:|
| Three present arrays, including seven flat zero PLs | 573.6897053238486 | 3 |
| Omit empty sample | 570.4072912271165 | 3 |
| Keep empty sample but make PL absent | 570.4072912271165 | 3 |

Rust independently matches the first and third within 1e-9 in a numeric test
across three orders. The oracle values appear only in tests/documentation, not
runtime computation. The full untrimmed API produces 573.6689529878241, providing
an additional check that merely passing all merged alleles is not equivalent.
Final AN is 12, AC/MLEAC 3, AF/MLEAF 0.250, QUAL 573.69, QD 19.12.

## Acceptance and limits

The three permutations TWO/REF/EMPTY6, EMPTY6/TWO/REF, REF/EMPTY6/TWO compare all
fields of both final records; only INFO key order is normalized. HTSlib verifies
sample binding and missing values. This is one synthetic fixture, not three
independent biological variants or proof of arbitrary contribution layouts.

Negatives cover altered late PL, truncated merge, independently generated
same-name empty product, wrong complete interval, wrong replay receipt, excessive
window and existing output. Failed requests leave no final output. Existing high
pair output is compared byte-for-byte; low-coordinate mixed SNP/no-coverage and
diploid deletion acceptance are separately rerun. Strict all-target Clippy and
focused AF/preflight tests are required. Prior artifacts are kept unchanged.

The initial check found only trailing missing FORMAT serialization differences;
the first HTSlib assertion also needed to recognize missing array tuples instead
of scalar None. Those early results are retained, not counted as successful runs.
Default CLI, reference budgets and unsupported input guards remain unchanged.
