# Six-ploid SNP / diploid reference: absolute-coordinate development merge

This separate developer entry merges exactly one balanced six-ploid single-SNP
Rust Caller product and one covered diploid reference-only Rust Caller product.
It does not admit new inputs to the public CLI, the old diploid merge entry, or
final genotyping. It reuses the existing per-sample Number=G projection, without
padding diploid likelihoods to six-ploid widths or assuming equal ploidy.

Each product is read from disk and compared byte-for-byte with independent Rust
recomputation from its supplied original BAM/CSI and the same audited reference.
Both replays and the merge share one Reference Session: exactly one full
FASTA/FAI/dictionary/M5 audit per merge. Small-file snapshots and post-computation
reference/source checks remain. The source label alone is not trusted and is not
an authenticated identity. The existing 1 MiB product/snapshot, bounded read and
window limits remain; this is not general cohort or long-reference production
support.

## Build and run

```sh
cargo build --offline --locked --examples --bin gatkrs
env -i PATH='' target/debug/examples/check_absolute_hexaploid_merge_dev \
  "$REF" artificialHigh 536871812 536872312 \
  snp "$SNP_BAM" "$SIX_PLOID_GVCF" \
  reference "$REFERENCE_BAM" "$DIPLOID_REFERENCE_GVCF" "$NEW_MERGED_GVCF"
```

Reverse the two role/BAM/gVCF triples to test input order. Output sample order
follows the existing lexicographic sample ordering, as in the actual Broad
comparison. The output must be new; the example publishes plain gVCF through the
existing no-clobber writer only after all validation finishes.

## Independent comparison

```sh
python scripts/high_coordinate_mixed/check_high_six_reference_merge.py \
  --baseline "$HIGH_SNP_FIXTURE" --pair-oracle "$REFERENCE_FIXTURE" \
  --six-caller "$SIX_CALLER_RESULTS" --reference-product "$RUST_REFERENCE_GVCF" \
  --jar "$GATK_4700_JAR" --bin-dir target/debug/examples --output "$NEW_RESULTS"
```

Requires the existing hash-locked artificial inputs and pysam 0.23.3 / HTSlib
1.21. The driver runs Broad 4.7.0.0 Caller afresh at ploidies 6 and 2 from the raw
absolute-coordinate BAMs, then runs Broad Combine in both orders. Only real Rust
products enter the Rust merge; Broad files are comparison targets. Rust runs
with empty PATH.

Check complete data rows, sample order, block endpoints, 28/6 PL widths at the SNP
and 7/3 in reference blocks. HTSlib independently creates BGZF/CSI from each
plain Rust merge and queries the request edges, SNP flanks and empty intervals.
This is external HTSlib indexing/querying, not native Rust CSI publication.
A modified END, false source label, damaged BAM CSI and pre-existing output
must fail without publishing a new output. The old diploid entry must still
reject the six-ploid product. Standard CSI is not a content-identity proof.

This stage does not run or admit mixed 6/2 final GenotypeGVCFs. Neither indels,
multiple windows/sites, extra samples, unbalanced six-ploid dosage, nor a
no-coverage reference contributor are added. Existing low-coordinate mixed-SNP,
diploid deletion and high-coordinate diploid merge regressions are separate
checks, not evidence for those unimplemented extensions.
